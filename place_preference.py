#!/usr/bin/env python3
"""
Place Preference Analysis
=========================

Two-choice optogenetic place preference in the Colosseum arenas: per-fly
occupancy, zone crossings and walking, pooled across replicates and arenas,
with figures and statistics.

WHY THERE IS A CONFIG FILE
--------------------------
Which genotype sits in which lane is a fact about how the flies were loaded,
not something the tracker records. Get it wrong and the analysis returns a
clean, plausible, inverted result, so the loading is declared per arena in a
config rather than assumed, --config is required, and every run prints the
assignment it used before it prints a single number.

The tool also checks, from the data, which side of the image each arena's
lit region occupies, and warns if two arenas disagree. Arenas built alike
should agree; disagreement means a camera has been moved or an arena
rebuilt, and the run should not be read until that is resolved.

NOTE ON OLDER RECORDINGS
------------------------
Colosseum data recorded before 2026-12-17 came from a Verona camera mounted
180 degrees out, which swaps that arena's lane parity and its lit region.
This version does not handle that and will silently mis-assign those
recordings. Use the archived camera-flip version for them.

USAGE
-----
    python place_preference.py DATA_ROOT [DATA_ROOT ...] \
        --config configs/colosseum.json --tag males

Each DATA_ROOT is one replicate and holds one sub-folder per arena, named
as the arenas are named in the config:

    replicate_1/
        Ver/   Ver_-_ColloseumTemplate_Data_1.csv ...
        Flav/  Flav_-_ColloseumTemplate_Data_1.csv ...

OUTPUTS (into --outdir)
-----------------------
    PlacePref_<tag>_flies.csv    one row per fly x window
    PlacePref_<tag>_stats.csv    per block and overall, each window
    PlacePref_<tag>.png          preference and walking by genotype
    PlacePref_<tag>_mobility.png preference split by whether the fly moved

PROVENANCE
----------
Occupancy is counted straight from the CountingRegion column, which is what
Summarize.TwoChoiceTracker does (`sum(rd$CountingRegion == <region>)`) under
the defaults Filter.Sleep = FALSE and Filter.Tracker.Error = 0, so no frames
are dropped. The walking calculation is a port of
Tracker.Calculate.SpeedsAndFeeds / MovementTypes / Sleep, checked against the
R pipeline on the 2026 female dataset: max |difference| = 5e-16 over 64 flies.
Neither needs ExpDesign.csv or the ROI workbook.
"""

import argparse
import glob
import json
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from scipy import stats

__version__ = "1.0"

# Tracker parameters (ParametersClass defaults). mm_per_pixel affects only the
# walking columns, never the occupancy ones.
SPEED_WIN_S, WALK_MM_S, MICRO_LO_MM_S, SLEEP_MIN = 1.0, 2.0, 0.2, 5.0

CTRL_COLOR, TEST_COLOR = "#5A5A5A", "#E8718D"
META_GREY = "#6B6B6B"


# --------------------------------------------------------------------- config

class Config:
    """Experiment geometry, read from JSON and resolved into tracker terms."""

    def __init__(self, raw, path):
        self.path = path
        self.name = raw.get("experiment", "place preference")
        self.n_lanes = int(raw.get("n_lanes", 16))
        self.mm_per_pixel = float(raw.get("mm_per_pixel", 0.056))
        self.lights_off_min = float(raw.get("lights_off_min", 60.0))

        g = raw.get("genotypes", {})
        self.control = g.get("control", "ctrl")
        self.test = g.get("test", "NPF")
        if self.control == self.test:
            raise ValueError("genotypes.control and genotypes.test must differ")

        if not raw.get("arenas"):
            raise ValueError("config needs at least one entry under 'arenas'")

        self.arenas = {}
        for key, a in raw["arenas"].items():
            lane0 = a.get("lane0_genotype")
            if lane0 not in (self.control, self.test):
                raise ValueError(
                    f"arena '{key}': lane0_genotype must be "
                    f"'{self.control}' or '{self.test}', got {lane0!r}")
            self.arenas[key] = dict(
                label=a.get("label", key),
                lane0_genotype=lane0,
                t0_genotype=lane0,
                lit_region="C_Light",
                marker=a.get("marker", "o"))

    @classmethod
    def load(cls, path):
        with open(path) as fh:
            return cls(json.load(fh), path)

    def banner(self):
        w = 74
        out = ["=" * w,
               f"  {self.name}",
               f"  config: {self.path}",
               "-" * w,
               f"  {'arena':<12}{'lane T_0 holds':<18}{'lit region'}"]
        for k, a in self.arenas.items():
            out.append(f"  {a['label']:<12}{a['lane0_genotype']:<18}"
                       f"{a['lit_region']}")
        out += [f"  lanes {self.n_lanes}   lights off at {self.lights_off_min:g} min"
                f"   mm/pixel {self.mm_per_pixel:g}", "=" * w]
        return "\n".join(out)


# ------------------------------------------------------------------ tracking

def movement(t, mm_per_pixel):
    """Port of Tracker.Calculate.SpeedsAndFeeds / MovementTypes / Sleep."""
    t = t.sort_values("MSec").copy()
    x, y = t.RelX * mm_per_pixel, t.RelY * mm_per_pixel
    dist = np.sqrt(x.diff().fillna(0) ** 2 + y.diff().fillna(0) ** 2)
    dsec = t["min"].diff().fillna(0) * 60
    w = int(round(1 / (t["min"].diff().mean() * 60)) * SPEED_WIN_S)
    if w > 1:   # rollapply(..., align='right', partial=TRUE)
        speed = dist.rolling(w, min_periods=1).sum() / dsec.rolling(w, min_periods=1).sum()
    else:
        speed = dist / dsec
    speed = speed.replace([np.inf, -np.inf], np.nan).fillna(0).values
    walking, resting = speed > WALK_MM_S, speed < MICRO_LO_MM_S
    starts = np.flatnonzero(np.r_[True, resting[1:] != resting[:-1]])
    ends = np.r_[starts[1:] - 1, len(resting) - 1]
    cum = t["min"].values[ends]
    run_min = cum - np.r_[0, cum[:-1]]
    sleep = np.repeat((run_min > SLEEP_MIN) & resting[starts],
                      np.diff(np.r_[starts, len(resting)]))
    t["Walking"] = walking & ~sleep          # sleep trumps everything else
    return t


def load_arena(folder, arena, cfg, exclude, rep):
    """Read one arena of one replicate; assign lane, genotype and movement."""
    paths = sorted(glob.glob(os.path.join(folder, "*Data_*.csv")),
                   key=lambda f: int(re.search(r"Data_(\d+)\.csv$", f).group(1)))
    if not paths:
        raise FileNotFoundError(f"no *Data_N.csv under {folder}")
    a = cfg.arenas[arena]

    kept, spans = [], []
    for p in paths:
        n = int(re.search(r"Data_(\d+)\.csv$", p).group(1))
        part = pd.read_csv(p, usecols=["TrackingRegion", "MSec", "RelX", "RelY",
                                       "CountingRegion", "DataQuality"])
        lo, hi = part.MSec.min() / 60000.0, part.MSec.max() / 60000.0
        if n in exclude:
            print(f"  [{rep}] {arena} Data_{n}: EXCLUDED ({lo:.1f}-{hi:.1f} min)")
            continue
        for (m, x0, x1) in spans:
            if lo < x1 and x0 < hi:          # a file whose clock restarted
                print(f"  [{rep}] {arena} Data_{n}: WARNING overlaps Data_{m} "
                      f"({lo:.1f}-{hi:.1f} vs {x0:.1f}-{x1:.1f} min)")
        spans.append((n, lo, hi))
        kept.append(part)
        print(f"  [{rep}] {arena} Data_{n}: {lo:6.1f} - {hi:6.1f} min")

    d = pd.concat(kept, ignore_index=True)
    d["min"] = d.MSec / 60000.0
    cam = d.TrackingRegion.str.replace("T_", "", regex=False).astype(int)
    d["lane"] = cam                           # as the tracker reports it
    other = cfg.test if a["t0_genotype"] == cfg.control else cfg.control
    d["geno"] = np.where(d.lane % 2 == 0, a["t0_genotype"], other)
    d["arena"] = arena
    d["replicate"] = rep

    missing = sorted(set(range(cfg.n_lanes)) - set(d.lane.unique()))
    if missing:
        print(f"  [{rep}] {arena}: lanes never tracked: {missing}")
    return d.groupby("TrackingRegion", group_keys=False).apply(
        movement, cfg.mm_per_pixel)


def check_orientation(d, cfg):
    """Report where each arena's counting regions sit, as a sanity check.

    The template fixes the regions in image coordinates, so arenas built
    alike should put their lit region on the same side. If they do not, a
    camera has been moved or an arena rebuilt.
    """
    print("\nRegion geometry (High-quality frames, image RelY)")
    print("  arenas built alike should agree on which side is lit")
    seen = {}
    for (rep, arena), g in d.groupby(["replicate", "arena"]):
        h = g[g.DataQuality == "High"]
        lit = cfg.arenas[arena]["lit_region"]
        m_lit = h[h.CountingRegion == lit].RelY.mean()
        m_dark = h[h.CountingRegion != lit].RelY.mean()
        side = "+RelY" if m_lit > m_dark else "-RelY"
        seen.setdefault(arena, []).append(side)
        print(f"  [{rep}] {cfg.arenas[arena]['label']:<10} "
              f"lit={lit:<8} mean RelY {m_lit:8.1f}   "
              f"unlit {m_dark:8.1f}   lit side {side}")
    for arena, sides in seen.items():
        if len(set(sides)) > 1:
            print(f"  WARNING {cfg.arenas[arena]['label']}: lit side is not the "
                  f"same in every replicate ({sides}). Check the camera.")
    # Arenas built the same way should land on the same side once the config
    # is right. Disagreement is the signature of a mis-declared camera.
    final = {a: s[0] for a, s in seen.items() if len(set(s)) == 1}
    if len(set(final.values())) > 1:
        print("  WARNING arenas disagree on which image side is lit: "
              + ", ".join(f"{cfg.arenas[a]['label']}={v}" for a, v in final.items()))
        print("          A camera has been moved, an arena rebuilt, or this is "
              "a pre-2026-12-17 recording. Expect the arenas to give")
        print("          opposite-sign effects until it is resolved. Stop and "
              "check before reading any result below.")


# ------------------------------------------------------------------ summary

def summarise(d, windows, cfg):
    """Per fly and window: occupancy, crossings, walking and tracking quality.

    All frames are used, as the pipeline does by default
    (Filter.Tracker.Error = 0). Tracking quality is reported per fly rather
    than filtered per frame, because on a frame marked NotFound the tracker
    carries the previous position forward: the fly is scored as sitting still
    in its last known zone, which inflates occupancy and suppresses both
    crossings and walking. A fly with a large NotFound share is suspect as a
    whole, and PercHigh is the handle for excluding it (--min-perc-high).
    Dropping NotFound frames alone would leave gaps mid-trajectory and
    silently join positions across them.
    """
    out = []
    for phase, lo, hi in windows:
        s = d[(d["min"] >= lo) & (d["min"] < hi)]
        for (rep, arena, lane, geno), t in s.groupby(
                ["replicate", "arena", "lane", "geno"]):
            q = t.DataQuality.value_counts(normalize=True)
            region = t.sort_values("MSec").CountingRegion.values
            out.append(dict(
                replicate=rep, arena=arena, phase=phase, lane=lane, geno=geno,
                window_min=round(t["min"].max() - t["min"].min(), 1),
                lit=float((region == cfg.arenas[arena]["lit_region"]).mean()),
                transitions=int((region[1:] != region[:-1]).sum()),
                walking=float(t.Walking.mean()),
                PercHigh=float(q.get("High", 0.0)),
                PercNotFound=float(q.get("NotFound", 0.0)),
                PercIndiscernible=float(q.get("Indiscernible", 0.0))))
    return pd.DataFrame(out)


def block_permutation(df, col, cfg, n_perm=20000, seed=0):
    """Genotype effect with replicate x arena as a blocking factor.

    Arena baselines can differ a great deal, and the genotypes are not always
    evenly split between them, so a straight pooled difference can come out
    smaller than the effect in every single block. Centring within block and
    permuting genotype inside blocks avoids that.
    """
    rng = np.random.default_rng(seed)
    d = df.copy()
    d["block"] = d.replicate + "_" + d.arena
    d["resid"] = d[col] - d.groupby("block")[col].transform("mean")
    is_t = (d.geno == cfg.test).values
    if is_t.all() or not is_t.any():
        return np.nan, np.nan
    r = d.resid.values
    obs = r[is_t].mean() - r[~is_t].mean()
    perm = np.tile(is_t, (n_perm, 1))
    for b in [np.where(d.block.values == v)[0] for v in d.block.unique()]:
        sub = perm[:, b]
        perm[:, b] = np.take_along_axis(
            sub, np.argsort(rng.random(sub.shape), axis=1), axis=1)
    keep = perm.sum(1)
    keep = (keep > 0) & (keep < perm.shape[1])
    m1 = (perm * r).sum(1) / np.maximum(perm.sum(1), 1)
    m0 = ((~perm) * r).sum(1) / np.maximum((~perm).sum(1), 1)
    null = (m1 - m0)[keep]
    return obs, float((np.abs(null) >= abs(obs)).mean())


def stats_table(d, windows, cfg, n_perm, seed):
    """Per block and overall, for each window and each measure."""
    rows = []
    for col in ("lit", "walking"):
        for phase, _, _ in windows:
            s = d[d.phase == phase]
            for key, g in list(s.groupby(["replicate", "arena"])) + [(("all", "all"), s)]:
                c = g[g.geno == cfg.control][col].values
                t = g[g.geno == cfg.test][col].values
                if len(c) < 1 or len(t) < 1:
                    continue
                row = dict(measure=col, phase=phase,
                           replicate=key[0], arena=key[1],
                           n_control=len(c), n_test=len(t),
                           mean_control=round(c.mean(), 4),
                           mean_test=round(t.mean(), 4),
                           diff=round(t.mean() - c.mean(), 4))
                if len(c) > 1 and len(t) > 1:
                    row["welch_p"] = round(
                        stats.ttest_ind(t, c, equal_var=False).pvalue, 5)
                    row["mannwhitney_p"] = round(
                        stats.mannwhitneyu(t, c).pvalue, 5)
                if key[0] == "all":
                    obs, p = block_permutation(s, col, cfg, n_perm, seed)
                    row["block_adjusted_diff"] = round(obs, 4)
                    row["block_permutation_p"] = round(p, 5)
                rows.append(row)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------- figures

def style():
    plt.rcParams.update({
        "figure.dpi": 150, "savefig.dpi": 400, "savefig.bbox": "tight",
        "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
        "axes.titlelocation": "left", "axes.titleweight": "regular",
        "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def point_area(n, cap):
    """Area encodes zone crossings, clamped so one very active fly does not
    draw a dot that swamps its neighbours."""
    return (2.5 + 1.5 * np.sqrt(np.minimum(np.asarray(n, float), cap))) ** 2


def sig_stars(p):
    if not np.isfinite(p):
        return ""
    return "***" if p < .001 else "**" if p < .01 else "*" if p < .05 else "n.s."


def figure_main(d, windows, cfg, path, title, size_cap):
    style()
    colors = {cfg.control: CTRL_COLOR, cfg.test: TEST_COLOR}
    rows = [("lit", "Place preference\n(fraction time in light zone)", True),
            ("walking", "Walking\n(fraction of frames)", False)]
    fig, axes = plt.subplots(2, len(windows), figsize=(6.6, 7.2),
                             sharey="row", squeeze=False)
    letters = iter("abcdefghijkl")
    for ri, (col, ylab, sized) in enumerate(rows):
        for ci, (phase, lo, hi) in enumerate(windows):
            ax = axes[ri][ci]
            s = d[d.phase == phase]
            if col == "lit":
                ax.axhline(.5, ls="--", lw=.8, color="#9A9A9A", zorder=0)
            for gi, geno in enumerate([cfg.control, cfg.test]):
                g = s[s.geno == geno]
                rng = np.random.default_rng(gi)
                for arena, ga in g.groupby("arena"):
                    ax.scatter(gi + rng.uniform(-.14, .14, len(ga)), ga[col],
                               s=point_area(ga.transitions, size_cap) if sized else 18,
                               marker=cfg.arenas[arena]["marker"],
                               color=colors[geno], alpha=.30, lw=0, zorder=2)
                if len(g):
                    m, se = g[col].mean(), g[col].sem()
                    ax.errorbar(gi, m, yerr=se, fmt="o", ms=7, color=colors[geno],
                                ecolor=colors[geno], elinewidth=1.4, capsize=3,
                                zorder=5)
            c = s[s.geno == cfg.control][col].values
            t = s[s.geno == cfg.test][col].values
            if len(c) > 1 and len(t) > 1:
                p = stats.ttest_ind(t, c, equal_var=False).pvalue
                top = max(np.nanmax(c), np.nanmax(t))
                y = top + .10 * (1 if col == "lit" else max(top, .1))
                ax.plot([0, 1], [y, y], lw=1, color="black")
                ax.text(.5, y + .015, sig_stars(p), ha="center", va="bottom")
            ax.set_xlim(-.6, 1.6); ax.set_xticks([0, 1])
            ax.set_xticklabels([cfg.control, cfg.test])
            if col == "lit":
                ax.set_ylim(-.05, 1.30)
                ax.set_yticks([0, .25, .5, .75, 1.0])
            if ci == 0:
                ax.set_ylabel(ylab)
            else:
                ax.tick_params(labelleft=False)
            if ri == 0:
                ax.add_patch(Rectangle((0, 1.005), 1, .075, transform=ax.transAxes,
                                       facecolor="#E9E9E9", edgecolor="none",
                                       clip_on=False, zorder=1))
                ax.text(.5, 1.043, f"{phase} ({lo:g}\u2013{hi:g} min)",
                        transform=ax.transAxes, ha="center", va="center",
                        fontsize=8, zorder=2)
            ax.text(-0.17 if ci == 0 else -0.05, 1.10, next(letters),
                    transform=ax.transAxes, fontweight="bold", fontsize=10,
                    va="bottom", ha="left")
    fig.suptitle(title, x=.5, y=.985, fontsize=10, ha="center")

    sz = [Line2D([], [], ls="", marker="o", color="#B9B9B9",
                 ms=np.sqrt(point_area(v, size_cap)),
                 label=f"{v}+" if v >= size_cap else str(v))
          for v in (0, 10, 25, size_cap)]
    fig.legend(handles=sz, loc="center", bbox_to_anchor=(.40, .497), ncol=4,
               title="zone crossings (point size, top row)", fontsize=7,
               title_fontsize=7, handletextpad=.2, columnspacing=1.1)
    ar = [Line2D([], [], ls="", marker=a["marker"], color="#7A7A7A", ms=6,
                 label=a["label"]) for a in cfg.arenas.values()]
    fig.legend(handles=ar, loc="center", bbox_to_anchor=(.86, .497), ncol=1,
               fontsize=7, handletextpad=.4)
    fig.text(.02, -.02, "Mean \u00b1 SE; faint points = individual flies. "
             "Dashed = chance (0.5). Welch t-test.", fontsize=7, color=META_GREY)
    fig.subplots_adjust(hspace=.55, wspace=.08)
    fig.savefig(path)
    plt.close(fig)


def figure_mobility(d, cfg, path, title):
    """Preference split by whether the fly ever crossed between zones.

    A fly that never moves scores the zone it was loaded into, whatever the
    light is doing, so the two groups answer different questions.
    """
    style()
    colors = {cfg.control: CTRL_COLOR, cfg.test: TEST_COLOR}
    first = d.phase.unique()[0]
    s = d[d.phase == first].copy()
    s["mobile"] = s.transitions > 0
    cats = [(cfg.control, True), (cfg.control, False),
            (cfg.test, True), (cfg.test, False)]
    fig, ax = plt.subplots(figsize=(4.2, 3.3))
    ax.axhline(.5, ls="--", lw=.8, color="#9A9A9A", zorder=0)
    for i, (geno, mob) in enumerate(cats):
        sub = s[(s.geno == geno) & (s.mobile == mob)]
        rng = np.random.default_rng(i)
        for arena, ga in sub.groupby("arena"):
            ax.scatter(i + rng.uniform(-.16, .16, len(ga)), ga.lit, s=20,
                       marker=cfg.arenas[arena]["marker"], zorder=3,
                       facecolor=colors[geno] if mob else "none",
                       edgecolor=colors[geno], linewidth=.9,
                       alpha=.8 if mob else 1.0)
        if len(sub):
            ax.plot([i - .24, i + .24], [sub.lit.median()] * 2,
                    color=colors[geno], lw=2.2, zorder=4)
        ax.text(i, 1.19, f"n={len(sub)}", ha="center", va="center",
                fontsize=7, color=META_GREY)
    ax.set_xticks(range(4))
    ax.set_xticklabels([f"{g}\n{'moved' if m else 'still'}" for g, m in cats])
    ax.set_xlim(-.6, 3.6); ax.set_ylim(-.05, 1.26)
    ax.set_yticks([0, .25, .5, .75, 1.0])
    ax.set_ylabel("Place preference\n(fraction time in light zone)")
    ax.set_title(f"{title} \u2014 {first}", y=1.10)
    ar = [Line2D([], [], ls="", marker=a["marker"], mfc="none", mec="#7A7A7A",
                 label=a["label"]) for a in cfg.arenas.values()]
    fig.legend(handles=ar, loc="lower center", bbox_to_anchor=(.55, -.10),
               ncol=len(ar), fontsize=7, handletextpad=.4, columnspacing=1.6)
    fig.text(.5, -.20, "Filled = crossed between zones at least once; "
             "open = zero crossings. Bar = median.", ha="center", fontsize=7,
             color=META_GREY)
    fig.savefig(path)
    plt.close(fig)


# ----------------------------------------------------------------------- CLI

def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Place Preference Analysis: Colosseum two-choice assay.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="Every run needs --config: the genotype loading is declared, "
               "never assumed. See the README.")
    ap.add_argument("data_root", nargs="+",
                    help="one folder per replicate, each holding the arena folders")
    ap.add_argument("--config", required=True, help="experiment JSON (see configs/)")
    ap.add_argument("--tag", default="dataset", help="label for output names")
    ap.add_argument("--rep-names", nargs="*", default=None,
                    help="replicate labels, in the same order (default R1, R2, ...)")
    ap.add_argument("-o", "--outdir", default=".")
    ap.add_argument("--exclude", nargs="*", default=[], metavar="SPEC",
                    help="files to drop: 'Ver:1' in every replicate, "
                         "'R2:Ver:1' in one")
    ap.add_argument("--lights-start", type=float, default=0.0)
    ap.add_argument("--lights-off", type=float, default=None,
                    help="override the config's lights_off_min")
    ap.add_argument("--post-end", type=float, default=90.0)
    ap.add_argument("--min-perc-high", type=float, default=0.0,
                    help="drop a fly from a window if its PercHigh falls below "
                         "this (default 0 = keep every fly)")
    ap.add_argument("--size-cap", type=float, default=40,
                    help="zone-crossing count at which the point size stops "
                         "growing (default 40)")
    ap.add_argument("--permutations", type=int, default=20000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--version", action="version",
                    version=f"Place Preference Analysis {__version__}")
    args = ap.parse_args(argv)

    try:
        cfg = Config.load(args.config)
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        ap.error(f"could not use --config {args.config}: {exc}")
    print(cfg.banner())

    os.makedirs(args.outdir, exist_ok=True)
    reps = args.rep_names or [f"R{i + 1}" for i in range(len(args.data_root))]
    if len(reps) != len(args.data_root):
        ap.error("--rep-names must give one name per data_root")

    exclude = {(r, a): [] for r in reps for a in cfg.arenas}
    for item in args.exclude:
        parts = item.split(":")
        if len(parts) == 3:
            rep, arena, n = parts
            if (rep, arena) not in exclude:
                ap.error(f"--exclude {item}: unknown replicate or arena")
            exclude[(rep, arena)].append(int(n))
        elif len(parts) == 2:
            arena, n = parts
            if arena not in cfg.arenas:
                ap.error(f"--exclude {item}: unknown arena {arena!r}")
            for r in reps:
                exclude[(r, arena)].append(int(n))
        else:
            ap.error(f"--exclude {item}: expected ARENA:N or REP:ARENA:N")

    lights_off = args.lights_off if args.lights_off is not None else cfg.lights_off_min
    windows = [("Lights on", args.lights_start, lights_off),
               ("Post", lights_off, args.post_end)]

    print("\nReading tracker files")
    frames = [load_arena(os.path.join(root, a), a, cfg, exclude[(rep, a)], rep)
              for rep, root in zip(reps, args.data_root) for a in cfg.arenas]
    raw = pd.concat(frames, ignore_index=True)
    check_orientation(raw, cfg)

    d = summarise(raw, windows, cfg)

    print("\nTracking quality per fly (PercHigh)")
    print(d.groupby(["phase", "replicate", "arena"]).PercHigh
           .agg(["min", "median", "mean"]).round(3).to_string())
    if args.min_perc_high > 0:
        drop = d[d.PercHigh < args.min_perc_high]
        print(f"\nDropped at PercHigh < {args.min_perc_high}: {len(drop)} fly-windows")
        if len(drop):
            print(drop[["replicate", "arena", "phase", "lane", "geno",
                        "PercHigh", "lit", "transitions"]]
                  .sort_values("PercHigh").to_string(index=False))
            by = drop.groupby(["arena", "geno"]).size()
            print("  dropped by arena and genotype:", by.to_dict())
            print("  NOTE the tracker loses moving flies more often than still "
                  "ones, so this filter can remove the animals carrying the "
                  "behaviour. Check the breakdown above before trusting it.")
        d = d[d.PercHigh >= args.min_perc_high].copy()

    flies = os.path.join(args.outdir, f"PlacePref_{args.tag}_flies.csv")
    d.to_csv(flies, index=False)

    st = stats_table(d, windows, cfg, args.permutations, args.seed)
    stats_path = os.path.join(args.outdir, f"PlacePref_{args.tag}_stats.csv")
    st.to_csv(stats_path, index=False)

    for col, lab in [("lit", "Fraction of time in the lit zone"),
                     ("walking", "Walking fraction")]:
        print(f"\n{lab}")
        sub = st[(st.measure == col)]
        for phase, _, _ in windows:
            blocks = sub[(sub.phase == phase) & (sub.replicate != "all")]
            for _, r in blocks.iterrows():
                print(f"  {phase:<10} {r.replicate} {r.arena:<6} "
                      f"{cfg.control} {r.mean_control:.3f} ({int(r.n_control)})  "
                      f"{cfg.test} {r.mean_test:.3f} ({int(r.n_test)})  "
                      f"diff {r['diff']:+.3f}")
            o = sub[(sub.phase == phase) & (sub.replicate == "all")]
            if len(o):
                r = o.iloc[0]
                print(f"  {phase:<10} {'ALL':<10} "
                      f"{cfg.control} {r.mean_control:.3f} ({int(r.n_control)})  "
                      f"{cfg.test} {r.mean_test:.3f} ({int(r.n_test)})  "
                      f"diff {r['diff']:+.3f}  Welch p={r.get('welch_p', float('nan')):.4f}")
                print(f"  {'':<10} {'':<10} block-adjusted "
                      f"{r.block_adjusted_diff:+.3f}  "
                      f"permutation p={r.block_permutation_p:.4f}")

    print("\nMedian zone crossings per fly")
    print(d.groupby(["phase", "geno"]).transitions.median().unstack().to_string())

    title = args.tag.replace("_", " ").capitalize()
    fig1 = os.path.join(args.outdir, f"PlacePref_{args.tag}.png")
    fig2 = os.path.join(args.outdir, f"PlacePref_{args.tag}_mobility.png")
    figure_main(d, windows, cfg, fig1, title, args.size_cap)
    figure_mobility(d, cfg, fig2, title)

    print(f"\nwrote {flies}\nwrote {stats_path}\nwrote {fig1}\nwrote {fig2}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
