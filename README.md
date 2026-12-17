# Place Preference Analysis

Two-choice optogenetic place preference in the Colosseum arenas. Reads the
raw tracker CSVs, pools across replicates and arenas, and writes a per-fly
table, a statistics table and two figures.

Reproduces the R pipeline's numbers without needing `ExpDesign.csv` or the
ROI workbook: occupancy is counted straight from `CountingRegion`, as
`Summarize.TwoChoiceTracker` does, and the walking calculation is a port of
`Tracker.Calculate.SpeedsAndFeeds` / `MovementTypes` / `Sleep`, checked
against R on the 2026 female dataset (max |difference| = 5e-16 over 64 flies).

## Install

Python 3.8 or later with `numpy`, `pandas`, `scipy` and `matplotlib`:

```
pip install numpy pandas scipy matplotlib
```

## Data layout

One folder per replicate, each holding one sub-folder per arena, named as the
arenas are named in the config:

```
replicate_1/
    Ver/   Ver_-_ColloseumTemplate_Data_1.csv  ...  _Data_8.csv
    Flav/  Flav_-_ColloseumTemplate_Data_1.csv ...  _Data_8.csv
replicate_2/
    Ver/   ...
    Flav/  ...
```

Files are ordered by the number in `Data_N.csv`, not by name, so `Data_10`
sorts after `Data_9`. A file whose clock overlaps another is reported as a
warning rather than silently merged.

## Run it

```
python place_preference.py replicate_1 replicate_2 \
    --config configs/colosseum.json \
    --tag males --rep-names R1 R2 -o results/
```

`--config` is required: the genotype loading is declared, never assumed.

## Genotype loading

Which genotype sits in which lane is a fact about how the flies were loaded,
and the tracker does not record it. Get it wrong and the analysis returns a
clean, plausible, inverted result — so it is declared, per arena:

```json
"arenas": {
  "Ver":  { "label": "Verona",  "lane0_genotype": "ctrl", "marker": "o" },
  "Flav": { "label": "Flavium", "lane0_genotype": "NPF",  "marker": "^" }
}
```

`lane0_genotype` is the genotype in that arena's physical lane 0; lanes
alternate from there. If you load an arena the other way round, change this
and nothing else.

**Read the banner on every run.** It prints, per arena, what lane `T_0` holds
and which region is treated as lit. Then a *Region geometry* block reports
which side of the image each arena's lit region actually occupies, measured
from the data. Arenas built alike should agree. If they don't, you get a
warning — a camera has been moved or an arena rebuilt. Stop there; the two
arenas will give opposite-sign effects and no number below the warning is
worth reading.

### Recordings before 2026-12-17

The Verona camera was mounted 180° out until 2026-12-17. That swaps the
arena's lane parity *and* its lit region, and because the two swaps cancel in
the genotype difference, this version will mis-assign those recordings
without failing — only the region-geometry warning will fire.

**This version cannot analyse Colosseum data recorded before 2026-12-17.**
Use the archived camera-flip version for those, or re-run them alongside new
data only after converting. This note exists so the warning is not mistaken
for a new hardware fault.

## Options

| option | meaning |
|---|---|
| `--tag NAME` | label used in output filenames and the figure title |
| `--rep-names R1 R2` | replicate labels, in the same order as the data roots (default `R1`, `R2`, …) |
| `--exclude Ver:1` | drop `Data_1` from Verona in every replicate |
| `--exclude R2:Ver:1` | drop it from Verona in replicate 2 only |
| `--lights-start`, `--lights-off`, `--post-end` | window boundaries in minutes (`--lights-off` overrides the config) |
| `--min-perc-high 0.90` | drop a fly from a window if its tracking quality falls below this. **Default 0, i.e. off** |
| `--size-cap 40` | zone-crossing count at which point size stops growing |
| `--permutations`, `--seed` | permutation test settings |

### On `--min-perc-high`

On a frame marked `NotFound` the tracker carries the previous position
forward, so the fly is scored as sitting still in its last known zone. That
inflates occupancy and suppresses both crossings and walking. A fly with a
large `NotFound` share is therefore suspect as a whole, which is what this
option is for.

Use it with care. The tracker loses *moving* flies more often than still
ones, so a quality filter preferentially removes the animals that carry the
behaviour, and it can quietly unbalance the design across arenas. In the 2026
male data, filtering at 0.90 removed 15 of 63 flies, almost all from one
arena and skewed towards the most active animals. The tool prints the
breakdown by arena and genotype whenever the filter is on — read it. Decide
the threshold before you look at the outcome, or leave the filter off.

## Outputs

| file | contents |
|---|---|
| `PlacePref_<tag>_flies.csv` | one row per fly × window: `lit`, `transitions`, `walking`, `PercHigh`, `PercNotFound`, `PercIndiscernible` |
| `PlacePref_<tag>_stats.csv` | per replicate × arena and overall, for each window and each measure |
| `PlacePref_<tag>.png` | preference and walking by genotype, one column per window |
| `PlacePref_<tag>_mobility.png` | preference split by whether the fly ever crossed between zones |

### Which number to quote

`PlacePref_<tag>_stats.csv` gives three things for the pooled data:

- `diff` with `welch_p` — the raw pooled difference.
- `block_adjusted_diff` with `block_permutation_p` — the genotype effect with
  replicate × arena as a blocking factor.

Prefer the block-adjusted figure. Arena baselines can differ a great deal and
the genotypes are not always evenly split between arenas, so the raw pooled
difference can come out *smaller than the effect in every single block*. That
happened in the 2026 male data: replicate 1 read +0.099 pooled (p = 0.60)
while both of its arenas were positive, because one arena's controls sat near
the floor.

The per-block rows are there so you can see whether the blocks agree before
you pool at all. If they disagree in sign, pooling averages away a real
problem — check orientation and recording quality first.

### The mobility figure

A fly that never crosses between zones scores the half it was loaded into,
whatever the light is doing. Those flies carry no preference information, and
when immobility is itself genotype-dependent — as it is for activated NPF
females — they can manufacture an apparent preference. The mobility figure
separates them so you can see which group the result is coming from.

If loading flies into the dark half is practical, it removes this ambiguity
at the source.

## Notes

- Lane numbers in the output are as the tracker reports them (`T_0` → `lane 0`),
  so a row can be traced straight back to the raw file.
- A fly is identified by replicate × arena × lane, so clocks and lane numbers
  can repeat across replicates without collision.
- `mm_per_pixel` affects only the walking columns, never occupancy.
- Figures are drawn with plain matplotlib and carry no external style
  dependency, so they render the same anywhere the script runs.
