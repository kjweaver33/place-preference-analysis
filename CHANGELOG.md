# Changelog

Versions follow `__version__` in `place_preference.py`.

## 1.0 - 2026-12-17

First packaged release.

### Added
- Genotype loading declared per arena in a JSON config (`lane0_genotype`),
  never inferred. `--config` is required, and every run prints the assignment
  it used before any result.
- Region-geometry check: reports which side of the image each arena's lit
  region occupies and warns when arenas disagree, which means a camera has
  moved or an arena has been rebuilt.
- Any number of replicates, each with its own clock. A fly is identified by
  replicate x arena x lane.
- Statistics table with per replicate x arena blocks and a block-adjusted
  permutation test for the genotype effect.
- Mobility figure splitting flies by whether they ever crossed between zones.
- Optional tracking-quality filter (`--min-perc-high`), **off by default**:
  the tracker loses moving flies more often than still ones, so filtering
  preferentially discards the animals carrying the behaviour.

### Known limitation
- Colosseum recordings made before 2026-12-17 came from a Verona camera
  mounted 180 degrees out. This version does not handle that and will
  mis-assign them; see the README.

### Provenance
- The walking calculation is a port of the R pipeline's
  `Tracker.Calculate.SpeedsAndFeeds` / `MovementTypes` / `Sleep`, checked
  against R on a 64-fly dataset: max |difference| = 5e-16.
