# Day objects

One h5mu per day (`results/2026-12-04_day_objects/days/day{0,2,4}.h5mu`), on
the guide design of `results/2026-12-04_guide_design_v3`.

## How the objects were built

Run in this order, from this folder, with
`pixi run --manifest-path ~/GitHub/crispr-analysis-utils/pyproject.toml -e dev python <script>`:

1. `prepare_channels.py --workdir DIR`: the 110 channels, one at a time
   (about 2 h); the channel files are deleted once the days are assembled;
2. `assemble_days.py`: one object per day;
3. `flag_cells.py`: the QC flags (`pass_qc`) and `cascade.tsv`;
4. `knee_figure.py`, `joint_figure.py`: the figures.

Only the guide design depends on the design folder: `mod/guide/var` and
`mod/guide/uns/{annotation,element_mapping}`. `patch_design.py --design DIR`
rewrites those three in place, reads them back and checks them, so a new
design does not need the channels rebuilt.

## 2026-12-04

The channels were built in November (`results/2026-11-12_day_objects`, archived on 2026-12-07 in
`~/GitHub/broad-nnfc-hiPSC-to-EC_archive/2026-12-07/`). The
objects here are copies of those, patched with today's v3:

```
python patch_design.py --design results/2026-12-04_guide_design_v3
day0.h5mu: 0 of 43,766 guides changed {}
day2.h5mu: 0 of 43,766 guides changed {}
day4.h5mu: 0 of 43,766 guides changed {}
```

The guide var already matched, and the annotation and element-mapping tables
read back equal to the design's. Against the 2026-11-18 v3 (as carried by the
old QC outputs), today's v3 differs only in the annotation's `region`: 287
guides moved from UTR to CDS.
