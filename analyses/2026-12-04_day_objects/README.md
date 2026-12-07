# Day objects

One h5mu per day (`results/2026-12-04_day_objects/days/day{0,2,4}.h5mu`), on
the guide design in `metadata/guide_metadata` and `metadata/guides` (since 2026-12-07; before, v3).

## How the objects were built

Run in this order, from this folder, with
`pixi run --manifest-path ~/GitHub/crispr-analysis-utils/pyproject.toml -e dev python <script>`:

1. `prepare_channels.py --workdir DIR`: the 110 channels, one at a time
   (about 2 h); the channel files are deleted once the days are assembled;
2. `assemble_days.py`: one object per day;
3. `flag_cells.py`: the QC flags (`pass_qc`) and `cascade.tsv`;
4. `knee_figure.py`, `joint_figure.py`: the figures.

Only the guide design depends on the design folder: `mod/guide/var` and
`mod/guide/uns/{annotation,element_mapping}`. `pixi run python patch_design.py`
rewrites those three from `metadata/` in place, reads them back and checks them, so a new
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

## 2026-12-07

Patched with the new design (`2026-12-07_guide_element_mapping` and `2026-12-07_igvf_guide_metadata`):

```
pixi run python patch_design.py
day{0,2,4}.h5mu: 19,379 of 43,766 guides changed
  targeting 47, type 176, guide_chr/start/end/strand/pam 19, element_location 26,
  genomic_element 3,607, intended_target_name 10,943, intended_target_chr 18,
  intended_target_start 7,767, intended_target_end 11,163, putative_target_genes 3,606
```

The 19 are the hg19-designed guides, now placed (`pam` `NNN`); the target columns follow the merged peaks and
the review's elements; `type` follows the positive-control rule of `2026-12-07_igvf_guide_metadata`.
`uns['element_mapping']` is now one row per guide.
