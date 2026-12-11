# Guide depletion across days

Which elements' guides are carried by fewer cells on day 2 or day 4 than on
day 0, relative to non-targeting guides, consistently across the four
replicates.

## Run

From this folder, in the repository's pixi environment (root `pixi.toml`):

```sh
pixi install
pixi run python build_counts.py    # a few minutes: reads the three QC outputs
pixi run python test_depletion.py  # a few minutes: the fit, then 20 calibration fits
```

Or the whole analysis, with its plots, in the marimo notebook `guide_depletion.py`
(`pixi run edit guide_depletion.py`). It does what the two scripts do and writes the
same files to `results/2026-12-04_guide_depletion/`, and adds:

- the day 4 vs day 2 contrast (`depletion_day4_vs_day2.tsv`);
- a check of TREAT at its own edge: safe-targeting pseudo-elements thinned to a true
  log2 FC of −log2(1.2), whose p-values should be close to uniform (`edge_calibration.tsv`);
- the share of cycling cells (the panel's G2/M and S genes, Tirosh et al. 2016) among
  those carrying each element's guides, against non-targeting guides (`cycling.tsv`);
- library sizes, volcanoes per contrast and the calibration Q–Q plots.

## What it does

`build_counts.py` reads `results/2026-12-04_day_objects_qc/day{0,2,4}_pass_qc.h5mu`
(QC'd cells, after the shared-guide filter). For each of the 12 replicate ×
day samples it counts the cells with a called guide (20 UMIs; checked to equal
`X >= 20` in every file) of each element, a cell counted once per element.
Elements are targeting and positive-control guides grouped by target
coordinates, as in the QC notebooks. The library size of a sample is its
non-targeting guide calls.

`test_depletion.py` fits edgePython's (edgeR's) quasi-likelihood
negative-binomial GLM, `~ replicate + day`, and tests day 2 and day 4 against
day 0, with Benjamini-Hochberg over the 3,392 elements:

- **TREAT, H0 |log2 FC| ≤ log2(1.2)**: the main test (`PValue`, `FDR`);
- **plain, H0 log2 FC = 0**: kept as `PValue_vs0`, `FDR_vs0`.

The null is 20 random partitions of the 1,507 safe-targeting guides into
15-guide pseudo-elements, each fitted alongside the real elements.

## Results (2026-12-04)

| | Day 2 vs day 0 | Day 4 vs day 0 |
|---|---|---|
| Elements at FDR < 0.05, TREAT 1.2-fold | 0 | 31 (29 depleted) |
| Null p < 0.05, TREAT (at most 5%) | 0.1% | 0.3% |
| Null p < 0.05, plain (expect 5%) | 6.1% | 10.4% |
| Null median log2 FC | +0.04 | +0.07 |

The plain test is not calibrated on day 4: safe-targeting guides drift about
+0.07 log2 against non-targeting ones by day 4, in every replicate, and a
shift that small makes the null significant. TREAT is calibrated on both days.

Most depleted on day 4: two elements at the FOXH1 TSS (−1.57, −1.43), KDR's
promoter (−1.42) and seven elements near KDR on chr4 (−0.85 to −1.68), HAND1
(−1.19, −0.77), and fitness genes (LSM6, NSRP1, SCFD1, TIPIN, PDCD7, MED1,
SDF2, GEMIN5, DDX56, CDC6, DNM2, SPAG5, TAF3). Enriched: CBLL1 (+1.14) and TBX3
(+0.76).

What this shows: those guides are carried by fewer cells on day 4, beyond
chance, in every replicate, relative to non-targeting guides. It does not say
why: slower expansion and loss before loading give the same counts. The
depletion is already there among all captured barcodes, before QC, and the
missing cells do not reappear below the 20-UMI threshold.
