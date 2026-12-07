# Guide design v3

Run with `run.sh`; `build_inputs.py` built `inputs/`.

> **2026-12-05:** History for `build_inputs.py`: `validate_pairs_from_previous_studies_final.tsv` and `data/design_peaks/elements_combined.bed` moved to `~/GitHub/broad-nnfc-hiPSC-to-EC_archive/2026-12-05/` (MANIFEST.tsv lists each file).

> **2026-12-07:** `build_inputs.py` read `results/03-2025-10-24_create_sceptre_input`, now in `~/GitHub/broad-nnfc-hiPSC-to-EC_archive/2026-12-07/results/`. `inputs/` is already built, so `run.sh` does not need it. `2026-12-05_design_metadata` rebuilds the design from the originals; its output, after guide-based refinement, is to be compared with `inputs/elements_combined_v2.bed`.
