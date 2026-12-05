Rscript -e 'rmarkdown::render(
  "analyses/2026-02-10_find_best_grna_umi_threshold/kd_effect_size_at_different_threshold.Rmd",
  params = list(
    selected_day = 0,
    grna_threshold = 10,
    threads = 8
  ),
  output_dir = "results/2026-02-10_find_best_grna_umi_threshold/day0_grna10"
)'


Rscript -e 'rmarkdown::render(
  "analyses/2026-02-10_find_best_grna_umi_threshold/kd_effect_size_at_different_threshold.Rmd",
  params = list(
    selected_day = 0,
    grna_threshold = 20,
    threads = 8
  ),
  output_dir = "results/2026-02-10_find_best_grna_umi_threshold/day0_grna20"
)'


Rscript -e 'rmarkdown::render(
  "analyses/2026-02-10_find_best_grna_umi_threshold/kd_effect_size_at_different_threshold.Rmd",
  params = list(
    selected_day = 0,
    grna_threshold = 40,
    threads = 8
  ),
  output_dir = "results/2026-02-10_find_best_grna_umi_threshold/day0_grna40"
)'


Rscript -e 'rmarkdown::render(
  "analyses/2026-02-10_find_best_grna_umi_threshold/kd_effect_size_at_different_threshold.Rmd",
  params = list(
    selected_day = 0,
    grna_threshold = 100,
    threads = 8
  ),
  output_dir = "results/2026-02-10_find_best_grna_umi_threshold/day0_grna100"
)'
> **2026-12-05:** History: the sample sheets it reads (`metadata_sample_full*.tsv`, `metadata_sample_endothelial*.tsv`) moved to `~/GitHub/broad-nnfc-hiPSC-to-EC_archive/2026-12-05/` (MANIFEST.tsv lists each file). The one sample sheet is now `metadata/sample_sheet.tsv` (`metadata_sample_full.fixed.tsv` with its first column named `sample_id`).
