# IGVF guide metadata

`build_igvf_guide_metadata.py`, a marimo notebook: `pixi run edit build_igvf_guide_metadata.py`.
Run after `2026-12-07_guide_element_mapping/build_guide_element_mapping.py`, whose `elements.tsv` it
reads. Everything is done with cau's own functions (crispr-analysis-utils `83bb570`), in memory.
Terms follow `GLOSSARY.md`. Scope agreed with the user on 2026-12-07.

## Inputs

- `results/2026-12-07_guide_element_mapping/`: `alignments/guide_genome_annotation.tsv`,
  `guides/guide_element_mapping.tsv` (one row per guide) and `guides/elements.tsv`.
- `results/2026-12-05_design_metadata/`: `elements/positive_control_pairs_raw.tsv` and
  `genes/metadata_genes_final.tsv` (the target genes).
- `~/Annotations/HG38/GENCODE/gencode.v43.annotation.parquet`, and
  `gencode.v43.protein_coding.TSS1bp.bed6` (one TSS per protein-coding gene),
  for the guide annotation and the IGVF part alike; both checked against `inputs.md5`.

## Steps

1. **Guide annotation**: `guide_annotation.annotate_sites` on the one site per guide the mapping
   chose, near-matches included; TSSs from the protein-coding TSS file, promoter window 1 kb and
   distance from the midpoint as v3.
2. **Positive controls.** An element is a positive control when it is a validated enhancer or a
   TSS-targeting element (however it became one, the review's new TSS windows included), or any other
   element overlapping a target gene's TSS. Its genes: the positive control pairs, the intended gene
   of every TSS-targeting element, and the target gene whose TSS it overlaps.
3. **Element annotation**: `igvf_export.classify_elements` on every element, promoter window 2 kb,
   with the genes of step 2 passed as measured. cau calls every validated enhancer an enhancer; one
   within 2 kb of its own target gene's TSS is passed untagged, so it is a promoter like any other
   element. One at another gene's TSS stays an enhancer (user's choice, 2026-12-11).
4. **IGVF table**: `igvf_export.build_table`. Before it, the mapping's guide names become the
   alignment's sequence ids, guides on a safe-targeting element become safe-targeting, and a guide on
   a positive control element is described by it even where the mapping kept a peak. After it, every
   targeting guide on a positive control element is typed `positive control`.

## Output

`results/2026-12-07_igvf_guide_metadata/guide_metadata/`, linked as `metadata/guide_metadata`:

- `guide_gene_annotation.tsv` (+ `_columns.yaml`): one row per guide per gene it falls in.
- `element_annotation.tsv`: one row per element: role, `positive_control`, `genomic_element`,
  `element_location`, `intended_target_*`, `putative_target_genes`.
- `guide_metadata.tsv` (+ `_columns.yaml`): the IGVF per-guide table, one row per guide.

## Known

- The 19 guides placed by near-match have `pam` `NNN`: the alignment holds no site for them.
- Every `genomic_element` call but `enhancer` is against protein-coding genes only (the store's
  `gene_types` and the TSS file); `enhancer` is the design's validated enhancers.
- `genomic_element` comes from the genome alone: with one TSS per gene, TSS-targeting elements at a
  gene's other TSS (PDE4A, RARA, LARP1, …) are `exon` or `intron`, yet positive controls.
- Prototyped against v3 on 2026-12-07 (scratch, not kept), with earlier rules: `classify_elements`
  and `build_table` ran, `annotate_sites` did not, and the final positive-control rule, element swap
  and `type` override were not run or compared. Expected differences: the 19 hg19 guides,
  merged peaks, the review's elements, the 29 safe-targeting-element guides, and
  `putative_target_genes` naming the measured or intended gene rather than every gene of a
  bidirectional promoter.
