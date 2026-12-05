#!/usr/bin/env bash
# The v3 guide design, rebuilt on current cau.
#
# Same design and same inputs as 2026-11-18_guide_design_v3, whose outputs
# this run reproduces byte for byte in alignments/, elements/, igvf/ and
# pairs/. Two things are new:
#
#   - annotations/ differs in 287 rows, where `region` moved from UTR to CDS.
#     cau now counts a cut as coding when the base 3' of it along the
#     transcript is coding, so an exon junction counts the same way on either
#     strand (crispr-analysis-utils c0fe1b2).
#   - guide-alignment now warns about the two kinds of no_site entry that are
#     not guides targeting nothing: one whose 5' G is written over the
#     genome's own base, and one that matches the genome at a position with
#     no PAM. Both warnings are in logs/guide_alignment.log; the second
#     named Enhancers_22656 and Enhancers_31157, which are listed with their
#     neighbouring targeting guides in guides_matching_without_pam.tsv.
#
# --element-column and --gene-column are needed because the positive-control
# table names its columns grna_target and response_id; cau defaults to
# element_id and gene_id and refuses the file without them. The same goes for
# --gene-column on the readout panel, which names its gene ids
# intended_target_gene_id.
#
# Run from anywhere; cau comes from the crispr-analysis-utils pixi dev
# environment.
set -euo pipefail

REPO="$(cd "$(dirname "$0")/../.." && pwd)"
CAU_REPO="${CAU_REPO:-$HOME/GitHub/crispr-analysis-utils}"
OUT="$REPO/results/2026-12-04_guide_design_v3"
IN="$OUT/inputs"
STORE="$HOME/Annotations/HG38/GENCODE/gencode.v43.annotation.parquet"
# The same reference as 2026-11-12 and 2026-11-18, md5
# a6da8681616c05eb542f1d91606a7b2f, here uncompressed beside its .bgz.
REFERENCE="${REFERENCE:-$HOME/Annotations/HG38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta}"

cau() { pixi run --manifest-path "$CAU_REPO/pyproject.toml" -e dev cau "$@"; }

cau guide-alignment run \
    --guides "$REPO/metadata/guides.tsv" \
    --reference "$REFERENCE" \
    --tolerate-5p 1 \
    --outdir "$OUT"

cau guide-annotation run \
    --alignment "$OUT/alignments/guide_genome_annotation.tsv" \
    --store "$STORE" \
    --promoter-window 1000 \
    --distance-from midpoint \
    --outdir "$OUT"

cau element-mapping run \
    --alignment "$OUT/alignments/guide_genome_annotation.tsv" \
    --annotation "$OUT/annotations/guide_gene_annotation.tsv" \
    --elements "$IN/elements_combined_v2.bed" \
    --genes "$IN/positive_control_genes_v2.tsv" \
    --element-column grna_target \
    --gene-column response_id \
    --outdir "$OUT"

cau igvf-export run \
    --alignment "$OUT/alignments/guide_genome_annotation.tsv" \
    --mapping "$OUT/elements/guide_element_mapping.tsv" \
    --elements "$IN/elements_combined_v2.bed" \
    --store "$STORE" \
    --genes "$IN/positive_control_genes_v2.tsv" \
    --element-column grna_target \
    --gene-column response_id \
    --promoter-window 2000 \
    --outdir "$OUT"

cau pairs run \
    --guide-metadata "$OUT/igvf/guide_metadata.tsv" \
    --genes "$REPO/metadata/metadata_genes_final.csv" \
    --gene-column intended_target_gene_id \
    --store "$STORE" \
    --max-distance 1000000 \
    --outdir "$OUT"
