# Design metadata from the original files

Rebuilds every table that describes the screen's design from the **original files** in
`metadata/legacy/` alone, replacing the hand-made `_hg38` / `_final` / `_merged` files that
used to sit beside them. Terms follow `GLOSSARY.md`; the scope rule is `docs/adr/0001`:
design elements record intent only, and nothing here depends on where guides map.

## Run

From this folder, in the repository's pixi environment (root `pixi.toml`):

```sh
pixi install
pixi run marimo edit build_gene_metadata.py   # or `pixi run python build_gene_metadata.py`: ~10 s, GENCODE v43
pixi run marimo edit build_elements.py        # or `pixi run python build_elements.py`: ~1 min, needs the genes file
```

Both start by checking every original against `legacy.md5` and every reference file
(chain, GENCODE) against `references.md5`, and stop if one changed.
Outputs go to `results/2026-12-05_design_metadata/`: the loci at its root, the rest in `genes/` and
`elements/`. Only `genes/` is linked from `metadata/` for now. Nothing intermediate is written.

## Outputs

| file | rows | what |
|---|---|---|
| `genes/metadata_genes_final.tsv` | 296 primer pairs | the target genes in GENCODE v43, by `build_gene_metadata.py`: primers, gene label, index gene, other genes a pair also hits |
| `genes/figures/gene_labels.{pdf,svg,png}` | | target genes by gene label (paper style), with its source-data CSV |
| `ec_screen_16_loci_2mb_locus.bed`, `…_info.tsv` | 16 | the loci, by `build_elements.py`, with the genes file's renames |
| `elements/design_elements_raw.tsv` | 4,374 | by `design_role`: 3,939 `peak` (one per peak per day, unmerged), 409 `tss_targeting`, 26 `validated_enhancer` |
| `elements/positive_control_pairs_raw.tsv` | 325 | design element × target gene, from earlier studies or by design intent |

`design_elements_raw.tsv`: `chrom`/`start`/`end` are BED (start counted from 0). `element_id` is
`chr:start+1-end`, so pasting it into a genome browser shows exactly the BED window, with
`_dayN` on peaks and `_GENE` on TSS-targeting elements. `coordinates_from` is `hg38`
(as given), `hg19_liftover` (UCSC liftOver, hg19ToHg38 chain) or `gencode_v43_tss`.
`intended_gene_id` / `intended_gene_symbol` name the gene a TSS-targeting element was designed
to knock down, and are empty on other rows. They are not the read-out gene, which the genes and
pairs files call `intended_target_gene_*`.
`in_guide_library` says whether the guide library has a guide set for the element: for peaks
and validated enhancers a region that lifts onto it, for TSS-targeting elements a
`<GENE>_TSS_N` set. It uses library labels, never guide alignments.

`positive_control_pairs_raw.tsv`: `source` is the label in the original file
(`WTC11_random_DCTAP_screen`, `Pilot_EC_TAPseq`) or `tss_targeting` for a TSS-targeting element
paired with its intended gene, listed only when that gene is read out. Several sources for one
pair are joined with `;`.

In `metadata_genes_final.tsv`, gene label `positive_control` (27 genes) means "added to the panel
because of a positive-control pair". Being *in* a pair is the pairs file's job: it pairs 248 genes,
because it also counts TSS-targeting elements with their intended gene.

Gene IDs in every table are GENCODE v43 Ensembl IDs without version.

## How each element is made

- **Peaks**: the three `*.300bp.regions.hg38.bed` files as given. They were picked in hg38 and
  lifted to hg19 only because the guide tool needed hg19; lifted back, a library region is its
  peak shifted by 1 bp.
- **TSS-targeting**: `240914_promoters_hg38_filtered.bed` (386, as given, no dedupe), the HAND1/
  KDR/CDH5/PRKD1 windows of `hand_kdr_cdh5_prkd1_promoters.bed` (hg38), the 3 `_TSS` rows of
  `sox2_hey2_dll4_promoter_regions_from_old_file.bed` (lifted), Evvie's 11 TSS points as
  point-251 to point+250 (lifted), and C2CD6, C4orf51, C5orf22, INTS14 and TIMM29, which the library
  targets but no original gives coordinates for: 500 bp around the MANE TSS (5'-most basic if no MANE), TSS
  250 bp from the 5' edge.
- **Validated enhancers**: the `HG38` column of `validate_pairs_from_previous_studies.tsv`. It is
  itself a liftOver of the `HG19` column (check 5), hence `coordinates_from` = `hg19_liftover`.
- Symbols that GENCODE v43 renamed are mapped in `ALIASES` in `build_elements.py`.

## Checks

The builds stop unless these hold:

1. every original and reference file matches its md5;
2. every primer pair maps to one v43 gene by the rule in `build_gene_metadata.py`, with exactly the 4 known renames;
3. 3,788 peak intervals match a library region after liftOver and the 1 bp shift, 122 match
   none, and the 24 library regions that are no peak are all validated enhancers;
5. liftOver of the validated pairs' `HG19` column gives their `HG38` column, 26 of 26;
6. every pair names a design element and a read-out gene, and every promoter target in the guide
   library (`<GENE>_TSS_N`) has a TSS-targeting element;
7. every gene symbol names exactly one GENCODE v43 gene, and every target gene is in v43.

Check 4 and the v3 half of check 6 compared the outputs with the hand-made files, once, before
those were archived (`verify_against_hand_made.py <hand-made dir> <v3 results dir>`):

- the sox2 and Evvie TSS windows reproduce the hand-lifted ones, 3/3 and 11/11;
- of the TSS-targeting windows, 383 equal the hand-made `extra_list_of_targeted_elements_hg38.bed`;
  every other difference is one of: a guide-based edit (`_EM` widenings of TAF3, BMPR1A, SLC24A1,
  NUFIP2, PSMB3, CDH5, HAND1; widened WAPL, MED1, SMAD1; added `_2` windows of LARP1, IGFBP1,
  CBLL1; the `_FIXED` CTNND1, VKORC1, PYCARD), a merge (SMARCA4, CNOT8, CCM2, DROSHA with C5orf22),
  a promoter built here from GENCODE (C2CD6, C4orf51; C5orf22 and INTS14, which the hand-made list
  covered by widening DROSHA's and SLC24A1's windows; TIMM29, which it lacked), or the HAND1 end
  typo (`15447851`) in the old file;
- 32 of 37 study pairs are in v3's `positive_control_genes_v2.tsv`; v3 has the other four on
  guide-edited windows (CTNND1, VKORC1, PYCARD; HAND1 extended to 154576419), and the fifth is
  the NLGN2 discrepancy below.

## Open

- **NLGN2**: Evvie's table pairs the point `chr17:7307456` with NLGN2 as an enhancer; the design
  names that point `TMEM256_TSS`. Both pairs are kept, on the TSS-targeting element
  `chr17:7403887-7404387_TMEM256`.
- **Candidate regions**: `ec_screen_16_loci_all_peaks_all_clusters_for_guide_design.bed` records
  why each peak was picked (selection category, locus). Not joined to the peaks yet.
- **Readout locus genes with their TSS outside the 2 Mb window**: 6 (ARHGAP23, SLC10A7, ZNF609, SUB1,
  HECTD1, ATAD1), 16-151 kb outside. Their locus is the design's, in `index_gene` of `metadata_genes_final.tsv`.
- Merging peaks, promoters and anything by guide set happens in boundary refinement, downstream.
