# Guide-to-element mapping

`build_guide_element_mapping.py`, a marimo notebook: `pixi run edit build_guide_element_mapping.py`.
Scope agreed with the user in a grilling session on 2026-12-07 (Q1–Q11); the review of the 44 cases and
the decisions behind them were settled the same day. Terms follow `GLOSSARY.md`.

## What it does

Maps every guide in the library onto the design and turns **design elements** into **elements**: the
one step where the design meets where guides map (ADR 0001). Scope is the guide-to-element mapping and
its metadata. Pairs and IGVF portal files are separate analyses, still to come.

`analyses/2026-12-07_guide_element_mapping/` holds only code. Outputs go to
`results/2026-12-07_guide_element_mapping/`; the three the rest of the repo reads sit in its `guides/`
folder, which `metadata/guides` links to, as `metadata/genes` links to the design metadata's.
v3 (`analyses/` and `results/2026-12-04_guide_design_v3/`), the baseline compared against in
step 8, was archived on 2026-12-07 in `~/GitHub/broad-nnfc-hiPSC-to-EC_archive/2026-12-07/`.

## Inputs

- `results/2026-12-05_design_metadata/elements/design_elements_raw.tsv`: 4,374 design elements, unique ids; 31 share coordinates with another (the same peak on two days).
- `results/2026-12-05_design_metadata/elements/positive_control_pairs_raw.tsv`: 325 pairs, which fill `putative_target_genes`.
- `results/2026-12-05_design_metadata/ec_screen_16_loci_2mb_locus.bed`: the 16 loci, used for the tiers.
- `metadata/sequencing/hiPSC-EC_feature-reference.csv`: the ordered oligos, 43,778 guides, UTF-8 BOM. Same ids and sequences as `metadata/guides.tsv`.
- `metadata/legacy/guides/240918_EC_TAPseq_CRISPR.full.tsv`: read only for `OligoID` → `guideSet`. Covers every guide; a guide can be in more than one set but has one *guide label*.
- GENCODE v43 store and GRCh38 no-alt FASTA, as in v3's `run.sh`.
- `cau` from the root pixi environment: crispr-analysis-utils `83bb570` (origin/main).

## Steps

1. **Alignment** (the CLI): `cau guide-alignment run --tolerate-5p 1` writes the raw alignment, with `run_metadata/` and `logs/`, under `results/…/alignments/`. Reruns only when the file is missing or its inputs' md5s changed.
2. **Annotation** (Python API, in memory): GENCODE v43, promoter window 1 kb, distance from the midpoint (v3's settings).
3. **Tiers.** Every guide gets a *guide label* (region set, TSS set, safe-targeting, negative control) and a *guide tier* (targeting, safe-targeting = outside every locus and on no design element, guide cluster, stray guide, non-targeting). A *guide cluster* is ≥2 guides in a locus, on no design element, with sites ≤300 bp apart; a *stray guide* is a lone one.
4. **Review.** A guide is reviewed when its label and tier disagree: 147 guides on v3's alignment (31 labelled safe-targeting inside a locus; 31 + 68 TSS-set guides on no design element; 14 region-set, 2 TSS-set and 1 safe-targeting guide that map nowhere). Each case shows its guide sets, its guide count against the 15 designed per element, and what it is near (it may be a missed positive control). The user decides case by case; there is no automatic widening.
5. **Decisions** live in a notebook constant, one line per case: key, decision (widen, new element, leave as is, …) and reason. A check stops the run when a flagged case has no decision, or when a decision names a case that is no longer flagged.
6. **Peaks into elements.** Two peaks become one element only when they were called on *different days*
   and share at least half of the shorter one: the same peak seen twice. Peaks of one day never merge,
   and a chain of distinct peaks that merely touch stays apart. A merged element spans the union of its
   peaks and is named for its days (`_day0_day2`).
7. **The small-element review.** Splitting a chain can leave a peak with few guides. An element with
   fewer than 10 guides *and* a neighbouring peak is reviewed in `PEAK_DECISIONS`, one line per element:
   `join:<element id>` makes the two one element, named like an automatic merge, `keep` leaves it alone.
   The notebook suggests `join` while the joined element stays within 25 guides, around the 15 designed.
   An element that small with no neighbour is kept without a line. Clusters merged through a chain of
   overlaps that still hold a barely-touching pair are listed for the same review.
8. **Elements**: the design elements with both sets of decisions applied.
9. **Element mapping** (Python API, in memory) of every guide site onto the elements. Elements overlap,
   so a site can fall in two: it goes to the element holding its **PAM** (the 3 bp Cas9 must read), then
   to the element most of the guides whose spacers overlap it sit on, then to the nearest element centre.
   A site whose PAM no element holds keeps the element it overlaps most, as cau's IGVF export does.
10. **Comparison with v3** — done once, on 2026-12-07, not kept in the notebook. Per guide, v3's
   `target_class` against ours, and whether the element each gives overlaps the other's (the ids cannot
   be compared: v3's elements came from its own combined file). After the fix below, **43,759 of 43,778
   guides agree on the class and 41,789 of 41,807 targeting guides land on an overlapping element; the
   19 differences are exactly the guides designed on hg19**, which v3 could only call non-targeting and
   section 6 places by near-match. Nothing else differs. The comparison also caught a bug here: a guide
   with two exact sites, `Enhancers_27876`, was placed by element id instead of by cau's `best_site`,
   which is what says which of a guide's sites is the real one. The chooser follows `best_site` first.
11. **Write** (last cell): `guide_element_mapping.tsv`.

## Output

`guides/guide_element_mapping.tsv`: **one row per guide**, every guide of the feature reference exactly
once (43,778). A guide with a site in more than one element is given the one holding the site's PAM
(step 9); `element_ids` holds every element it hit. A guide on no element is named by its
tier, `safe_targeting` or `non_targeting`.

- guide: `guide_id`, `spacer`, `guide_label`, `guide_set`, `guide_tier`
- site: `chr`, `start`, `end`, `strand`, `locus`
- evidence: `site_evidence` (`exact`, `near_match`, `no_site`), `mismatches`, `mismatch_at`, `has_pam`
- element: `element_id`, `element_ids`, `element_category`, `target_class`

The counts quoted here are from the run of 2026-12-07, before the merge rule changed; the notebook's
own output is what is current. Annotation (`genomic_element`, `element_location`) is not done here but
in `2026-12-07_igvf_guide_metadata`, on GENCODE v43 alone, as IGVF expects: a RefSeq-only transcript
over an element, such as a predicted `XR_`, does not make it genic.

`guides/elements.bed`: the elements after the review, coloured by design role.
`guides/elements.tsv`: the same elements as a table, with `design_role`, `change`, `design_element_ids`
and `intended_gene_id`; what `2026-12-07_igvf_guide_metadata` reads.
`guides/guide_sites.bed`: every reviewed site, coloured by guide tier, near-matches in their own colour.
`igv/review.xml` opens both of those with the loci, the review cases and the three ATAC tracks.

## For the pairs analysis

108 of the 3,030 elements are reached by no guide, and they stay in `elements.bed`: 102 are design
regions no guides were ever ordered for (`in_guide_library` false), and 6 are TSS windows that are the
gene's *other* TSS. All 6 are flagged `is_in_positive_control_pair`, so six positive control pairs name
an element no guide reaches and can never be tested: CTNND1, ZNF609, VKORC1 and PYCARD, whose guides
this review moved onto the gene's v43 TSS, and ICA1L and CARF, which the design gave three and two TSS
windows while making guides for only one. The pairs analysis has to pair the element the guides are on.

## Deferred

- ~~How the peaks of different days are handled~~ (decided 2026-12-07): overlapping peaks become one
  element named for its days, `chr10:7855240-7855540_day0_day2_day4`, as the design's own combined file
  did. 3,939 peaks become 2,589, a median of 15 guides each, and guides on more than one element fall
  from 13,541 to 715 — nearly all of those a pair of overlapping promoters, not days.
- **Off-targets** (2026-12-07): deferred, not part of this notebook for now. v3's run is kept as it is, copied to
  `results/2026-12-07_guide_element_mapping/offtargets/` with `offtargets.py` beside this notebook: the five guides the
  pysceptre calibration flagged, NRG PAM, 6 mismatches, one-base bulges. Widening it was measured on chr22: the scan is
  linear in guides, ~20 min for 5 guides, ~120 h for the 2,018 control guides, or ~7 h for those without the bulge
  queries (40 of each guide's 41). Bulges were 4% of v3's sites.
- v3's `NON_TARGETING_GUIDES_TO_CHECK.md`, which reads pysceptre results: downstream of this notebook.
