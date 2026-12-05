# Non-targeting guides to check

Flagged 2026-12-03. Checked against the genome 2026-12-04: see
[Findings](#findings-2026-12-04). One of the eleven is explained, ten are not.

`alignments/guide_genome_annotation.tsv` calls every guide in
`non_targeting_guides_to_check.tsv` `no_site`: no exact match in the genome,
which is why the screen uses them as non-targeting controls. But `cau
guide-alignment` reports exact matches only, and dCas9-KRAB tolerates a few
mismatches. In the hiPSC-to-EC pysceptre calibration
(`broad-nnfc-hiPSC-to-EC/analyses/2026-11-23_pysceptre`), some of these guides
lower one gene's expression on their own. The strongest is TSS_5175: DDX56 at
0.34 times its expression in all cells, in day 0. A guide with no site at all
should not do that, so these guides probably do bind somewhere.

## What the table holds

One row per guide whose cells drive a non-targeting calibration hit (Benjamini-Hochberg at 0.2):

- `gene`, `days`: the gene it moves, and the days the hit appears.
- `gene_fold_in_guide_cells`: the gene's mean expression in that guide's cells
  over its mean in all cells, depth-normalised (about 40 cells per guide).
- `min_calibration_p`: the smallest calibration p-value among those hits.
- `evidence`: `strong` for a drop to 0.65 or below, `weak` otherwise. The weak
  rows, including day 2's three increases, rest on about 40 cells and may be
  chance.

## To check

1. ~~Align the `strong` spacers allowing mismatches and bulges~~ — done, for
   mismatches with no seed assumed and for one-base DNA and RNA bulges; see
   Findings.
2. ~~Check `240913_EC_TAPseq_TSS_1927` against the design.~~ — done: it binds
   POLDIP2's promoter, better as a bulge than as a mismatch.
3. ~~Any guide confirmed to bind: leave it out of the calibration's control
   guides.~~ — done for day 0: `EXCLUDED_CONTROL_GUIDES` in
   `analyses/2026-11-23_pysceptre/day0_pysceptre.py` drops `TSS_1927`,
   `TSS_5175`, `TSS_5387`, `TSS_5336` and `TSS_5087`, which are the top guide
   of 12 of the 14 hits, and the calibration comes back clean.

### Still open, 2026-12-04

- **Days 2 and 4 have no exclusion.** Only day 0 carries
  `EXCLUDED_CONTROL_GUIDES`. Day 2's three hits are driven by `TSS_5101`
  (PRKCSH), `TSS_5068` (HAND1) and `TSS_5050` (TBX3), a different set that
  has never been searched for off-target sites; day 4 had no hit. Point
  `offtargets.py`'s `GUIDES` at those three to run the same search.
- **The day 0 hit list was only ever read 10 of 14 deep**, and the per-guide
  table 10 of its 210 rows, because that is what the saved report
  serialised. Re-running `calibration_hits` lists both in full, and may name
  further guides to exclude.
- **The two guides in `guides_matching_without_pam.tsv`** —
  `Enhancers_22656` and `Enhancers_31157` — are still flagged, not decided:
  drop them from the analysis, or keep them as controls.
- **Four effects have no mechanism.** DDX56, KIFC2, PIF1 and TOP2A move
  reproducibly in the cells of `TSS_5175`, `TSS_5387`, `TSS_5336` and
  `TSS_5087`, and none of those guides has a binding site that explains it.
  See the Findings sections below for what has been ruled out.
- **Relax `identical_guide_sets` to a near-match.** The tutorial's cell
  groups cells with exactly the same guides; day 0 has clusters that differ
  by a guide or two and so escape it -- 9,548 cells, 2.2% of the QC'd set,
  at a Jaccard of 0.8. Belongs to the QC notebooks, not here.
- **Bulges of two or more bases were not searched**, and bulged readings were
  allowed only 3 mismatches besides the bulge. A two-base bulge is a weaker
  binding model again, so this is a thin remaining lead rather than a gap.

## Findings 2026-12-04

### The 45 substituted-G guides were already fixed, before this calibration

`results/2026-11-12_guide_design_v2` called 527 guides `no_site`, and
`element_mapping` turns every `no_site` guide into `non_targeting`. 45 of
those do have a site: the designer wrote a `G` over position 1 of a real
20-nt protospacer rather than adding a 21st base, which leaves no length cue,
so an exact 20-base search found nothing. All 45 are 20-nt oligos, all start
with `G`, and the genome holds `A` (17), `C` (16) or `T` (12) there, never
`G`; positions 2-20 and the PAM match exactly. Twelve are promoter guides for
genes this screen reads out: four HAND1, six CDH5, two PRKD1.

**This was already found and fixed.** `results/2026-11-18_guide_design_v3`
rebuilt the design with `--tolerate-5p 1` on 2026-11-18 and moved all 45 back
to `targeting`: `no_site` 527 - 482, `targeting` 41,743 - 41,788, pairs
500,345 - 500,985. Its `run.sh` records why.

**The calibration behind this table is therefore not affected.** The day
objects under `results/2026-11-12_day_objects/days` were rebuilt on
2026-11-18 at 17:34, after v3 was written at 13:31, and the pysceptre run is
2026-11-23. The hits below were already computed against the clean 482-guide
control set, so removing the 45 and rerunning would change nothing.

### The eleven flagged guides

Searched with a 12-nt seed (`cau guide-alignment --tolerate-5p 8 --pam-only`):
the 12 PAM-proximal bases and an `NGG` PAM must match exactly, the 8
PAM-distal bases are free. Hits were then annotated with `cau
guide-annotation` against GENCODE v43 and compared with the gene each guide
moves.

**`TSS_1927` is explained.** It has a site at `chr17:28357489-`, 16 of 20
bases pairing with all four mismatches at positions 1-4, a canonical `CGG`
PAM, inside POLDIP2's promoter and **27 bp from its TSS**:

```
guide   GGAACCGCCCGGCCGCGGGT
genome  AACGCCGCCCGGCCGCGGGT CGG
        ^^^^
```

A perfect 16-nt seed at a TSS is a credible dCas9-KRAB binding site, and
POLDIP2 is the gene whose expression drops to 0.43. This guide binds; it is
not a non-targeting control. Note the file's original hunch was right for the
wrong reason: `TSS_1927` is not alone below TSS_5000 — 43 `no_site` guides
are, and 32 of those are the rescued ones above.

**The other ten are not explained.** None has a seed hit anywhere near the
gene it moves. Their closest genomic match, over all seed hits:

| guide | gene | sites | fewest mismatches | genes at those sites |
|---|---|---:|---:|---|
| TSS_5433 | RPL4 | 15 | 4 | LSAMP, NPS, RNASE9 |
| TSS_5050 | TBX3 | 9 | 4 | RPRM, TREML2 |
| TSS_5087 | TOP2A | 17 | 4 | AGTPBP1, IRF4 |
| TSS_5175 | DDX56 | 20 | 5 | ABRA, CEP97 |
| TSS_5387 | KIFC2 | 1 | 5 | MINAR2 |
| TSS_5336 | PIF1 | 1 | 5 | TYW1 |
| TSS_5101 | PRKCSH | 1 | 5 | TSHZ3 |
| TSS_5440 | ABCE1 | 3 | 5 | TCHP |
| TSS_5068 | HAND1 | 4 | 5 | CLEC18C, PDPR, TLDC2 |
| TSS_5030 | MRPL4 | 1 | 6 | PARP16 |

Four or more mismatches, none of them near the gene. The near-match
explanation fails for all ten, including TSS_5175 (DDX56 at 0.34), the
strongest hit in the set.

What this does **not** rule out, and what a `cas-offinder` run would still
test: a bulge, or a mismatch inside the 12-nt seed. Both are weaker binding
models than what was searched here, so a site they found would be a weaker
explanation than the one TSS_1927 has.

### Two "non-targeting" guides sit inside targeted elements

`no_site` holds two different things, and only one of them is a guide that
targets nothing. Of the 482, **480 are absent from the genome** and **2 match
it exactly at a position with no `NGG` PAM**. Those two are in
`guides_matching_without_pam.tsv`, and the run's log names them:

| guide | site | genomic PAM | 1 bp away | element |
|---|---|---|---|---|
| `Enhancers_22656` | chr15:64961105+ | `GGC` | `Enhancers_22655` | chr15:64961042-64961342_day0 |
| `Enhancers_31157` | chr17:38465058+ | `GCG` | `Enhancers_31158` | chr17:38464777-38465077_day2 |

Both sit in the middle of a densely tiled element — 14 targeting guides
around `22656`, about 20 around `31157` — one base from a real targeting
guide. The design tiled consecutive positions and kept windows that have no
PAM; these are two of those, not corrupted entries.

Neither genomic PAM is `NGG` or even `NAG`, so neither should bind, and
`element_mapping` currently calls both `non_targeting`. **Flagged, not
removed**: whether to drop them from the analysis or keep them is still open.
A control that rests on "probably does not bind" while sitting inside a
perturbed element is worth deciding deliberately.

### The other two odd 20-mers

- `Enhancers_31159` — absent as written. It overlaps `31157` at the same
  chr17 locus; the genome's window there is `GCAACACAGTGGTCAGTGGC` with a
  valid `GGG` PAM, while the oligo ends `...GGG`. One wrong base at position
  20, the PAM-proximal end: a design slip, or a variant. Not checked against
  dbSNP or a WTC11 genotype.
- `Enhancers_31616` — absent. Its best seed hit carries 3 mismatches at
  positions 1-3 near KMT2E, 80 kb from any TSS; nothing suggestive.

### `TSS_5379` recurs across hit groups, and it is chance

The calibration draws **668 fake targets of 15 guides each** from the 482
controls, so a control lands in about 3.1% of them and in 0.3 of the 10 hit
rows the report shows. `TSS_5379` is in **4** of them (POLDIP2, C5orf22,
TOP2A, KIFC2) and `TSS_5175` in **3**. For one guide P(4 of 10) is 1.6e-4;
across 482 controls, about 8% that any one reaches 4. The groups overlap, so
the table is not 10 independent failures.

Recomputing each control's fold change on the hit genes (the notebook's own
statistic: depth-normalised mean in the guide's cells over its mean in all
QC'd cells; on a slightly different cell set it returns 0.387 for `TSS_5175`
on DDX56 against the notebook's 0.344):

| gene | `TSS_5175` | rank/482 | `TSS_5379` | rank/482 |
|---|---:|---:|---:|---:|
| DDX56 | **0.387** | **1** | 1.045 | 335 |
| POLDIP2 | 1.023 | 280 | 1.014 | 262 |
| C5orf22 | 1.018 | 275 | 0.908 | 139 |
| TOP2A | 1.099 | 345 | 0.901 | 82 |
| KIFC2 | 0.709 | 56 | **0.627** | **22** |
| DYNC1LI2 | 1.131 | 389 | **0.699** | **4** |

`TSS_5379`'s low values here do not survive the selection: it sits in four of
these groups, and a member of a group that hit is expected to lean the hit's
way on that gene. Over **all 292 readout genes**, counting the genes where a
control falls in the bottom 5% of controls, `TSS_5379` has 44 and ranks
**140 of 482** (median 38, p95 64, max 127), with a median fold of 0.972. It
is an ordinary control. Its share of the KIFC2 drop is about 0.02 of 0.21
(37 cells of 640 at 0.63).

**`TSS_5175` is the opposite, and the finding is sharpened.** It is the
lowest of all 482 controls on DDX56, and across the same 292 genes it has 36
low genes, rank **261 of 482** — dead centre. The effect is confined to one
gene rather than a sick-cell signature, which is what a real off-target looks
like, and still no genomic site explains it.

Caveats: the fold change is a ratio of depth-normalised means, without the
covariates the test itself uses, so some spread is channel composition;
`TSS_5379` has 37 cells under this filter. Neither guide has been seed
searched (only the eleven flagged were), so "no exact site" is all three
aligners establish. The best blat match is 16 bp for `TSS_5175` and 18 bp for
`TSS_5379`, both partial.

### Mismatches and bulges: only `TSS_1927` has a site at its gene

`offtargets/` beside this file holds every site the five guides could occupy: an `NRG` PAM,
and the spacer within 6 mismatches, or within 3 mismatches of a reading that
leaves one base unpaired on either side -- a DNA bulge (a genomic base
nobody pairs) or an RNA bulge (a guide base nobody pairs). 62,581 sites,
2,457 of them bulged. Mismatches may fall anywhere, the seed included, and
`NAG` is searched as well as `NGG`: everything the `cau --tolerate-5p 8`
search could not do.

cas-offinder did not produce these. It is installed and its only OpenCL
device is the Apple GPU, which has no CPU device to fall back on; that
kernel reports hits it has not found (226 of 234 rows in a 3-mismatch test
were 10-20 mismatches away, all labelled 0), so
`offtargets.py` beside this file scans directly. It
recovers planted bulge sites, returns exactly the 8 cas-offinder rows that
did recount correctly, and its no-bulge rows reproduce the mismatch-only run
60,124 of 60,124.

A site binds only if the 12 PAM-proximal bases pair, so those are the rows
that matter:

| guide | gene | sites | bulged | within 1 Mb of the gene | seed intact there |
|---|---|---:|---:|---:|---|
| `TSS_1927` | POLDIP2 | 9,304 | 421 | 15 | **3, one in the gene** |
| `TSS_5175` | DDX56 | 17,166 | 675 | 20 | none |
| `TSS_5087` | TOP2A | 26,551 | 1,096 | 37 | none |
| `TSS_5336` | PIF1 | 6,541 | 210 | 2 | none |
| `TSS_5387` | KIFC2 | 3,019 | 55 | 0 | none |

**`TSS_1927`'s site reads better as a bulge.** At `chr17:28,357,489-`,
inside POLDIP2 and 27 bp from its TSS, the straight reading costs 4
mismatches at positions 1-4; allowing one unpaired genomic base after guide
base 2 costs **2**, at positions 2 and 5, with the PAM-proximal 15 intact:

```
guide   GGA-ACCGCCCGGCCGCGGGT
genome  GAACGCCGCCCGGCCGCGGGT CGG
         ^  ^
```

That is a better fit than anything else this guide has in the genome, and
the only seed-intact site any of the five has on the chromosome of the gene
it moves.

**The other four gain nothing from bulges: zero bulged sites within 1 Mb of
their gene.** Not one, for any of them. `TSS_5175` -- the strongest hit in
the screen, DDX56 at 0.34 and the lowest of all 482 controls -- has 675
bulged sites genome-wide and none on chr7. Its nearest site of any kind
within 1 Mb is 6 mismatches with the seed broken, 12 kb away.

So for DDX56, KIFC2, PIF1 and TOP2A the binding explanation is exhausted at
one bulge and six mismatches. Those effects are specific (`TSS_5175` sits at
rank 261 of 482 across all 292 readout genes, so its cells are not merely
sick) and they are not a batch artefact (its 68 QC'd cells fall in all four
channels in the expected proportions). Something moves those genes; dCas9-KRAB
sitting next to them does not.

### The internal-PAM register, tried and empty

`TSS_5175`'s spacer carries three canonical `NGG` triplets of its own, at
offsets 11-13 (`AGG`), 14-16 (`AGG`) and 17-19 (`CGG`). The last leaves a
17-nt protospacer with the guide's own final three bases as the PAM, which is
a working truncated guide, so the genome was searched in that register too:
the 17-mer `GCCCATACCGTAGGAGG` with any `NRG` after it.

299 sites at 3 mismatches or fewer, **one** of them with the 12 PAM-proximal
bases intact, and that one is on chr9. The only chr7 site is 428 kb from
DDX56 and mismatched at guide bases 14 and 15, inside the seed. The 14-nt and
11-nt registers were not searched: a 14-mer has about 11 chance matches per
strand in a genome this size and an 11-mer about 740, so neither can tell a
site from noise.

So for `TSS_5175` the binding explanation is closed over exact matching, six
mismatches with no seed assumed, `NAG` PAMs, one-base DNA and RNA bulges, and
the truncated register. The effect is reproducible, specific to DDX56 and not
a batch artefact, and it has no site.

### Three technical explanations for DDX56, all tested, all negative

`TSS_5175` has no binding site, so the alternative is that its cells are not
what they look like. Three readings were put to the day 0 object.

**Its cells do carry more guides, and that is not the cause.** The 68 QC'd
cells carry a median of 8 guides against 3 for all cells, but that is the
size bias every guide enjoys -- a cell with more guides is likelier to carry
any given one -- and against the other 482 controls `TSS_5175` ranks 65th,
not first. None of its cells carries 50 guides or more. Dropping its
highest-MOI cells makes DDX56 **more** extreme, not less: 0.387 over all 68,
0.363 over the 62 carrying fewer than 25 guides, 0.361 over the 54 carrying
fewer than 15.

**No guide co-infects with it.** What looks like co-infection is five cells
in channel 5 that share 29 or 30 of their ~30 guides with each other -- one
cell under five barcodes, not five cells. They are why dozens of unrelated
guides appeared in "6 of 68" cells. Separately, the library contains **no
guide aimed at DDX56 at all**, so no co-infecting guide could have hit it
directly.

**Reads cannot have been misassigned to it.** No other guide in the library
is within 4 mismatches of `GCCCATACCGTAGGAGGCGG`; the nearest is 5 or more.
There is no neighbour for a sequencing error to come from.

### Near-duplicate cells, 2.2% of day 0

Looking for the co-infection partner turned up five cells in channel 5 that
share 29 or 30 of their ~30 guides: one cell under five barcodes.

**This is already a known effect, and there is a cell for it.**
`identical_guide_sets`, in `analyses/2026-11-17_pysceptre_tutorial` and
carried into the day QC notebooks, groups cells carrying exactly the same
three or more guides and asks whether a group sits in one channel more often
than channel sizes alone would put it there. It separates clones, whose cells
spread over a replicate's channels, from one cell read as several barcodes,
which stay in one channel and split the RNA between them, and it tests the
second against gene UMIs. That cell was not run in the saved session, so its
count for day 0 is not on record here.

What today adds is only that the groups need not be **exact**. Taking the
68,537 QC'd cells carrying 8 or more guides and comparing those that share
their two rarest guides, 8,169 pairs overlap by a Jaccard of 0.8 or more,
covering 9,548 cells, 2.2% of the QC'd set, and 90% of the pairs sit inside
one channel (5: 3,429 pairs, 4: 2,290, 1: 2,224, 8: 226). The channel 5
cluster above carries 31, 30, 30, 29 and 29 guides, so an exact-set grouping
would split it. Relaxing `identical_guide_sets` to a near-match is the change
worth making; a second check is not.

It did not create the DDX56 effect -- removing those cells strengthens it --
but copies of one cell are not independent observations, which is what an
element's p-value assumes.

## Caveat: broad responders

Two of the genes are among the screen's most frequent trans responders in day 0:
TOP2A is called against 22 of 851 elements on other chromosomes and ABCE1 against
17 of 878, against about 0.2% for a typical gene. A drop in these genes may
come from a general effect on the cells (slower growth, for TOP2A) rather than
a site near the gene, so for `240913_EC_TAPseq_TSS_5087` (TOP2A) and
`240913_EC_TAPseq_TSS_5440` (ABCE1) a missing near-match would not clear the
guide. The other genes are called in trans rarely or not at all (DDX56 1 of
879, POLDIP2 0 of 851, PIF1 2 of 900, MRPL4 2 of 920, RPL4 0 of 903, PRKCSH 1 of
920; KIFC2, TBX3 and HAND1 have no trans test), so a near-match is the likelier
explanation for them.

## Limits

- Source: the saved pysceptre HTML reports for days 0, 2 and 4 (day 4 had no
  non-targeting hit). Day 0 had 14 hits, but the report's table shows its first
  10 rows only, so up to 4 more guides are missing here, and the per-guide
  table beneath it serialised 10 of its 210 rows. Rerunning `calibration_hits`
  in the day 0 notebook lists both in full.
- The genome is `GRCh38_no_alt_analysis_set_GCA_000001405.15`, primary contigs
  only. A guide whose site lies on an alt contig would read as `no_site`.
- The seed search required an exact 12-nt PAM-proximal match and an `NGG` PAM.
  It cannot find a site with a mismatch inside the seed, a bulge, or an `NAG`
  PAM, and it does not score hits by mismatch position.
- The ten unexplained hits have no contamination to blame: the calibration
  already used v3's clean control set. Whatever moves those genes is still
  unaccounted for.
