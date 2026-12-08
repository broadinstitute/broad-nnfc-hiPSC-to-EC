# hiPSC-to-EC CRISPRi TAP-seq screen

A CRISPRi screen of candidate regulatory regions read out by targeted single-cell RNA-seq (TAP-seq) along hiPSC to endothelial cell differentiation.

## Samples

**Channel**:
One lane of a 10x chip loaded with cells of one replicate, day and batch; the unit of sequencing. In tables, `sample_id` and `sample` hold a channel's ID.
_Avoid_: sample (alone), library

**Sample sheet**:
The table with one row per channel, naming its replicate, day, chip, batch and reads.
_Avoid_: sample metadata, Terra table

## Design

**Original file**:
A file received as the record of how the experiment was designed, kept exactly as received.
_Avoid_: raw file, legacy file (for anything edited)

**Locus**:
One of the 16 windows of 2 Mb around an index gene; everything else in the design was picked inside them. A locus can be widened to hold its design elements (TBX3's is wider than 2 Mb).
_Avoid_: region, window

**Index gene**:
The gene a locus was chosen around; each locus has exactly one. A gene is an index gene by the design's choice, whatever its position or later renames.
_Avoid_: central gene, locus gene

**Readout locus gene**:
A target gene listed in a locus by the design, read out for that locus. The index gene is one of them. Belonging to a locus is a fact of the design, not of where the gene's TSS falls.
_Avoid_: locus gene (alone), central gene, gene in locus

**Candidate region**:
A region inside a locus, chosen for one day by its E2G evidence (significant, relaxed, or a sample of a quantile bin), from which peaks were cut.
_Avoid_: candidate peak, element

**Peak**:
A 300 bp region in hg38 called on one day inside a candidate region; the unit the guides were designed against. The same interval called on two days is two peaks.
_Avoid_: element (before guides are mapped), design peak

**Later addition**:
A design element added after the peaks were sent for guide design: a positive control or an extra promoter.
_Avoid_: extra element

**Design region**:
A region as written in an original file, in that file's genome build (hg38 for peaks, hg19 for most later additions).
_Avoid_: peak, guide set

**Guide set**:
The guides designed together against one design region or one intended gene's TSS, or as one kind of control (safe-targeting, negative control), as the guide library labels them; about 15 per design element. A guide can belong to more than one set. A statement of design intent, not of where the guides map.
_Avoid_: guide group, element guides

**Guide label**:
The kind of guide set the library puts a guide in: region set, TSS set, safe-targeting or negative control. The lab's intent, exactly one per guide.
_Avoid_: guide type, guide category, annotation

**Guide tier**:
Where a guide maps relative to the design: a *targeting guide* overlaps a design element, a *safe-targeting guide* maps outside every locus and overlaps no design element, a *non-targeting guide* matches nowhere in the genome, and a guide inside a locus that overlaps no design element is part of a *guide cluster* or is a *stray guide*. Independent of the guide label; a guide whose tier disagrees with its label is reviewed.
_Avoid_: guide class, target class (that's the tool's own column)

**Safe-targeting guide**:
A guide that maps outside every locus and overlaps no design element. Stricter than overlapping no element: a guide labelled safe-targeting that lands inside a locus is not one.
_Avoid_: safe guide, control guide

**Guide cluster**:
Two or more guides inside a locus that overlap no design element and whose sites are no more than 300 bp apart; it waits for review, and may be an element missing from the design.
_Avoid_: candidate element (a candidate region is something else), missing peak

**Stray guide**:
A guide inside a locus that overlaps no design element and has no other such guide within 300 bp; it waits for review.
_Avoid_: orphan guide, singleton

**Design element**:
A design region in hg38 (lifted when its original is hg19), unmerged, before any use of where the guides map.
_Avoid_: lifted element, final element

**Element**:
A design element after its boundaries are adjusted to where the guides map, and after peaks called on
different days at the same place are merged into one; the unit a guide targets in the analysis. Elements
may overlap, and a guide belongs to exactly one of them: the one holding its PAM.
_Avoid_: peak, region

**TSS-targeting element**:
A design element whose guides were designed to knock down a named gene, its *intended gene*, by targeting that gene's TSS. A statement of intent, not of what the element overlaps.
_Avoid_: promoter, promoter element

**Intended gene**:
The gene a TSS-targeting element was designed to knock down.
_Avoid_: promoter gene, target gene (that's the readout)

**Validated enhancer**:
A design element that earlier studies showed to regulate a gene, added to the design as a positive control.
_Avoid_: validated element, known enhancer

**Safe-targeting element**:
A stretch of a gene desert tiled by safe-targeting guides, taken as one element so that those guides are grouped the way a design element's guides are. It has no intended gene, and it is a control, never a discovery target. Its coordinates come from the guides, so it exists only after the review, not in the design.
_Avoid_: control element, safe element

**Design role**:
Why an element is in the design: a peak, a TSS-targeting element, a validated enhancer or a safe-targeting element.
_Avoid_: category, element type (those suggest the genomic class)

**Genomic class**:
What an element overlaps in the gene annotation, decided in priority order: protein-coding before lncRNA, then promoter, exon, intron, otherwise intergenic.
_Avoid_: category, element type

**Target gene**:
A gene read out by a TAP-seq primer pair.
_Avoid_: readout gene, primer gene

**Gene label**:
Why a target gene is in the panel, exactly one per gene: a readout locus gene, a positive control (added because earlier studies paired it with an element), a housekeeping gene, or a marker of day 0, 2 or 4. A positive-control label is not the same as being in a positive control pair.
_Avoid_: readout role, role, annotation, gene type, gene category

**Positive control pair**:
A design element and a target gene that earlier studies showed, or the design intends, to be a regulatory pair: a validated enhancer with its gene, or a TSS-targeting element with its intended gene when that gene is read out. A design element or target gene that belongs to one is *in a positive control pair*.
_Avoid_: positive control (alone), validated pair
