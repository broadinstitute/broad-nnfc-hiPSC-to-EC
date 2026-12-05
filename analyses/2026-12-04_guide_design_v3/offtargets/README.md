# Off-target sites for the five suspected binders

`offtarget_sites.tsv` — every site in
`GRCh38_no_alt_analysis_set_GCA_000001405.15` that `TSS_1927`, `TSS_5175`,
`TSS_5087`, `TSS_5336` or `TSS_5387` could occupy: an `NRG` PAM, and the
spacer within 6 mismatches, or within 3 mismatches of a reading that leaves
one base unpaired on either side. 62,581 rows, 2,457 of them bulged.

Built by `offtargets.py` beside this folder, not by
cas-offinder: see that file's docstring for why. Its no-bulge rows reproduce
the earlier mismatch-only run exactly, 60,124 of 60,124.

| column | |
|---|---|
| `guide` | the alias, without the `240913_EC_TAPseq_` prefix |
| `chr`, `start`, `strand` | 0-based start of the genomic window, as `cau` reports a protospacer |
| `bulge` | `none`, or `DNA1@p` / `RNA1@p`: one genomic base unpaired after guide base `p-1`, or guide base `p` unpaired |
| `genomic_site` | the genome's own bases, 19, 20 or 21 of them as the bulge dictates |
| `pam` | the genome's own three |
| `mismatches` | besides the bulge |

A site binds only if the 12 PAM-proximal guide bases pair, so `mismatches`
alone does not rank these: where the mismatches fall is what matters.
Bulges of two or more bases are not searched.
