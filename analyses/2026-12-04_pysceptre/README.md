# pysceptre on the day objects

One marimo notebook per day, starting from the cells that day's QC notebook
kept: `results/2026-12-04_day_objects_qc/day{N}_pass_qc.h5mu`, written by
`analyses/2026-12-04_day_objects_qc`. Each notebook:

- rebuilds the guide calls, the elements, the pairs, the pairwise QC and the
  covariates with the QC notebook's own cells, so they match it;
- runs the pysceptre tutorial's steps (`analyses/2026-11-17_pysceptre_tutorial`):
  the calibration check, the power check, discovery, power and the long-range
  check;
- corrects discovery with Benjamini-Hochberg and with IHW (pyIHW, weighted by
  distance to the TSS, at 5 strata), over the pairs of distal elements and
  enhancers whose gene has at least 1 mean UMI per cell (`in_fdr`), and
  compares the two at the trans level;
- runs the DC-TAP paper's direct/indirect model, and a version with a
  pair-specific indirect rate (`p_direct_pair`, `src/hipsc_ec/dctap.py`);
- stratifies the pairs by gene expression and by element accessibility, and
  tests whether gene-body elements share their promoter's trans effects.

The accessibility plots read the element ATAC table of
`analyses/2026-12-09_element_accessibility`
(`results/2026-12-09_element_accessibility/element_atac_cpm.tsv.gz`); the host
gene cells read the 10x multiome gene pseudobulks of
`broad-nnfc-cmo-multiome`.

Eight cells take long: `calibration_nt`, `calibration_safe`, `power_check`,
`discovery_run`, `gene_fits`, `trans_results`, `body_vs_promoter_promoter_trans`
and `body_vs_promoter_body_trans`. Before the last two were added, a whole day
took about half an hour on a Mac (days 0, 2 and 4: 28, 26 and 31 minutes, about
17 GB at peak). The `save_results` cell writes
`results/2026-12-04_pysceptre/day{N}_discovery_with_power.tsv`: every tested
discovery pair with its q-values, `bh_hit`, power at each effect size, the IHW
weight, `p_direct` and `p_direct_pair`, and how often its gene and its element
are called in the trans tests. The `save_trans` cell writes
`day{N}_trans_results.tsv.gz`: every trans test, with `test` naming the set
(`trans`, the elements in the correction against the cis genes on other
chromosomes; `promoter` and `gene body`, the body-vs-promoter elements against
every readout gene but their own, with `cis_window` for a gene within 1 Mb). A
screened pair has `p_value` NaN. The `ihw_links_bedpe` cell writes
`day{N}_ihw_links.bedpe`: the IHW hits as element-to-TSS arcs for IGV, red for a
negative effect and blue for a positive one, scored by −log10 q. A command-line run also keeps the HTML. After all three days, `pixi run
python write_sidecar.py` writes `discovery_with_power.json` beside the tables: tool
versions, md5s, the filter values (read from each notebook) and per-day counts.

Days 2 and 4 are day 0's notebook with that day's file and labels, regenerated
from it when day 0 changes. They keep day 0's pairwise QC cuts and IHW settings,
so the days compare, and their text attributes day 0's findings to day 0.

| Notebook            | Day |
|---------------------|-----|
| `day0_pysceptre.py` | 0   |
| `day2_pysceptre.py` | 2   |
| `day4_pysceptre.py` | 4   |

## Install and run

Install [pixi](https://pixi.sh), then run this from this folder (one environment, at the repository root, serves every analysis):

```sh
pixi install
pixi run edit day0_pysceptre.py
```

Or, without pixi, `uvx marimo edit --sandbox day0_pysceptre.py`, which reads the
pins from the notebook's PEP 723 header. Change the root `pixi.toml` and that
header together.

To run a day from the command line and keep its outputs:

```sh
pixi run marimo export html --no-sandbox day2_pysceptre.py \
    -o ../../results/2026-12-04_pysceptre/day2_pysceptre.html
```
