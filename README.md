# hiPSC to EC differentiation large screen

Code and results for the CRISPRi TAP-seq screen along hiPSC to endothelial cell differentiation. Terms are defined in [GLOSSARY.md](GLOSSARY.md).

## Layout

- `analyses/YYYY-MM-DD_name/`: one folder per analysis, with its code and README. See [analyses/README.md](analyses/README.md).
- `src/hipsc_ec/`: helpers the notebooks share (house style, guide QC, RNA QC, pysceptre plots), importable as `hipsc_ec` in the pixi environment. A change there reaches every day's notebook at once.
- `results/YYYY-MM-DD_name/`: the outputs of the analysis of the same name, and nothing else. Not in git.
- `metadata/`: the screen's metadata. Final tables are symlinks into the `results/` folder of the analysis that builds them.
- `data/`: inputs, including `data/external/` for files received from outside, kept as received.
- `igv-sessions/`: IGV sessions. `documents/`: slides and reports (not in git).

Files removed from the repo are kept in `../broad-nnfc-hiPSC-to-EC_archive/<date>/`, each with a `MANIFEST.tsv` (path, md5, reason).

## Environment

One [pixi](https://pixi.sh) environment, `pixi.toml` and `pixi.lock` at the root, serves every analysis. Install it once with `pixi install`, then run from an analysis folder:

```sh
pixi run python build_counts.py      # scripts
pixi run edit day0_pysceptre.py      # marimo notebooks (no sandbox: this environment)
```

pixi finds the root manifest from any subfolder and runs the command there. Add a package to the root `pixi.toml`; notebooks with a PEP 723 header pin the same versions, so change both together. `econstyle` comes from the economist-design skill's repo, cloned next to this one as `../economist-design-skill`.

## Contributors
HGRM team at the Broad Institute of MIT and Harvard and Stanford University.
