# hiPSC to EC differentiation large screen

Code and results for the CRISPRi TAP-seq screen along hiPSC to endothelial cell differentiation. Terms are defined in [GLOSSARY.md](GLOSSARY.md).

## Layout

- `analyses/YYYY-MM-DD_name/`: one folder per analysis, with its code and README. See [analyses/README.md](analyses/README.md).
- `results/YYYY-MM-DD_name/`: the outputs of the analysis of the same name, and nothing else. Not in git.
- `metadata/`: the screen's metadata. Final tables are symlinks into the `results/` folder of the analysis that builds them.
- `data/`: inputs, including `data/external/` for files received from outside, kept as received.
- `igv-sessions/`: IGV sessions. `documents/`: slides and reports (not in git).

Files removed from the repo are kept in `../broad-nnfc-hiPSC-to-EC_archive/<date>/`, each with a `MANIFEST.tsv` (path, md5, reason).

## Contributors
HGRM team at the Broad Institute of MIT and Harvard and Stanford University.
