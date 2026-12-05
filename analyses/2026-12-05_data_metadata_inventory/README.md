# Inventory of data/ and metadata/

A read-only list of every file and symlink in `data/` and `metadata/`, used to
decide which copy of each file to keep before the cleanup. The script changes nothing.

## Run

```sh
python3 analyses/2026-12-05_data_metadata_inventory/inventory.py   # ~20 s, standard library only
```

Writes `results/2026-12-05_data_metadata_inventory/inventory.tsv`, one row per entry:

| column | meaning |
|---|---|
| `md5`, `n_identical`, `identical_to` | content hash; computed only for files whose size matches another file's (a file with a unique size cannot be a duplicate) |
| `link_target`, `link_absolute`, `link_broken` | for symlinks |
| `refs_by_path` | code in `analyses/` or `scripts/` that mentions the path below `data/` or `metadata/` (precise) |
| `refs_by_name` | code that mentions the bare file name (catches paths built in code, but over-matches generic names like `features.tsv.gz`) |

`.DS_Store` files are skipped. Hidden folders such as `.pixi` aren't searched for references.

## Cleanup

`cleanup.py` (run once on 2026-12-05, after `2026-12-05_design_metadata` passed its checks)
moved 92 files to `~/GitHub/broad-nnfc-hiPSC-to-EC_archive/2026-12-05/`, keeping their paths and
listing each with its md5 and reason in `MANIFEST.tsv`: the hand-made legacy files, duplicates,
superseded outputs, `.bak` copies and the sample-sheet variants. It wrote `metadata/sample_sheet.tsv`,
made the links in `metadata/` relative, and deleted only `.DS_Store` files and one broken link.
Delete the archive once you no longer need it.
