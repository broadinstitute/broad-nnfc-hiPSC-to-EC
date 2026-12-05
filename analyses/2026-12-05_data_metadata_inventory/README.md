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
