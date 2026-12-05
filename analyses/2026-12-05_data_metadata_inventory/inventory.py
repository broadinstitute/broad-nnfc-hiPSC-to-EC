"""Read-only inventory of data/ and metadata/: one row per file or symlink.

Run from anywhere: python analyses/2026-12-05_data_metadata_inventory/inventory.py
Writes results/2026-12-05_data_metadata_inventory/inventory.tsv. Changes nothing else.
"""

import csv
import hashlib
import os
import re
from collections import defaultdict
from pathlib import Path

ROOTS = ["data", "metadata"]
CODE_DIRS = ["analyses", "scripts"]
CODE_EXT = {".py", ".R", ".Rmd", ".qmd", ".ipynb", ".sh", ".bash", ".md", ".toml", ".yaml", ".yml", ".wdl"}
OUT = Path("results/2026-12-05_data_metadata_inventory/inventory.tsv")
SKIP_NAMES = {".DS_Store"}


def walk(root):
    for dirpath, dirnames, filenames in os.walk(root):  # does not follow symlinked dirs
        for name in filenames + [d for d in dirnames if os.path.islink(os.path.join(dirpath, d))]:
            yield Path(dirpath, name)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def code_texts():
    texts = {}
    for d in CODE_DIRS:
        for dirpath, dirnames, filenames in os.walk(d):
            dirnames[:] = [x for x in dirnames if not x.startswith(".") and x not in {"renv", "__pycache__", "node_modules"}]
            for name in filenames:
                p = Path(dirpath, name)
                if p.suffix in CODE_EXT:
                    texts[str(p)] = p.read_text(errors="ignore")
    return texts


def main():
    os.chdir(Path(__file__).resolve().parents[2])  # paths below are relative to the repo root
    rows = []
    for root in ROOTS:
        for p in walk(root):
            if p.name in SKIP_NAMES:
                continue
            link = os.readlink(p) if p.is_symlink() else ""
            exists = p.exists()
            rows.append({
                "path": str(p),
                "kind": "symlink" if link else "file",
                "size": p.stat().st_size if exists and p.is_file() else "",
                "link_target": link,
                "link_absolute": "yes" if link.startswith("/") else ("no" if link else ""),
                "link_broken": "yes" if link and not exists else ("no" if link else ""),
            })

    # hash only regular files whose size collides with another one: a unique size cannot be a duplicate
    by_size = defaultdict(list)
    for r in rows:
        if r["kind"] == "file" and r["size"] != "":  # empty files count: they are identical to each other
            by_size[r["size"]].append(r)
    for group in by_size.values():
        for r in group:
            r["md5"] = md5(r["path"]) if len(group) > 1 else ""
    by_md5 = defaultdict(list)
    for r in rows:
        if r.get("md5"):
            by_md5[r["md5"]].append(r["path"])
    for r in rows:
        twins = [p for p in by_md5.get(r.get("md5"), []) if p != r["path"]]
        r["n_identical"] = len(twins)
        r["identical_to"] = ";".join(twins)

    # refs_by_path: code mentions the path below data/ or metadata/ (precise);
    # refs_by_name: code mentions the bare file name (catches built paths, but generic names over-match)
    texts = code_texts()
    for r in rows:
        rel = r["path"].split("/", 1)[1]
        name = Path(r["path"]).name
        pat = re.compile(r"(?<![\w.-])" + re.escape(name) + r"(?![\w.-])")
        r["refs_by_path"] = ";".join(sorted(f for f, t in texts.items() if rel in t))
        r["refs_by_name"] = ";".join(sorted(f for f, t in texts.items() if pat.search(t)))

    OUT.parent.mkdir(parents=True, exist_ok=True)
    cols = ["path", "kind", "size", "md5", "n_identical", "identical_to", "link_target",
            "link_absolute", "link_broken", "refs_by_path", "refs_by_name"]
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: r["path"]))

    dup_groups = [g for g in by_md5.values() if len(g) > 1]
    print(f"{len(rows)} entries -> {OUT}")
    print(f"identical groups: {len(dup_groups)}, redundant copies: {sum(len(g) - 1 for g in dup_groups)}")
    print(f"broken symlinks: {sum(r['link_broken'] == 'yes' for r in rows)}, absolute: {sum(r['link_absolute'] == 'yes' for r in rows)}")
    print(f"never mentioned in code: {sum(not r['refs_by_name'] for r in rows)}")


if __name__ == "__main__":
    main()
