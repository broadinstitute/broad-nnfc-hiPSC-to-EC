"""One-off cleanup of data/ and metadata/, agreed on 2026-12-05 after 2026-12-05_design_metadata passed its checks.

Nothing is deleted except .DS_Store files and one broken link: every other file moves to an archive
outside the repo, keeping its path, and is listed in the archive's MANIFEST.tsv with its md5 and
the reason. Dry run by default; --apply moves.
  python3 analyses/2026-12-05_data_metadata_inventory/cleanup.py [--apply]
"""

import csv
import hashlib
import os
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ARCHIVE = Path.home() / "GitHub/broad-nnfc-hiPSC-to-EC_archive/2026-12-05"
LEGACY = REPO / "metadata/legacy"
DESIGN = REPO / "analyses/2026-12-05_design_metadata"
RESULTS = "../results/2026-12-05_design_metadata"


def md5(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def files_under(rel: str):
    p = REPO / rel
    return sorted(str(f.relative_to(REPO)) for f in p.rglob("*") if f.is_file() and f.name != ".DS_Store") if p.is_dir() else [rel]


def plan():
    """(repo-relative path, reason) for every file to archive."""
    originals = {line.split("  ", 1)[1] for line in (DESIGN / "legacy.md5").read_text().splitlines()}
    moves = [(str(f.relative_to(REPO)), "hand-made from an original; rebuilt by 2026-12-05_design_metadata")
             for f in sorted(LEGACY.rglob("*")) if f.is_file() and f.name != ".DS_Store"
             and str(f.relative_to(LEGACY)) not in originals]
    copied = {  # copied into metadata/legacy as originals; the copy is checked against legacy.md5 before the source goes
        "data/design_peaks/d0_ipsc.300bp.regions.hg38.bed": "d0_ipsc.300bp.regions.hg38.bed",
        "data/design_peaks/d2_meso.300bp.regions.hg38.bed": "d2_meso.300bp.regions.hg38.bed",
        "data/design_peaks/d4_ec.300bp.regions.hg38.bed": "d4_ec.300bp.regions.hg38.bed",
        "data/loci/ec_screen_16_loci_all_peaks_all_clusters_for_guide_design.bed": "ec_screen_16_loci_all_peaks_all_clusters_for_guide_design.bed",
        "metadata/metadata_genes_raw.csv": "metadata_genes_raw.csv",
    }
    for src, dst in copied.items():
        if md5(REPO / src) != md5(LEGACY / dst):
            raise SystemExit(f"{src} differs from its copy in metadata/legacy")
        moves.append((src, "moved to metadata/legacy as an original"))
    for f in files_under("metadata/TAP-design"):
        if md5(REPO / f) != md5(LEGACY / f.removeprefix("metadata/")):
            raise SystemExit(f"{f} differs from its copy in metadata/legacy")
        moves.append((f, "moved to metadata/legacy as an original"))

    groups = {
        "exact duplicate of metadata/legacy/ec_screen_16_loci_2mb_locus_raw.bed": ["data/ec_screen_16_loci_2mb_locus_raw.bed"],
        "the 16 loci again, with an id column": ["data/ec_screen_16_loci_2mb_locus_design.bed"],
        "exact duplicate of data/scE2G/2025-03-24_Maya/": [
            f"data/external/10x_multiome_5_timepoints/scE2G/{d}-encode_e2g_predictions_threshold0.177.tsv.gz"
            for d in ["d0_ipsc", "d1_ps", "d2_meso", "d3_ec", "d4_ec"]],
        "exact duplicate of data/external/fine_mapped_QTL/": ["data/external/WTC11_10x_3prime/ips_D0.SuSiE_summary_with_cis_nom.parquet"],
        "superseded by copy_batch4_command_updated.sh": ["data/h5/download_batch4_command.sh", "data/h5/copy_batch4_command.sh"],
        "regenerated, identical, by 2026-12-05_design_metadata/build_genes.py": [
            "data/loci/ec_screen_16_loci_2mb_info_final.tsv", "data/loci/ec_screen_16_loci_2mb_locus_final.bed"],
        "superseded by results/2026-12-04_guide_design_v3": [
            f for rel in ["data/design_peaks/elements_combined.bed", "data/design_peaks/README.md", "data/design_peaks/alignments",
                          "data/design_peaks/annotations", "data/design_peaks/elements", "data/design_peaks/igvf"] for f in files_under(rel)],
        "stale: older lifts, KDR lifted twice": ["metadata/element_coordinates_from_lifovers.bed"],
        "output of 2026-04-14_refine_element_boundaries, superseded": ["metadata/missing_elements.bed"],
        "older guide and gene derivations": [f for f in files_under("metadata/hiPSC-EC") if not f.endswith("channel_info.csv")],
        ".bak copy": [str(f.relative_to(REPO)) for root in ("data", "metadata") for f in sorted((REPO / root).rglob("*.bak"))],
        "sample sheet variant; metadata/sample_sheet.tsv replaces them": [
            "metadata/metadata_sample_full.tsv", "metadata/metadata_sample_full.fixed.tsv", "metadata/metadata_sample_endothelial.tsv",
            "metadata/metadata_sample_endothelial_terra.tsv", "metadata/metadata_sample_endothelial_december.tsv",
            "metadata/metadata_sample_endothelial_december_terra.tsv", "metadata/fix_metadata.py"],
    }
    moves += [(f, reason) for reason, fs in groups.items() for f in fs]
    if len({m[0] for m in moves}) != len(moves):
        raise SystemExit("a file is listed twice")
    missing = [m[0] for m in moves if not (REPO / m[0]).is_file()]
    if missing:
        raise SystemExit(f"missing: {missing}")
    return moves


def links():
    """metadata/ name -> relative target."""
    return {
        "metadata/metadata_genes_final.csv": f"{RESULTS}/metadata_genes_final.csv",
        "metadata/design_elements.tsv": f"{RESULTS}/design_elements.tsv",
        "metadata/positive_control_pairs.tsv": f"{RESULTS}/positive_control_pairs.tsv",
        "metadata/gene_tss.tsv": f"{RESULTS}/gene_tss.tsv",
        "metadata/ec_screen_16_loci_2mb_locus.bed": f"{RESULTS}/ec_screen_16_loci_2mb_locus.bed",
        "metadata/ec_screen_16_loci_2mb_info.tsv": f"{RESULTS}/ec_screen_16_loci_2mb_info.tsv",
        "metadata/non_targeting_guides_final.tsv": "../results/02-2025-10-21_align_guides/non_targeting_guides_final.tsv",
        "metadata/uniquely_mapped_guides_final.bed": "../results/02-2025-10-21_align_guides/uniquely_mapped_guides_final.bed",
    }


def main(apply: bool) -> int:
    moves = plan()
    ds_store = sorted(str(f.relative_to(REPO)) for root in ("data", "metadata") for f in (REPO / root).rglob(".DS_Store"))
    broken = "metadata/metadata_genes_with_ids_wtc11.csv"
    pptx = ("data/CC4D analysis update mar 26 v2.pptx", "documents/CC4D analysis update mar 26 v2.pptx")
    print(f"archive {len(moves)} files to {ARCHIVE}; delete {len(ds_store)} .DS_Store and the broken link {broken}; "
          f"move the pptx to documents/; write metadata/sample_sheet.tsv; set {len(links())} relative links in metadata/")
    if not apply:
        for f, reason in moves:
            print(f"  {reason:70.70s}  {f}")
        return 0

    ARCHIVE.mkdir(parents=True, exist_ok=False)  # never merge into an earlier run
    with open(ARCHIVE / "MANIFEST.tsv", "w", newline="") as out:  # written before anything moves
        w = csv.writer(out, delimiter="\t")
        w.writerow(["path", "md5", "reason"])
        for f, reason in moves:
            w.writerow([f, md5(REPO / f), reason])

    # sample sheet: full.fixed renamed, its Terra-format first column renamed sample_id; content otherwise unchanged
    fixed = (REPO / "metadata/metadata_sample_full.fixed.tsv").read_text()
    header, rest = fixed.split("\n", 1)
    if not header.startswith("entity:endothelial_id\t"):
        raise SystemExit("unexpected first column in metadata_sample_full.fixed.tsv")
    (REPO / "metadata/sample_sheet.tsv").write_text("sample_id" + header[len("entity:endothelial_id"):] + "\n" + rest)

    for f, _ in moves:
        dst = ARCHIVE / f
        dst.parent.mkdir(parents=True, exist_ok=True)
        expected = md5(REPO / f)
        shutil.move(REPO / f, dst)
        if md5(dst) != expected:
            raise SystemExit(f"md5 changed while moving {f}")
    for f in ds_store:
        (REPO / f).unlink()
    (REPO / broken).unlink()
    (REPO / "documents").mkdir(exist_ok=True)
    shutil.move(REPO / pptx[0], REPO / pptx[1])
    for name, target in links().items():
        p = REPO / name
        if p.is_symlink() or p.exists():
            p.unlink()
        os.symlink(target, p)
        if not p.exists():
            raise SystemExit(f"{name} -> {target} is broken")
    # folders the moves emptied
    for root in ("data", "metadata"):
        for d in sorted((REPO / root).rglob("*"), key=lambda x: -len(x.parts)):
            if d.is_dir() and not d.is_symlink() and not any(d.iterdir()):
                d.rmdir()
    print(f"done; manifest: {ARCHIVE / 'MANIFEST.tsv'}")
    return 0


if __name__ == "__main__":
    sys.exit(main("--apply" in sys.argv))
