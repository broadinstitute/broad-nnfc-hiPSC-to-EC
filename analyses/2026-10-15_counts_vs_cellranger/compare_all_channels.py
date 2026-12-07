"""Pipeline (kb) counts against Cell Ranger, every channel.

For each channel, read the kb RNA and guide matrices staged from the IGVF
CRISPR pipeline run and the lab's Cell Ranger filtered matrix, keep the Cell
Ranger cells, and write one row of agreement statistics. Channels are
fetched one at a time and deleted after use, so the run needs ~0.5 GB of disk
rather than the 25 GB the whole set takes.

Joins: cells on barcode (Cell Ranger's ``-1`` dropped), genes on the
unversioned ENSEMBL id, guides on ``guide_id``. Cell Ranger's feature
reference keeps a guide's added 5' G, so sequences would not join.

Usage::

    pixi run --manifest-path ~/GitHub/crispr-analysis-utils/pyproject.toml -e dev \
        python compare_all_channels.py [--channels IGVFDS8842PXCC ...] [--workdir DIR]
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[2]
CELLRANGER = REPO / "data" / "h5"
SAMPLESHEET = REPO / "data" / "design_peaks" / "samplesheet.csv"
SAMPLES = REPO / "metadata" / "igvf-submission" / "metadata_sample_full_with_igvf.tsv"
STAGED = "gs://hgrm-seqera/igvf-crispr-all/per-channel"
OUT = REPO / "results" / "2026-11-12_counts_vs_cellranger"
QUANTILES = (0.05, 0.10, 0.25, 0.75, 0.90, 0.95, 0.99)


def channels() -> pd.DataFrame:
    """One row per channel: measurement set, sample, day and Cell Ranger file.

    A channel is matched to its Cell Ranger run through the RNA FASTQs both
    were made from, since the FASTQ names follow two schemes.
    """
    sheet = pd.read_csv(SAMPLESHEET)
    sheet = sheet[sheet.file_modality == "scRNA"]
    samples = pd.read_csv(SAMPLES, sep="\t").dropna(subset=["cdna_read1_files"])
    samples["R1_path"] = samples.cdna_read1_files.map(json.loads)
    samples = samples.explode("R1_path")[["entity:endothelial_id", "sample", "day", "R1_path"]].drop_duplicates()
    joined = sheet.merge(samples, on="R1_path", how="left")
    if joined["entity:endothelial_id"].isna().any():
        raise SystemExit("samplesheet: a FASTQ no sample lists")
    table = joined[["measurement_sets", "entity:endothelial_id", "sample", "day"]].drop_duplicates()
    if table.measurement_sets.duplicated().any() or table["entity:endothelial_id"].duplicated().any():
        raise SystemExit("samplesheet: channels and Cell Ranger runs are not one to one")
    table["cellranger"] = table["entity:endothelial_id"].map(
        lambda e: CELLRANGER / f"{e}_sample_filtered_feature_bc_matrix.h5"
    )
    return table.sort_values("sample").reset_index(drop=True)


def read_cellranger(path: Path) -> dict[str, pd.DataFrame | sp.csr_matrix]:
    """Cell Ranger's filtered matrix, split by feature type, cells as rows."""
    with h5py.File(path, "r") as h5:
        m = h5["matrix"]
        shape = tuple(m["shape"][:])
        x = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=shape).T.tocsr()
        barcodes = pd.Index([b.decode().removesuffix("-1") for b in m["barcodes"][:]])
        f = m["features"]
        ids = np.array([v.decode() for v in f["id"][:]])
        kinds = np.array([v.decode() for v in f["feature_type"][:]])
    out = {"barcodes": barcodes}
    for kind, key in (("Gene Expression", "gene"), ("CRISPR Guide Capture", "guide")):
        keep = kinds == kind
        out[key] = x[:, keep]
        out[f"{key}_ids"] = pd.Index(ids[keep])
    return out


def unversioned(ids) -> pd.Index:
    """GENCODE's own rule: drop a trailing ``.N``, never a ``_PAR_Y`` suffix."""
    return pd.Index(pd.Series(ids, dtype="string").str.replace(r"\.\d+$", "", regex=True))


def pearson_log(a: np.ndarray, b: np.ndarray) -> float:
    """Pearson r on log10(1 + x)."""
    return float(np.corrcoef(np.log10(1 + a), np.log10(1 + b))[0, 1])


def compare(kb_rna, kb_guide, cr) -> dict:
    """Agreement statistics over the Cell Ranger cells."""
    row: dict[str, float | int] = {"cr_cells": len(cr["barcodes"])}
    in_kb = cr["barcodes"].isin(kb_rna.obs_names)
    row["cr_cells_in_kb_rna"] = int(in_kb.sum())
    cells = cr["barcodes"]

    for key, kb, ids in (
        ("rna", kb_rna, unversioned(kb_rna.var_names)),
        ("guide", kb_guide, pd.Index(kb_guide.var_names)),
    ):
        cr_x = cr["gene" if key == "rna" else "guide"]
        cr_ids = unversioned(cr["gene_ids"]) if key == "rna" else cr["guide_ids"]
        rows = kb.obs_names.get_indexer(cells)
        held = rows >= 0
        # A Cell Ranger cell kb never saw keeps an all-zero row.
        kb_x = sp.diags(held.astype(np.float64)) @ sp.csr_matrix(kb.X)[np.where(held, rows, 0)]
        shared = ids.intersection(cr_ids)
        kb_cols = ids.get_indexer(shared)
        cr_cols = cr_ids.get_indexer(shared)
        if (kb_cols < 0).any() or (cr_cols < 0).any() or ids.has_duplicates or cr_ids.has_duplicates:
            # Duplicated ids (PAR genes) would make get_indexer ambiguous; sum them away.
            kb_x, ids_u = _collapse(kb_x, ids)
            cr_x, cr_u = _collapse(cr_x, cr_ids)
            shared = ids_u.intersection(cr_u)
            kb_cols, cr_cols = ids_u.get_indexer(shared), cr_u.get_indexer(shared)
        kb_cell = np.asarray(kb_x.sum(axis=1)).ravel()
        cr_cell = np.asarray(cr_x.sum(axis=1)).ravel()
        kb_shared = kb_x[:, kb_cols]
        cr_shared = cr_x[:, cr_cols]
        row[f"{key}_features_kb"] = len(ids)
        row[f"{key}_features_cr"] = len(cr_ids)
        row[f"{key}_features_shared"] = len(shared)
        row[f"{key}_total_kb"] = float(kb_cell.sum())
        row[f"{key}_total_cr"] = float(cr_cell.sum())
        row[f"{key}_total_ratio"] = row[f"{key}_total_kb"] / max(row[f"{key}_total_cr"], 1)
        row[f"{key}_shared_ratio"] = float(kb_shared.sum()) / max(float(cr_shared.sum()), 1)
        for q in QUANTILES:
            row[f"{key}_q{int(q * 100):02d}_ratio"] = float(np.quantile(kb_cell, q) / max(np.quantile(cr_cell, q), 1))
        row[f"{key}_cell_r"] = pearson_log(kb_cell, cr_cell)
        kb_feat = np.asarray(kb_shared.sum(axis=0)).ravel()
        cr_feat = np.asarray(cr_shared.sum(axis=0)).ravel()
        row[f"{key}_feature_r"] = pearson_log(kb_feat, cr_feat)
        row[f"{key}_detected_kb"] = int((kb_feat > 0).sum())
        row[f"{key}_detected_cr"] = int((cr_feat > 0).sum())
        row[f"{key}_detected_both"] = int(((kb_feat > 0) & (cr_feat > 0)).sum())
    return row


def _collapse(x, ids: pd.Index) -> tuple[sp.csr_matrix, pd.Index]:
    """Sum the columns that share an id."""
    codes, uniques = pd.factorize(ids)
    agg = sp.csr_matrix((np.ones(len(codes)), (np.arange(len(codes)), codes)), shape=(len(codes), len(uniques)))
    return (sp.csr_matrix(x) @ agg).tocsr(), pd.Index(uniques)


def fetch(accession: str, workdir: Path) -> tuple[Path, Path]:
    """Copy one channel's kb matrices from the staged run."""
    target = workdir / accession
    (target / "rna").mkdir(parents=True, exist_ok=True)
    (target / "guide").mkdir(parents=True, exist_ok=True)
    rna, guide = target / "rna" / "adata.h5ad", target / "guide" / "adata.h5ad"
    for src, dst in (
        (f"{STAGED}/{accession}/kb_rna/counts_unfiltered/adata.h5ad", rna),
        (f"{STAGED}/{accession}/kb_guide/counts_unfiltered_modified/adata.h5ad", guide),
    ):
        if not dst.exists():
            subprocess.run(["gcloud", "storage", "cp", "-q", src, str(dst)], check=True)
    return rna, guide


def main(argv=None) -> int:
    import anndata as ad

    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--channels", nargs="*", help="Measurement sets to run (default: all).")
    parser.add_argument("--workdir", type=Path, required=True, help="Scratch space for one channel at a time.")
    parser.add_argument("--keep", action="store_true", help="Keep each channel's downloads.")
    args = parser.parse_args(argv)

    table = channels()
    if args.channels:
        table = table[table.measurement_sets.isin(args.channels)]
    OUT.mkdir(parents=True, exist_ok=True)
    out_path = OUT / "per_channel.tsv"
    done = pd.read_csv(out_path, sep="\t") if out_path.exists() else pd.DataFrame()
    finished = set(done.get("measurement_set", []))

    for info in table.itertuples():
        if info.measurement_sets in finished:
            continue
        if not info.cellranger.exists():
            print(f"{info.sample}: no Cell Ranger file {info.cellranger.name}", file=sys.stderr)
            continue
        rna_path, guide_path = fetch(info.measurement_sets, args.workdir)
        row = compare(ad.read_h5ad(rna_path), ad.read_h5ad(guide_path), read_cellranger(info.cellranger))
        row = {"measurement_set": info.measurement_sets, "sample": info.sample, "day": info.day, **row}
        done = pd.concat([done, pd.DataFrame([row])], ignore_index=True)
        done.to_csv(out_path, sep="\t", index=False)
        print(f"{info.sample} {info.measurement_sets}: rna {row['rna_total_ratio']:.2f}x r={row['rna_cell_r']:.3f}, "
              f"guide {row['guide_total_ratio']:.2f}x r={row['guide_feature_r']:.3f}", flush=True)
        if not args.keep:
            shutil.rmtree(args.workdir / info.measurement_sets)
    return 0


if __name__ == "__main__":
    sys.exit(main())
