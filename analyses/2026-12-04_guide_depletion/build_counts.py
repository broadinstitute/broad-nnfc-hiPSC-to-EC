"""Cells carrying each element's guides, per replicate and day, from the QC outputs.

Reads ``results/2026-12-04_day_objects_qc/day{0,2,4}_pass_qc.h5mu`` (QC'd cells,
after the shared-guide filter) and writes, to
``results/2026-12-04_guide_depletion/``:

- ``element_counts.tsv``: one row per element (targeting and positive-control
  guides grouped by target coordinates, as the QC notebooks' ``elements``), one
  column per replicate × day: cells with a called guide of the element, each
  cell counted once per element;
- ``safe_targeting_counts.tsv``: the same for random pseudo-elements of
  safe-targeting guides, ``N_PARTITIONS`` partitions, each of
  ``PSEUDO_SIZE``-guide groups: the null for calibration;
- ``samples.tsv``: per sample, its cells and its non-targeting guide calls,
  the library size the test normalises by.

A call is the 20-UMI ``guide_assignment`` layer; each file is checked to hold
exactly ``X >= 20``.

Usage::

    pixi run python build_counts.py
"""

from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata.io import read_elem

REPO = Path(__file__).resolve().parents[2]
QC = REPO / "results" / "2026-12-04_day_objects_qc"
OUT = REPO / "results" / "2026-12-04_guide_depletion"
DAYS = (0, 2, 4)
THRESHOLD = 20
N_PARTITIONS = 20
PSEUDO_SIZE = 15  # the median targeting element's guides
SEED = 0


def elements(var: pd.DataFrame) -> tuple[sp.csr_matrix, pd.DataFrame]:
    """Elements × guides membership, and one annotation row per element."""
    targeted = var["intended_target_chr"].notna().to_numpy()
    g = var.loc[targeted]
    key = (
        g["intended_target_chr"].astype(str)
        + ":" + g["intended_target_start"].astype("int64").astype(str)
        + "-" + g["intended_target_end"].astype("int64").astype(str)
    )
    codes, ids = pd.factorize(key)
    member = sp.csr_matrix(
        (np.ones(len(codes), dtype=np.int32), (codes, np.flatnonzero(targeted))),
        shape=(len(ids), len(var)),
    )
    annotation = (
        g.assign(element=key)
        .groupby("element", sort=False, observed=True)
        .agg(
            type=("type", "first"),
            intended_target_name=("intended_target_name", "first"),
            genomic_element=("genomic_element", "first"),
            putative_target_genes=("putative_target_genes", "first"),
            guides=("type", "size"),
        )
        .reindex(ids)
        .rename_axis("element")
    )
    return member, annotation


def pseudo_elements(var: pd.DataFrame) -> tuple[sp.csr_matrix, pd.DataFrame]:
    """Random groups of safe-targeting guides, ``N_PARTITIONS`` partitions of them."""
    safe = np.flatnonzero((var["type"].astype(str) == "safe-targeting").to_numpy())
    rng = np.random.default_rng(SEED)
    rows, cols, names = [], [], []
    for p in range(N_PARTITIONS):
        order = rng.permutation(safe)
        for i in range(len(order) // PSEUDO_SIZE):
            rows.extend([len(names)] * PSEUDO_SIZE)
            cols.extend(order[i * PSEUDO_SIZE : (i + 1) * PSEUDO_SIZE])
            names.append(f"safe_p{p:02d}_{i:03d}")
    member = sp.csr_matrix(
        (np.ones(len(rows), dtype=np.int32), (rows, cols)), shape=(len(names), len(var))
    )
    annotation = pd.DataFrame(
        {"partition": [int(n[6:8]) for n in names], "guides": PSEUDO_SIZE}, index=pd.Index(names, name="element")
    )
    return member, annotation


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    counts, safe_counts, samples = [], [], []
    var0 = None
    for day in DAYS:
        with h5py.File(QC / f"day{day}_pass_qc.h5mu", "r") as f:
            calls = read_elem(f["mod/guide/layers/guide_assignment"]).tocsr()  # cells × guides
            umis = read_elem(f["mod/guide/X"]).tocsr()
            var = read_elem(f["mod/guide/var"])
            obs = read_elem(f["obs"])
            guide_cells = read_elem(f["mod/guide/obs"]).index
        expected = (umis >= THRESHOLD).astype(np.uint8)
        if (expected != (calls > 0)).nnz:
            raise SystemExit(f"day {day}: guide_assignment is not X >= {THRESHOLD}")
        if var0 is None:
            var0 = var
            member, annotation = elements(var)
            safe_member, safe_annotation = pseudo_elements(var)
            nt = (var["type"].astype(str) == "non-targeting").to_numpy()
        elif not var.index.equals(var0.index):
            raise SystemExit(f"day {day}: guides differ from day {DAYS[0]}")

        replicate = obs.loc[guide_cells, "replicate"].astype(str).to_numpy()
        reps, codes = np.unique(replicate, return_inverse=True)
        by_sample = sp.csr_matrix(
            (np.ones(len(codes)), (np.arange(len(codes)), codes)), shape=(len(codes), len(reps))
        )
        names = [f"r{r}_d{day}" for r in reps]
        calls_t = (calls > 0).T.tocsr().astype(np.int32)  # guides × cells
        for m, sink in ((member, counts), (safe_member, safe_counts)):
            carried = m @ calls_t  # elements × cells: guides of the element the cell carries
            carried.data[:] = 1  # each cell once per element
            sink.append(pd.DataFrame((carried @ by_sample).toarray().astype(int), columns=names))
        samples.append(
            pd.DataFrame(
                {
                    "sample": names,
                    "replicate": reps,
                    "day": day,
                    "cells": np.bincount(codes),
                    "nt_calls": np.asarray(calls_t[nt].sum(axis=0)).ravel() @ by_sample.toarray(),
                }
            )
        )
        print(f"day {day}: {calls.shape[0]:,} cells, {len(reps)} replicates", flush=True)

    element_counts = pd.concat([annotation.reset_index(), pd.concat(counts, axis=1)], axis=1)
    safe = pd.concat([safe_annotation.reset_index(), pd.concat(safe_counts, axis=1)], axis=1)
    samples = pd.concat(samples, ignore_index=True)
    samples["nt_calls"] = samples["nt_calls"].astype(int)
    element_counts.to_csv(OUT / "element_counts.tsv", sep="\t", index=False)
    safe.to_csv(OUT / "safe_targeting_counts.tsv", sep="\t", index=False)
    samples.to_csv(OUT / "samples.tsv", sep="\t", index=False)
    print(samples.to_string(index=False))
    print(f"{len(element_counts):,} elements, {len(safe):,} safe-targeting pseudo-elements -> {OUT}")


if __name__ == "__main__":
    main()
