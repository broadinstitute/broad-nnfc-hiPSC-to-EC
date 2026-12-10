import marimo

__generated_with = "0.26.1"
app = marimo.App(width="medium")


@app.cell
def imports():
    import marimo as mo
    from pathlib import Path

    import h5py
    import numpy as np
    import pandas as pd
    from anndata.io import read_elem

    return Path, h5py, mo, np, pd, read_elem


@app.cell(hide_code=True)
def title_md(mo):
    mo.md(r"""
    # ATAC signal of the CRISPRi elements, per day

    The chromatin counterpart of the multiome gene pseudobulks (`broad-nnfc-cmo-multiome`,
    `gene_trajectories.py`): for each of the 3,202 elements of the guide design (`metadata/guides/elements.tsv`),
    the ATAC fragments per day and biological replicate of the 10x multiome time course, days 0 to 4.

    The pseudobulks are the gene notebook's: strict-QC cells whose CMO tag belongs to the day of the file, five
    bioreps per day, both sequencing channels summed. A fragment counts for an element when the two overlap by at
    least one base. CPM divides by the pseudobulk's nuclear fragments (chr1-22, X, Y; chrM left out), so it is per
    million of all the accessible chromatin its cells captured, not of the elements. CPM is not per length: elements
    run from about 300 bp to about 3 kb, and the `length` column is there for comparing elements with each other.

        The tables have one row per target, indexed by `grna_target` (chrom:start-end, 0-based start), the key the
        pysceptre results use, so a target's ATAC is read like a gene's expression. Two targets hold two element ids,
        the TSS of a gene and of its read-through transcript (CKLF and CKLF-CMTM1, PPAN and PPAN-P2RY11).
    """)


@app.cell
def paths(Path, mo):
    REPO_DIR = mo.notebook_dir().parents[1]
    MULTIOME_DIR = Path("/Users/emattei/GitHub/broad-nnfc-cmo-multiome")
    MERGED_DIR = MULTIOME_DIR / "results" / "10X_multiome_5_timepoints" / "merged"
    DESIGN = MULTIOME_DIR / "metadata" / "10X_multi_5_timepoints_CMO_design.tsv"
    # the gene pseudobulks, whose columns these must match
    GENE_PSEUDOBULK = MULTIOME_DIR / "results" / "10X_multiome_5_timepoints" / "gene_trajectories" / "pseudobulk_counts.tsv.gz"
    ELEMENTS = REPO_DIR / "metadata" / "guides" / "elements.tsv"
    OUT_DIR = REPO_DIR / "results" / "2026-12-09_element_accessibility"
    OUT_DIR.mkdir(exist_ok=True)
    TIMEPOINTS = ["d0", "d1", "d2", "d3", "d4"]
    NUCLEAR = [f"chr{_c}" for _c in [*range(1, 23), "X", "Y"]]
    return (
        DESIGN,
        ELEMENTS,
        GENE_PSEUDOBULK,
        MERGED_DIR,
        NUCLEAR,
        OUT_DIR,
        TIMEPOINTS,
    )


@app.cell
def elements(ELEMENTS, NUCLEAR, pd):
    element_table = pd.read_csv(ELEMENTS, sep="\t", usecols=["element_id", "chrom", "start", "end", "design_role"])
    # pysceptre names an element chrom:start-end with the 0-based start, as in this table
    element_table.insert(
        1,
        "grna_target",
        element_table["chrom"] + ":" + element_table["start"].astype(str) + "-" + element_table["end"].astype(str),
    )
    element_table["length"] = element_table["end"] - element_table["start"]
    # element_id is the key; grna_target repeats where two elements share coordinates (the TSS of a gene and of
    # its read-through transcript, CKLF and CKLF-CMTM1, PPAN and PPAN-P2RY11), and both get the same counts
    assert element_table["element_id"].is_unique
    assert element_table["chrom"].isin(NUCLEAR).all(), "an element off the nuclear chromosomes"
    return (element_table,)


@app.cell
def cells(
    DESIGN,
    GENE_PSEUDOBULK,
    MERGED_DIR,
    TIMEPOINTS,
    h5py,
    pd,
    read_elem,
):
    # the cell selection of gene_trajectories.py, verbatim: strict QC and the CMO tag's day is the file's day
    _design = pd.read_csv(DESIGN, sep="\t").drop_duplicates("CMO")
    _design.index = "CMO" + _design["CMO"].str[3:].astype(int).astype(str)  # the design writes CMO01, the cells CMO1

    pseudobulk_of, day_barcodes, _log, PSEUDOBULKS = {}, {}, [], []
    for _tp in TIMEPOINTS:
        with h5py.File(MERGED_DIR / "rna" / f"rna_{_tp}.h5ad", "r") as _f:
            _obs = read_elem(_f["obs"])
        _strict = _obs["pass_strict_qc"].to_numpy(dtype=bool)
        _tag = _obs["cmo_tag_scanpy"].astype(str)
        _tag_day = _tag.map(_design["timepoint"]).to_numpy()
        _rep = _tag.map(_design["biorep"]).to_numpy()
        _keep = _strict & (_tag_day == _tp)
        pseudobulk_of[_tp] = pd.Series([f"{_tp}_{_r}" for _r in _rep[_keep]], index=_obs.index[_keep])
        day_barcodes[_tp] = set(_obs.index)
        PSEUDOBULKS += [f"{_tp}_{_r}" for _r in sorted(set(_rep[_keep]))]
        _log.append({"day": _tp, "strict_qc": int(_strict.sum()), "kept": int(_keep.sum())})
    cell_log = pd.DataFrame(_log).set_index("day")

    _gene_columns = pd.read_csv(GENE_PSEUDOBULK, sep="\t", nrows=0).columns[1:].tolist()
    assert PSEUDOBULKS == _gene_columns, "the pseudobulks must be the gene notebook's, in its order"
    return PSEUDOBULKS, cell_log, day_barcodes, pseudobulk_of


@app.cell
def count_fragments(
    MERGED_DIR,
    NUCLEAR,
    PSEUDOBULKS,
    TIMEPOINTS,
    day_barcodes,
    element_table,
    mo,
    np,
    pd,
    pseudobulk_of,
):
    FRAGMENT_CHUNK = 5_000_000  # fragment rows read at once

    _column = {_p: _i for _i, _p in enumerate(PSEUDOBULKS)}
    _rows_of = {_c: np.flatnonzero(element_table["chrom"].to_numpy() == _c) for _c in element_table["chrom"].unique()}
    _el_start, _el_end = element_table["start"].to_numpy(), element_table["end"].to_numpy()
    _counts = np.zeros((len(element_table), len(PSEUDOBULKS)), dtype=np.int64)
    _nuclear = np.zeros(len(PSEUDOBULKS), dtype=np.int64)
    _mito = np.zeros(len(PSEUDOBULKS), dtype=np.int64)
    _dropped = {}

    for _tp in mo.status.progress_bar(TIMEPOINTS, title="Fragments, one day at a time"):
        _seen, _dropped[_tp] = set(), 0
        _reader = pd.read_csv(
            MERGED_DIR / "atac_fragments" / f"{_tp}.fragments.tsv.gz",
            sep="\t",
            comment="#",
            header=None,
            usecols=[0, 1, 2, 3],
            names=["chrom", "start", "end", "barcode"],
            dtype={"chrom": str, "start": np.int64, "end": np.int64, "barcode": str},
            chunksize=FRAGMENT_CHUNK,
        )
        for _chunk in _reader:
            _seen.update(_chunk["barcode"].unique())
            _col = _chunk["barcode"].map(pseudobulk_of[_tp]).map(_column)
            _dropped[_tp] += int(_col.isna().sum())  # cells outside the day's pseudobulks
            _chunk = _chunk.assign(col=_col).dropna(subset=["col"])
            assert _chunk["chrom"].isin([*NUCLEAR, "chrM"]).all(), "a fragment off chr1-22, X, Y and chrM"
            for (_c, _chrom), _g in _chunk.groupby(["col", "chrom"], sort=False):
                _c = int(_c)
                if _chrom == "chrM":
                    _mito[_c] += len(_g)
                    continue
                _nuclear[_c] += len(_g)
                if _chrom not in _rows_of:
                    continue
                # overlap: fragment start < element end and fragment end > element start; sorted starts and ends give
                # it for every element at once, as counts with start < end minus those already ended by its start
                _rows = _rows_of[_chrom]
                _starts, _ends = np.sort(_g["start"].to_numpy()), np.sort(_g["end"].to_numpy())
                _counts[_rows, _c] += np.searchsorted(_starts, _el_end[_rows], side="left") - np.searchsorted(
                    _ends, _el_start[_rows], side="right"
                )
        assert _seen <= day_barcodes[_tp], f"{_tp}: a fragment barcode outside the day's cells"
        assert set(pseudobulk_of[_tp].index) <= _seen, f"{_tp}: a kept cell has no fragment"

    element_counts = pd.DataFrame(_counts, index=element_table["element_id"], columns=PSEUDOBULKS)
    pseudobulk_info = pd.DataFrame(
        {
            "day": [_p.split("_")[0] for _p in PSEUDOBULKS],
            "biorep": [_p.split("_")[1] for _p in PSEUDOBULKS],
            "cells": [int((pseudobulk_of[_p.split("_")[0]] == _p).sum()) for _p in PSEUDOBULKS],
            "fragments": _nuclear,
            "fragments_chrM": _mito,
        },
        index=pd.Index(PSEUDOBULKS, name="pseudobulk"),
    )
    element_cpm = element_counts / pseudobulk_info["fragments"].to_numpy() * 1e6
    dropped_fragments = pd.Series(_dropped, name="fragments outside the pseudobulks")
    return dropped_fragments, element_counts, element_cpm, pseudobulk_info


@app.cell
def write(
    OUT_DIR,
    element_counts,
    element_cpm,
    element_table,
    pseudobulk_info,
):
    # one row per target, keyed as pysceptre keys an element (grna_target: chrom:start-end, 0-based start), so a result
    # is looked up per target as genes are per gene; two targets carry two element ids (a TSS and its read-through)
    _ids = element_table.groupby("grna_target", sort=False).agg(
        element_id=("element_id", ",".join),
        chrom=("chrom", "first"),
        start=("start", "first"),
        end=("end", "first"),
        length=("length", "first"),
        design_role=("design_role", lambda _s: ",".join(dict.fromkeys(_s))),
    )
    _first = element_table.drop_duplicates("grna_target").set_index("grna_target")["element_id"]
    _dup = element_table.loc[element_table["grna_target"].duplicated(keep=False)]
    for _t, _g in _dup.groupby("grna_target"):
        assert (element_counts.loc[_g["element_id"]].nunique() == 1).all(), f"{_t}: same coordinates, different counts"


    def _by_target(table):
        return table.loc[_first.to_numpy()].set_axis(_first.index)


    _ids.join(_by_target(element_counts)).to_csv(OUT_DIR / "element_atac_counts.tsv.gz", sep="\t")
    _ids.join(_by_target(element_cpm).round(4)).to_csv(OUT_DIR / "element_atac_cpm.tsv.gz", sep="\t")
    pseudobulk_info.to_csv(OUT_DIR / "pseudobulks.tsv", sep="\t")
    written = [OUT_DIR / _n for _n in ("element_atac_counts.tsv.gz", "element_atac_cpm.tsv.gz", "pseudobulks.tsv")]
    return (written,)


@app.cell
def report(
    cell_log,
    dropped_fragments,
    element_counts,
    element_table,
    mo,
    pseudobulk_info,
    written,
):
    _f = pseudobulk_info["fragments"]
    # the targets with no fragment at all, with their element ids and design role
    _empty = (element_counts.sum(axis=1) == 0).to_numpy()
    _zero = element_table.loc[_empty].groupby("grna_target", sort=False).agg(
        element_id=("element_id", ",".join), design_role=("design_role", "first")
    )
    _targets = element_table["grna_target"].nunique()
    mo.md(
        f"**{_targets:,} targets** ({len(element_counts):,} elements) by **{element_counts.shape[1]} pseudobulks** of "
        f"{pseudobulk_info['cells'].min():,} to {pseudobulk_info['cells'].max():,} cells "
        f"({cell_log['kept'].sum():,} of {cell_log['strict_qc'].sum():,} strict-QC cells), "
        f"{_f.min():,} to {_f.max():,} nuclear fragments each; "
        f"{len(_zero)} targets have no fragment in any pseudobulk"
        + (": " + ", ".join(f"`{_t}` ({_r.element_id}, {_r.design_role})" for _t, _r in _zero.iterrows()) if len(_zero) else "")
        + ". "
        f"Left out: {int(dropped_fragments.sum()):,} fragments of the "
        f"{cell_log['strict_qc'].sum() - cell_log['kept'].sum():,} strict-QC cells with no CMO tag or another day's tag, "
        "as in the gene pseudobulks.\n\n**Files written:** "
        + ", ".join(f"`{_p.name}`" for _p in written)
        + "."
    )


if __name__ == "__main__":
    app.run()
