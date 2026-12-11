import marimo

__generated_with = "0.26.1"
app = marimo.App(width="medium")


@app.cell
def imports():
    import marimo as mo

    import anndata as ad
    import econstyle as es
    import h5py
    import jscatter
    import numpy as np
    import pandas as pd
    import scanpy as sc
    import scipy.sparse as sp
    from anndata.io import read_elem

    es.fonts.ensure(quiet=True)
    return ad, es, h5py, jscatter, mo, np, pd, read_elem, sc, sp


@app.cell(hide_code=True)
def title_md(mo):
    mo.md(r"""
    # Integrative analysis

    All pass-QC cells of days 0, 2 and 4 in one object. The three filtered day objects
    (`results/2026-12-04_day_objects_qc/day*_pass_qc.h5mu`) are merged once: their gene modality, with the day,
    replicate and sample columns of the MuData `obs`, goes to `days_gene.h5ad`, which every later run opens
    backed on disk.
    """)


@app.cell
def paths(mo):
    REPO_DIR = mo.notebook_dir().parents[1]
    DAY_QC_DIR = REPO_DIR / "results" / "2026-12-04_day_objects_qc"
    DEPLETION = REPO_DIR / "results" / "2026-12-04_guide_depletion" / "depletion_day4.tsv"
    GENES = REPO_DIR / "metadata" / "genes" / "metadata_genes_final.tsv"
    RESULTS_DIR = REPO_DIR / "results" / "2026-12-11_integrative_analysis"
    MERGED = RESULTS_DIR / "days_gene.h5ad"
    UMAP = RESULTS_DIR / "umap_readout_genes.parquet"
    SCORES = RESULTS_DIR / "day_scores.parquet"
    GROUPS = RESULTS_DIR / "depletion_groups.parquet"
    LOW_CELLS = RESULTS_DIR / "low_by_element.parquet"
    DAYS = ["0", "2", "4"]
    NEAR = 50_000  # bases: a nearby element lies within this of a depleted one
    LOW = 0.5  # a cell below this on its own day's marker score lags behind
    MIN_CELLS = 100  # cells carrying an element that day, for its share to be shown
    TOP = 30  # elements shown per day
    return (
        DAYS,
        DAY_QC_DIR,
        DEPLETION,
        GENES,
        GROUPS,
        LOW,
        LOW_CELLS,
        MERGED,
        MIN_CELLS,
        NEAR,
        RESULTS_DIR,
        SCORES,
        TOP,
        UMAP,
    )


@app.cell(hide_code=True)
def merge(DAYS, DAY_QC_DIR, MERGED, RESULTS_DIR, ad, h5py, pd, read_elem):
    # built once: the three gene modalities, about 9 GB in memory while they are joined
    if not MERGED.exists():
        _parts = []
        for _day in DAYS:
            with h5py.File(DAY_QC_DIR / f"day{_day}_pass_qc.h5mu") as _f:
                _gene = read_elem(_f["mod/gene"])
                _cells = read_elem(_f["obs"])
            if not _gene.obs_names.equals(_cells.index):
                raise SystemExit(f"day {_day}: gene and MuData cells differ")
            _gene.obs = _gene.obs.join(_cells[["day", "replicate", "chip", "batch", "channel", "sample"]])
            _parts.append(_gene)
        _merged = ad.concat(_parts, merge="same")
        _merged.obs["day"] = pd.Categorical(_merged.obs["day"].astype(str), categories=DAYS)
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        _merged.write_h5ad(MERGED)
        del _parts, _merged

    days = ad.read_h5ad(MERGED, backed="r")
    days
    return (days,)


@app.cell(hide_code=True)
def umap_md(mo):
    mo.md(r"""
    ## UMAP of every cell

    On the 292 readout genes only, the genes TAP-seq amplifies; the rest of the transcriptome is sparse
    off-target reads. Counts per cell normalised to the median, log1p, 30 principal components, 15
    neighbours. Computed once and saved to `umap_readout_genes.parquet`.
    """)


@app.cell(hide_code=True)
def umap_compute(UMAP, days, pd, sc):
    if UMAP.exists():
        umap = pd.read_parquet(UMAP)
    else:
        _rna = days[:, days.var["readout"].to_numpy()].to_memory()
        sc.pp.normalize_total(_rna)
        sc.pp.log1p(_rna)
        sc.pp.pca(_rna, n_comps=30)
        sc.pp.neighbors(_rna, n_neighbors=15)
        sc.tl.umap(_rna)
        umap = pd.DataFrame(_rna.obsm["X_umap"], index=_rna.obs_names, columns=["umap1", "umap2"]).assign(
            day=_rna.obs["day"])
        umap.to_parquet(UMAP)
        del _rna
    umap.groupby("day", observed=True).size().rename("cells")
    return (umap,)


@app.cell(hide_code=True)
def umap_plot(DAYS, es, np, umap):
    _order = np.random.default_rng(0).permutation(len(umap))  # shuffled, so no day is drawn on top of the others
    _points = umap.iloc[_order]
    _colours = dict(zip(DAYS, es.palette(n=3, chart="scatter")))
    with es.style("editorial", medium="notebook", theme="light"):
        umap_fig, _ax = es.figure("2col", plot_height=300)
        _ax.scatter(_points["umap1"], _points["umap2"], c=_points["day"].map(_colours).to_numpy(),
                    s=0.05, linewidths=0, rasterized=True)
        for _day in DAYS:  # legend handles only
            _ax.scatter([], [], color=_colours[_day], s=20, label=f"Day {_day}")
        _ax.set(xticks=[], yticks=[], aspect="equal")
        _ax.grid(False)
        _ax.spines[["top", "right", "left", "bottom"]].set_visible(False)
        es.chrome(umap_fig, "Cells by day",
                  f"UMAP of {len(umap):,} pass-QC cells on the 292 readout genes",
                  source="Source: hiPSC-to-EC TAP-seq, pass-QC day objects", legend=True)
    umap_fig


@app.cell(hide_code=True)
def scores_md(mo):
    mo.md(r"""
    ## Day scores

    Each cell gets a D0, D2 and D4 score from the design's day markers (`gene_label` `d0_marker`, `d2_marker`,
    `d4_marker` in `metadata/genes/metadata_genes_final.tsv`): the mean of log1p(normalised count) over the day's
    markers in the cell, counts scaled to the median total over the readout genes, as for the UMAP.
    Computed once and saved to `day_scores.parquet`. The UMAPs colour each score by its quintiles.
    """)


@app.cell(hide_code=True)
def day_scores_compute(DAYS, GENES, SCORES, days, mo, np, pd, sc):
    _labels = pd.read_csv(GENES, sep="\t", usecols=["intended_target_gene_id", "gene_label"])
    _readout = days.var_names[days.var["readout"].to_numpy()]
    _by_id = pd.Series(_readout, index=_readout.str.replace(r"\.\d+$", "", regex=True))
    markers = {
        _day: sorted(set(_by_id.loc[_labels.loc[_labels["gene_label"] == f"d{_day}_marker", "intended_target_gene_id"]]))
        for _day in DAYS
    }  # a marker that is not a readout gene raises a KeyError here

    if SCORES.exists():
        day_scores = pd.read_parquet(SCORES)
    else:
        _rna = days[:, days.var["readout"].to_numpy()].to_memory()
        sc.pp.normalize_total(_rna)  # as for the UMAP
        sc.pp.log1p(_rna)
        day_scores = pd.DataFrame(
            {f"score_d{_day}": np.asarray(_rna[:, _genes].X.mean(axis=1)).ravel() for _day, _genes in markers.items()},
            index=_rna.obs_names,
        ).assign(day=_rna.obs["day"])
        day_scores.to_parquet(SCORES)
        del _rna

    mo.vstack([
        mo.md(f"Markers per day: {({d: len(g) for d, g in markers.items()})}. Mean score of each day's cells:"),
        day_scores.groupby("day", observed=True).mean().round(3),
    ])
    return (day_scores,)


@app.cell(hide_code=True)
def score_umap_plot(DAYS, day_scores, es, jscatter, mo, pd, umap):
    _cells = umap.join(day_scores.drop(columns="day"), validate="one_to_one")


    def _quantile_scatter(column):
        """The UMAP coloured by the score's quintile; a tie of many cells at one value merges classes."""
        _bins = pd.qcut(_cells[column], 5, duplicates="drop")
        _labels = [f"{_b.left:.2f} to {_b.right:.2f}" for _b in _bins.cat.categories]
        _scatter = jscatter.Scatter(data=_cells.assign(quantile=_bins.cat.rename_categories(_labels)),
                                    x="umap1", y="umap2", height=360)
        _scatter.color(by="quantile", map=dict(zip(_labels, es.sequential("blue", n=len(_labels)))), order=_labels)
        _scatter.size(default=1)
        _scatter.axes(False)
        _scatter.legend(True)
        return _scatter.show()


    mo.hstack(
        [mo.vstack([mo.md(f"**D{_day} markers**"), _quantile_scatter(f"score_d{_day}")]) for _day in DAYS],
        widths="equal",
    )


@app.cell(hide_code=True)
def depletion_md(mo):
    mo.md(r"""
    ## Marker scores of depleting perturbations

    Cells carrying a guide of an element depleted by day 4 (`2026-12-04_guide_depletion`, `depletion_day4.tsv`:
    FDR < 0.05 under TREAT, log FC < 0) against cells carrying a guide of a nearby element that is not
    (FDR ≥ 0.05, within 50 kb of a depleted element). A guide is called at 20 UMIs (the `guide_assignment`
    layer), and an element is its guides' target coordinates, as in the depletion test. Cells carrying both are
    left out. Computed once and saved to `depletion_groups.parquet`.
    """)


@app.cell(hide_code=True)
def depletion_groups(
    DAYS,
    DAY_QC_DIR,
    DEPLETION,
    GROUPS,
    NEAR,
    h5py,
    mo,
    np,
    pd,
    read_elem,
):
    _table = pd.read_csv(DEPLETION, sep="\t")
    _table = _table.join(
        _table["element"].str.extract(r"^(?P<chr>[^:]+):(?P<start>\d+)-(?P<end>\d+)$").astype({"start": "int64", "end": "int64"})
    )
    depleted = _table[(_table["FDR"] < 0.05) & (_table["logFC"] < 0)]
    _flat = _table[_table["FDR"] >= 0.05]
    _pairs = _flat.merge(depleted[["chr", "start", "end"]], on="chr", suffixes=("", "_depleted"))
    nearby = _flat[_flat["element"].isin(_pairs.loc[
        (_pairs["start"] < _pairs["end_depleted"] + NEAR) & (_pairs["end"] > _pairs["start_depleted"] - NEAR), "element"])]

    if GROUPS.exists():
        cell_groups = pd.read_parquet(GROUPS)
    else:
        _parts = []
        for _day in DAYS:
            with h5py.File(DAY_QC_DIR / f"day{_day}_pass_qc.h5mu") as _f:
                _var = read_elem(_f["mod/guide/var"])
                _calls = read_elem(_f["mod/guide/layers/guide_assignment"]).tocsc()
                _cells = read_elem(_f["mod/guide/obs"]).index
            _g = _var[_var["intended_target_chr"].notna()]
            _element = (_g["intended_target_chr"].astype(str) + ":" + _g["intended_target_start"].astype("int64").astype(str)
                        + "-" + _g["intended_target_end"].astype("int64").astype(str)).reindex(_var.index)
            _missing = (set(depleted["element"]) | set(nearby["element"])) - set(_element.dropna())
            if _missing:
                raise SystemExit(f"day {_day}: elements with no guide: {sorted(_missing)[:5]}")
            _dep, _near = (
                np.asarray((_calls[:, _element.isin(_set).to_numpy()] > 0).sum(axis=1)).ravel() > 0
                for _set in (depleted["element"], nearby["element"])
            )
            _parts.append(pd.DataFrame(
                {"group": np.select([_dep & ~_near, _near & ~_dep, _dep & _near], ["depleted", "nearby", "both"], "other"),
                 "day": _day},
                index=_cells,
            ))
        cell_groups = pd.concat(_parts)
        cell_groups.to_parquet(GROUPS)

    mo.vstack([
        mo.md(f"**{len(depleted)} depleted elements**, **{len(nearby)} nearby** ones. Cells per group:"),
        pd.crosstab(cell_groups["day"], cell_groups["group"]),
    ])
    return (cell_groups,)


@app.cell(hide_code=True)
def depletion_plot(DAYS, cell_groups, day_scores, es, np, pd):
    _cells = day_scores.join(cell_groups["group"], validate="one_to_one")
    _cells = _cells[_cells["group"].isin(["depleted", "nearby"])]
    _columns = [f"score_d{_m}" for _m in DAYS]
    _colours = dict(zip(["depleted", "nearby"], es.palette(n=2)))
    _names = {"depleted": "Guides of a depleted element", "nearby": "Guides of a nearby, non-depleted element"}
    _n = pd.crosstab(_cells["day"], _cells["group"])
    with es.style("editorial", medium="notebook", theme="light"):
        depletion_fig, _axes = es.figure("2col", nrows=3, ncols=3, plot_height=70, squeeze=False)
        for _j, _column in enumerate(_columns):
            _bins = np.linspace(*np.nanpercentile(_cells[_column], [0.5, 99.5]), 41)  # one set of bins per marker
            for _i, _day in enumerate(DAYS):
                _ax = _axes[_i, _j]
                for _group in ["nearby", "depleted"]:
                    _values = _cells.loc[(_cells["day"] == _day) & (_cells["group"] == _group), _column]
                    _ax.hist(_values, bins=_bins, density=True, histtype="step", linewidth=1.5,
                             color=_colours[_group], label=_names[_group] if (_i, _j) == (0, 0) else None)
                _ax.set_xlim(_bins[0], _bins[-1])
        es.chrome(depletion_fig, "Day-marker scores, depleting vs nearby perturbations",
                  "Density of cells by mean log1p(normalised count) of each day's markers; rows are days 0, 2 and 4",
                  source="Source: hiPSC-to-EC TAP-seq, pass-QC day objects; guide depletion, day 4 vs day 0",
                  note="Cells, depleted vs nearby: " + "; ".join(f"day {_d} {_n.at[_d, 'depleted']:,} vs {_n.at[_d, 'nearby']:,}" for _d in DAYS),
                  panel_titles=[f"Day {_d}, D{_m} markers" for _d in DAYS for _m in DAYS],
                  legend=True, ylabel="Density")
    depletion_fig


@app.cell(hide_code=True)
def low_md(mo):
    mo.md(r"""
    ## Perturbations that hold cells back

    Cells below `LOW` (0.5) on their own day's score: day-2 cells on the D2 markers, day-4 cells on the D4
    markers. For each element (targeting and positive-control guides pooled by target coordinates), the share of
    the day's cells carrying it that are low, against the share of all that day's cells. Only elements carried by
    at least `MIN_CELLS` cells that day; the `TOP` highest per day are shown. Computed once and saved to
    `low_by_element.parquet`.
    """)


@app.cell(hide_code=True)
def low_by_element_compute(
    DAY_QC_DIR,
    LOW,
    LOW_CELLS,
    day_scores,
    days,
    h5py,
    np,
    pd,
    read_elem,
    sp,
):
    if LOW_CELLS.exists():
        low_by_element = pd.read_parquet(LOW_CELLS)
    else:
        _symbol = days.var["symbol"].astype(str).set_axis(days.var_names.str.replace(r"\.\d+$", "", regex=True))
        _symbol = _symbol[~_symbol.index.duplicated()]

        def _label(element, genomic_element, genes):
            """A gene's element by its gene, any other by its start: 'SMAD1 promoter', 'chr2:201,852,926 intron'."""
            _chr, _span = element.split(":")
            _where = f"{_chr}:{int(_span.split('-')[0]):,}"
            if not isinstance(genes, str) or not genes:
                return f"{_where} {genomic_element}"
            _names = "/".join(_symbol.get(_g.strip(), _g.strip()) for _g in genes.replace(",", ";").split(";"))
            return f"{_names} {genomic_element}" + ("" if genomic_element == "promoter" else f" ({_where})")

        _parts = []
        for _day in ["2", "4"]:
            with h5py.File(DAY_QC_DIR / f"day{_day}_pass_qc.h5mu") as _f:
                _var = read_elem(_f["mod/guide/var"])
                _calls = read_elem(_f["mod/guide/layers/guide_assignment"])
                _cells = read_elem(_f["mod/guide/obs"]).index
            _on = np.flatnonzero(_var["type"].astype(str).isin(["targeting", "positive control"]).to_numpy())
            _g = _var.iloc[_on]
            _element = (_g["intended_target_chr"].astype(str) + ":" + _g["intended_target_start"].astype("int64").astype(str)
                        + "-" + _g["intended_target_end"].astype("int64").astype(str))
            _codes, _ids = pd.factorize(_element)
            _member = sp.csr_matrix((np.ones(len(_on), dtype=np.int32), (_on, _codes)), shape=(len(_var), len(_ids)))
            _carries = ((_calls > 0).astype(np.int32) @ _member) > 0  # cells x elements
            _low = (day_scores.loc[_cells, f"score_d{_day}"] < LOW).to_numpy()
            _info = _g.assign(element=_element.to_numpy()).groupby("element", sort=False, observed=True)[
                ["genomic_element", "putative_target_genes"]].first().reindex(_ids)
            _parts.append(pd.DataFrame({
                "day": _day, "element": _ids,
                "label": [_label(_e, str(_c), _p) for _e, _c, _p in
                          zip(_ids, _info["genomic_element"], _info["putative_target_genes"])],
                "cells": np.asarray(_carries.sum(axis=0)).ravel(),
                "low_cells": np.asarray(_carries[_low].sum(axis=0)).ravel(),
                "day_cells": len(_cells), "day_low_cells": int(_low.sum()),
            }))
        low_by_element = pd.concat(_parts, ignore_index=True).assign(
            pct_low=lambda d: 100 * d["low_cells"] / d["cells"])
        # two elements of one gene (SMAD1's two promoter elements) are told apart by position
        _same = low_by_element.duplicated(["day", "label"], keep=False)
        low_by_element.loc[_same, "label"] += low_by_element.loc[_same, "element"].map(
            lambda e: f" ({e.split(':')[0]}:{int(e.split(':')[1].split('-')[0]):,})")
        low_by_element.to_parquet(LOW_CELLS)

    low_by_element.groupby("day").agg(elements=("element", "size"), day_cells=("day_cells", "first"),
                                      day_low_cells=("day_low_cells", "first"))
    return (low_by_element,)


@app.cell(hide_code=True)
def low_plot(LOW, MIN_CELLS, TOP, es, low_by_element, np):
    _blue = es.palette(n=1)[0]
    _grey = es.palettes.chrome("light")["other"]
    with es.style("editorial", medium="notebook", theme="light"):
        low_fig, _axes = es.figure("2col", nrows=2, plot_height=330, squeeze=False)
        _baselines = {}
        for _ax, _day in zip(_axes[:, 0], ["2", "4"]):
            _d = low_by_element[(low_by_element["day"] == _day) & (low_by_element["cells"] >= MIN_CELLS)]
            _top = _d.nlargest(TOP, "pct_low").iloc[::-1]  # largest at the top
            _baseline = _baselines[_day] = 100 * _d["day_low_cells"].iloc[0] / _d["day_cells"].iloc[0]
            _y = np.arange(len(_top))
            _ax.barh(_y, _top["pct_low"], color=_blue, height=0.7)
            _ax.set_yticks(_y, _top["label"], fontsize=7.5)
            for _yy, _p, _l, _n in zip(_y, _top["pct_low"], _top["low_cells"], _top["cells"]):
                _ax.text(_p + 0.8, _yy, f"{_p:.0f}% ({_l:,}/{_n:,})", va="center", fontsize=7)
            _ax.axvline(_baseline, color=_grey, linestyle="--", linewidth=1)
            _ax.set_xlim(0, 100)
            _ax.set_ylim(-0.6, len(_top) - 0.1)
            _ax.grid(axis="y", visible=False)
            _ax.grid(axis="x", linewidth=0.5)
            _ax.tick_params(axis="y", length=0)
        es.chrome(low_fig, "Elements whose cells lag behind",
                  f"% of cells carrying the element below {LOW} on their day's marker score (low cells / cells), "
                  f"top {TOP} with at least {MIN_CELLS} cells",
                  source="Source: hiPSC-to-EC TAP-seq, pass-QC day objects",
                  panel_titles=[f"Day {_d}, D{_d} markers; dashed: all day-{_d} cells, {_b:.1f}%" for _d, _b in _baselines.items()])
    low_fig


if __name__ == "__main__":
    app.run()
