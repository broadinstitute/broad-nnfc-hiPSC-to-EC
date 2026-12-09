# /// script
# requires-python = ">=3.13"
# dependencies = [
#     "anndata==0.13.4",
#     "h5py>=3.12.0",
#     "marimo>=0.25.2",
#     "matplotlib==3.11.2",
#     "numpy==2.5.5",
#     "pandas==3.1.1",
#     "scipy==1.18.1",
# ]
# ///

import marimo

__generated_with = "0.26.1"
app = marimo.App(width="medium", auto_download=["html"])


@app.cell
def imports():
    import marimo as mo
    from pathlib import Path

    import h5py
    import numpy as np
    import pandas as pd
    from anndata.io import read_elem
    from matplotlib.patches import Rectangle
    from scipy import stats

    import econstyle as es
    from hipsc_ec import gene_trajectories as gt

    es.fonts.ensure(quiet=True)
    return Rectangle, es, gt, h5py, mo, np, pd, read_elem


@app.cell(hide_code=True)
def title_md(mo):
    mo.md(r"""
    # Expression patterns of the readout genes

    The 292 readout genes grouped by how their expression moves across days 0, 2 and 4, with
    `hipsc_ec.gene_trajectories` (a refactor of Noam's function).

    Expression is a pseudobulk per day and replicate from the pass-QC day objects
    (`results/2026-12-04_day_objects_qc`), all channels of a replicate summed.
    """)


@app.cell
def paths(mo):
    REPO_DIR = mo.notebook_dir().parents[1]
    QC_DIR = REPO_DIR / "results" / "2026-12-04_day_objects_qc"
    OUT_DIR = REPO_DIR / "results" / "2026-12-09_gene_classification"
    OUT_DIR.mkdir(exist_ok=True)
    DAYS = [0, 2, 4]
    return DAYS, OUT_DIR, QC_DIR


@app.cell(hide_code=True)
def pseudobulk_md(mo):
    mo.md(r"""
    ## Pseudobulk

    Readout-gene counts summed over the pass-QC cells of each replicate; CPM divides by the cells' total counts over all
    genes, so it is per million of everything the cells captured. Every cell enters, whatever guide it carries: a guide
    lowers its target in a small share of cells, too few to move a replicate's sum.
    """)


@app.cell
def pseudobulk(DAYS, QC_DIR, gt, h5py, mo, np, pd, read_elem):
    _counts, _totals = {}, {}
    for _d in DAYS:
        with h5py.File(QC_DIR / f"day{_d}_pass_qc.h5mu", "r") as _f:
            _obs = read_elem(_f["obs"])
            _var = read_elem(_f["mod/gene/var"])
            _gene_obs = read_elem(_f["mod/gene/obs"])
            _x = read_elem(_f["mod/gene/X"])
        assert (_gene_obs.index == _obs.index).all(), "gene modality and object must list the same cells"
        _readout = _var["readout"].fillna(False).to_numpy(dtype=bool)
        if _d == DAYS[0]:
            readout_genes = _var.loc[_readout, ["symbol"]]
        assert (_var.index[_readout] == readout_genes.index).all(), "every day must hold the same readout genes"
        _keep = _obs["pass_qc"].to_numpy(dtype=bool)
        _rep = _obs["replicate"].astype(str).to_numpy()
        for _r in sorted(set(_rep[_keep])):
            _m = _keep & (_rep == _r)
            _counts[f"d{_d}_rep{_r}"] = np.asarray(_x[_m][:, _readout].sum(axis=0)).ravel()
            _totals[f"d{_d}_rep{_r}"] = {"cells": int(_m.sum()), "total_counts": int(_gene_obs.loc[_m, "total_counts"].sum())}

    readout_counts = pd.DataFrame(_counts, index=readout_genes.index)
    pseudobulks = pd.DataFrame(_totals).T
    cpm = readout_counts / pseudobulks["total_counts"] * 1e6
    pseudobulks["readout_share"] = (readout_counts.sum() / pseudobulks["total_counts"]).round(3)
    _share = pseudobulks["readout_share"].groupby(gt.parse_days(pseudobulks.index)).mean()
    mo.md(
        f"**{len(readout_counts)} readout genes**, **{readout_counts.shape[1]} pseudobulks** of "
        f"{pseudobulks['cells'].min():,} to {pseudobulks['cells'].max():,} cells. The readout genes hold "
        f"{_share.iloc[0]:.0%} of the counts on day {DAYS[0]} and {_share.iloc[-1]:.0%} on day {DAYS[-1]}."
    )
    return cpm, readout_counts, readout_genes


@app.cell(hide_code=True)
def method_md(mo):
    mo.md(r"""
    ## Patterns

    Each readout gene has 12 values: log2(CPM + 1) in 4 replicates on each of days 0, 2 and 4.

    **1. Does the gene change?** A one-way ANOVA across days uses all 12 values. It asks whether the day means
    differ by more than the replicates scatter within a day, giving one p-value per gene, BH-adjusted across genes.
    A gene is *changing* if q is below 0.05 and its highest day mean is at least 1.5-fold its lowest. The test says
    that some day differs, not which one; the shape below shows that.

    **2. Average the replicates.** For each changing gene, the 4 replicates of a day are averaged into one day mean.
    From here on a gene is a line of 3 points, one per day. Replicate scatter has done its job in the test and plays
    no further part.

    **3. Z-score each line.** Each gene's 3 day means are centred on their own average and divided by their own
    standard deviation: z = (day mean − average) / SD. This keeps the shape and drops the level and the size of
    the change. Two genes rising in steps, one low and one high, become the same line:

    | | d0 | d2 | d4 |
    |---|---|---|---|
    | Gene A, day mean | 2 | 4 | 6 |
    | Gene B, day mean | 8 | 9 | 10 |
    | Both, z-scored | −1.22 | 0 | 1.22 |

    With three days a z-scored line has one degree of freedom: once centred and scaled, a single angle fixes the
    three points, so every shape is a position on a circle (rise, peak at day 2, fall, dip at day 2 and the steps
    between). The z-score stretches every gene to the same spread, even one that barely moves. That is why the test
    comes first.

    **4. Cluster the lines.** The distance between two genes is the Euclidean distance between their z-scored lines,
    day by day. For z-scored lines this tracks correlation, so close means the same shape and the farthest apart are
    mirror images. Ward linkage builds a tree from the bottom up: every gene starts alone, and at each step the two
    groups whose merge adds the least scatter around their average line are joined.

    **5. Choose the number of groups.** Cutting the tree gives k groups. For k from 3 to 12 the silhouette compares,
    for each gene, its average distance to its own group with that to the nearest other group: near 1 means well
    inside its group, near 0 means on a border. The k with the best average is the default; the slider overrides it.

    **6. Name the groups.** A group's average z-scored line is its typical shape. Groups are named K1, K2, ... in order
    of the day that line peaks, then the day it bottoms out.
    """)


@app.cell(hide_code=True)
def example(
    CHANGE_FOLD,
    CHANGE_Q,
    DAYS,
    cpm,
    es,
    gt,
    mo,
    np,
    readout_genes,
    trajectory_table,
):
    _log = np.log2(cpm + 1)
    _days = gt.parse_days(cpm.columns)
    _means = gt.day_means(trajectory_table)
    _t = trajectory_table.assign(peak=_means.columns[_means.to_numpy().argmax(axis=1)])
    _t = _t[_means.mean(axis=1) > 3]  # well expressed, so the example is not about low counts
    _zt = gt.zscore_rows(_means.loc[_t.index])
    _mid = DAYS[len(DAYS) // 2]
    _peak_score = _zt[_mid] - _zt[[DAYS[0], DAYS[-1]]].max(axis=1)  # how far the middle day stands above both ends
    _candidates = {
        "rises": _t[_t["changing"] & (_t["peak"] == DAYS[-1])]["F"],
        "peaks mid-course": _peak_score[_t["changing"]],
        "significant, but small": _t[(_t["q"] < CHANGE_Q) & ~_t["changing"]]["F"],
        "flat": -_t["F"],
    }
    _pick = {_k: _v.idxmax() for _k, _v in _candidates.items() if len(_v)}  # a kind with no gene is left out
    _z = gt.zscore_rows(_means.loc[list(_pick.values())])
    _vals = _log.loc[list(_pick.values())].to_numpy()
    _pad = 0.05 * (_vals.max() - min(_vals.min(), 0))
    _step = DAYS[1] - DAYS[0]
    _grey, _blue = es.palettes.chrome("light")["other"], es.palette(n=1)[0]
    with es.style("editorial", medium="notebook", theme="light"):
        _fig, _axes = es.figure("2col", nrows=2, ncols=len(_pick), plot_height=80, sharex=True, squeeze=False)
        for _j, (_label, _gene) in enumerate(_pick.items()):
            _sc = _axes[0, _j].scatter(_days, _log.loc[_gene], s=8, color=_grey, linewidths=0)
            _sc._econ_furniture = True  # replicates as context, the day mean is the series
            _axes[0, _j].plot(DAYS, _means.loc[_gene].to_numpy(), color=_blue, lw=1.5)
            _axes[0, _j].set_title(readout_genes.loc[_gene, "symbol"], loc="left")
            _axes[0, _j].set_ylim(min(_vals.min(), 0) - _pad, _vals.max() + _pad)  # one scale for all, so levels compare
            _axes[1, _j].plot(DAYS, _z.loc[_gene].to_numpy(), color=_blue, lw=1.5)
            _axes[1, _j].set_title("changing" if trajectory_table.loc[_gene, "changing"] else "not changing", loc="left")
            _axes[1, _j].set_ylim(-2.2, 2.2)
            _axes[1, _j].set_xticks(DAYS)
            _axes[1, _j].set_xlim(DAYS[0] - 0.3 * _step, DAYS[-1] + 0.8 * _step)  # room for edge points and tick labels
        es.chrome(_fig, "Genes through the method",
            "Top: log2(CPM + 1), replicates and day mean; bottom: z-scored means",
            source="Source: hiPSC-to-EC TAP-seq, pass-QC day objects", xlabel="Day")
    mo.vstack([
        mo.md(
            "**An example.** The test asks whether the day means differ by more than the replicates scatter, and whether "
            f"the highest day mean is at least {CHANGE_FOLD}-fold the lowest. Only genes passing both get a shape: "
            "the bottom row, the day means z-scored, is what the clustering compares. The flat gene shows why the test "
            "comes first: once z-scored, noise looks as much like a shape as a real change does."
        ),
        _fig,
    ])


@app.cell
def patterns(cpm, gt, mo):
    CHANGE_Q, CHANGE_FOLD = 0.05, 1.5
    trajectory_table = gt.test_days(cpm, gt.parse_days(cpm.columns), q_max=CHANGE_Q, min_fold=CHANGE_FOLD)
    changing = trajectory_table["changing"]
    shape_z = gt.zscore_rows(gt.day_means(trajectory_table)[changing])
    ward_tree = gt.shape_tree(shape_z)
    silhouette = gt.silhouette_by_k(shape_z, ward_tree, ks=range(3, 13))
    mo.md(
        f"**{changing.sum()} of {len(cpm)} readout genes change** (q < {CHANGE_Q} and at least {CHANGE_FOLD}-fold). "
        f"Best silhouette {silhouette.max():.2f} at {silhouette.idxmax()} clusters; "
        f"the next best count scores {silhouette.drop(silhouette.idxmax()).max():.2f}."
    )
    return (
        CHANGE_FOLD,
        CHANGE_Q,
        shape_z,
        silhouette,
        trajectory_table,
        ward_tree,
    )


@app.cell
def k_slider(mo, silhouette):
    k_slider = mo.ui.slider(3, 12, value=int(silhouette.idxmax()), label="Clusters", show_value=True)
    k_slider
    return (k_slider,)


@app.cell
def clusters(cpm, gt, k_slider, shape_z, ward_tree):
    clusters = gt.cut_tree(ward_tree, shape_z, k_slider.value).reindex(cpm.index, fill_value="not changing")
    cluster_order = [f"K{_i + 1}" for _i in range(k_slider.value)] + ["not changing"]

    return cluster_order, clusters


@app.cell
def trajectory_grid_fn(DAYS, Rectangle, es):
    def trajectory_grid(z, labels, order, title, subtitle):
        """Small multiples of z-scored trajectories, one panel per group, five panels a row."""
        grey, blue = es.palettes.chrome("light")["other"], es.palette(n=1)[0]
        labels = labels.reindex(z.index)
        ncols = 5
        nrows = -(-len(order) // ncols)
        with es.style("editorial", medium="notebook", theme="light"):
            fig, axes = es.figure("2col", nrows=nrows, ncols=ncols, plot_height=70, sharex=True, sharey=True, squeeze=False)
            for ax, g in zip(axes.flat, order):
                zg = z[labels == g]
                for ln in ax.plot(DAYS, zg.T.to_numpy(), color=grey, lw=0.5, alpha=0.5):
                    ln._econ_furniture = True  # context lines, not a series
                ax.plot(DAYS, zg.mean().to_numpy(), color=blue, lw=2)
                ax.set_title(f"{g} ({len(zg)})", loc="left")
                ax.set_xticks(DAYS)
                ax.set_xlim(DAYS[0] - 0.3 * (DAYS[1] - DAYS[0]), DAYS[-1] + 0.8 * (DAYS[1] - DAYS[0]))  # room at the edges
            for ax in axes.flat[len(order):]:
                ax.remove()
            es.chrome(fig, title, subtitle, source="Source: hiPSC-to-EC TAP-seq, pass-QC day objects", xlabel="Day")
            # shortcut: econstyle tags every grid slot, so drop the markers of empty ones; remove if econstyle skips them
            w = es.marks()["panel"]["marker"]["w"]
            for a in [a for a in fig._econ.artists if isinstance(a, Rectangle) and abs(a.get_width() - w) < 1e-9][len(order):]:
                a.remove()
                fig._econ.artists.remove(a)
        return fig

    return (trajectory_grid,)


@app.cell
def trajectories_plot(
    cluster_order,
    clusters,
    gt,
    trajectory_grid,
    trajectory_table,
):
    groups_fig = trajectory_grid(
        gt.zscore_rows(gt.day_means(trajectory_table)),
        clusters,
        cluster_order,
        "Readout genes by shape",
        "Mean log2(CPM + 1) per day, z-scored per gene; grey: genes, blue: group mean",
    )
    groups_fig
    return (groups_fig,)


@app.cell(hide_code=True)
def save_md(mo):
    mo.md(r"""
    ## Output

    Saved in `results/2026-12-09_gene_classification/`: `readout_gene_trajectories.tsv`, one row per readout gene with
    the day means, the test and the cluster (which follows the slider); `readout_pseudobulk_counts.tsv`, the raw counts
    of every readout gene per day and replicate; and `readout_gene_trajectories.png`, the shapes plot for the same
    clusters, so the cluster names can be read.
    """)


@app.cell
def save(
    OUT_DIR,
    clusters,
    es,
    groups_fig,
    mo,
    readout_counts,
    readout_genes,
    trajectory_table,
):
    readout_genes.join(trajectory_table).assign(cluster=clusters).to_csv(
        OUT_DIR / "readout_gene_trajectories.tsv", sep="\t", index_label="gene_id"
    )
    es.save(groups_fig, OUT_DIR / "readout_gene_trajectories.png", retina=True)  # the shapes behind the cluster names
    readout_counts.to_csv(OUT_DIR / "readout_pseudobulk_counts.tsv", sep="\t", index_label="gene_id")
    mo.md(
        "Wrote `readout_gene_trajectories.tsv`, `readout_pseudobulk_counts.tsv` and `readout_gene_trajectories.png` "
        f"to `{OUT_DIR}`."
    )


if __name__ == "__main__":
    app.run()
