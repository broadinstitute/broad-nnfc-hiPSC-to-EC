"""Group genes by the shape of their expression over days.

Refactor of Noam's `categorize_gene_trajectories` (archived in broad-nnfc-hiPSC-to-EC_archive). What changed:

- log2(expr + 1) for the test and the shapes, not linear values;
- a gene changes when its BH-adjusted one-way ANOVA q is below `q_max` and its highest day mean is at least
  `min_fold` times its lowest, instead of F > 10;
- a gene with no variance is "not changing", never clustered;
- Ward linkage on z-scored day means instead of average linkage, which chains on large gene sets; for rows z-scored
  this way squared Euclidean distance is 2n(1 - Pearson r), so the shapes compared are the same;
- the number of clusters is scored by silhouette, and clusters are named by when they peak;
- no plotting inside.

The same file lives in broad-nnfc-hiPSC-to-EC (src/hipsc_ec/) and broad-nnfc-cmo-multiome (scripts/python/):
change both together. `python gene_trajectories.py` runs the self-check.

Usage, with `cpm` genes x samples and the day in each column name ("d2_rep1" or "day2_rep1"):

    table = test_days(cpm, parse_days(cpm.columns))
    z = zscore_rows(day_means(table)[table["changing"]])
    tree = shape_tree(z)
    scores = silhouette_by_k(z, tree)
    table["cluster"] = cut_tree(tree, z, int(scores.idxmax())).reindex(table.index, fill_value="not changing")
"""

from __future__ import annotations

import re
import warnings

import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import cdist


def parse_days(columns) -> np.ndarray:
    """The day of each column, read from "d<INT>" or "day<INT>" in its name. Every column must have one."""
    found = [re.search(r"d(?:ay)?(\d+)", str(c)) for c in columns]
    missing = [c for c, m in zip(columns, found) if m is None]
    if missing:
        raise ValueError(f"no day in these column names: {missing}")
    return np.array([int(m.group(1)) for m in found])


def test_days(
    expr: pd.DataFrame, days, *, q_max: float = 0.05, min_fold: float = 1.5, values: pd.DataFrame | None = None
) -> pd.DataFrame:
    """Per gene: the day means of log2(expr + 1), a one-way ANOVA across days and whether the gene changes.

    `expr` is genes x samples on a normalised scale (CPM). Returns one row per gene with `log2_mean_d<day>` columns,
    `F`, `p`, BH-adjusted `q`, `log2_fold_range` (highest over lowest day mean) and `changing`.
    `values`, same shape as `expr`, is an already log-scale normalisation (for example mean PFlog per pseudobulk):
    the ANOVA and the day means then use it, as `mean_d<day>` columns, while the fold rule stays on log2(expr + 1).
    """
    days = np.asarray(days)
    uniq = np.unique(days)
    if len(uniq) < 2 or min((days == d).sum() for d in uniq) < 2:
        raise ValueError("need at least two days with at least two samples each")
    log = np.log2(expr.to_numpy(dtype=float) + 1)
    fold = np.ptp(np.column_stack([log[:, days == d].mean(axis=1) for d in uniq]), axis=1)
    prefix = "log2_mean_d"
    if values is not None:
        # a mean of per-cell logs tracks detection for sparse genes, so its range is no fold change
        log, prefix = values.loc[expr.index, expr.columns].to_numpy(dtype=float), "mean_d"
    # shortcut: plain ANOVA on log CPM, no variance moderation; use a count model (pydeseq2 likelihood-ratio test)
    # if borderline genes matter
    with warnings.catch_warnings():  # genes with no variance warn, then get NaN, handled below
        warnings.simplefilter("ignore")
        f, p = stats.f_oneway(*[log[:, days == d] for d in uniq], axis=1)
    p = np.where(np.isnan(p), 1.0, p)  # no variance at all: nothing changes
    out = pd.DataFrame(
        np.column_stack([log[:, days == d].mean(axis=1) for d in uniq]),
        index=expr.index,
        columns=[f"{prefix}{d}" for d in uniq],
    )
    out["log2_fold_range"] = fold
    out["F"], out["p"], out["q"] = f, p, stats.false_discovery_control(p)
    out["changing"] = (out["q"] < q_max) & (out["log2_fold_range"] >= np.log2(min_fold))
    return out


def day_means(table: pd.DataFrame) -> pd.DataFrame:
    """The `log2_mean_d<day>` (or `mean_d<day>`) columns of `test_days`, renamed to the day numbers."""
    means = table.filter(regex=r"^(log2_)?mean_d\d+$")
    return means.set_axis([int(c.rsplit("d", 1)[1]) for c in means.columns], axis=1)


def zscore_rows(means: pd.DataFrame) -> pd.DataFrame:
    """Each gene centred and scaled across days (population sd)."""
    return means.sub(means.mean(axis=1), axis=0).div(means.std(axis=1, ddof=0), axis=0)


def shape_tree(z: pd.DataFrame) -> np.ndarray:
    """Ward linkage of z-scored day means."""
    return linkage(z.to_numpy(), method="ward")


def silhouette(z: pd.DataFrame, labels, *, sample_size: int = 4000, seed: int = 0) -> float:
    """Mean silhouette on correlation distance, over at most `sample_size` genes drawn at random."""
    x, lab = z.to_numpy(), np.asarray(labels)
    if len(x) > sample_size:
        pick = np.random.default_rng(seed).choice(len(x), sample_size, replace=False)
        x, lab = x[pick], lab[pick]
    groups, own = np.unique(lab, return_inverse=True)
    sizes = np.bincount(own)
    dist = cdist(x, x, "correlation")
    to_group = np.column_stack([dist[:, own == g].sum(axis=1) for g in range(len(groups))])
    rows = np.arange(len(x))
    a = to_group[rows, own] / np.maximum(sizes[own] - 1, 1)  # mean distance to the rest of its own cluster
    to_group = to_group / sizes
    to_group[rows, own] = np.inf
    b = to_group.min(axis=1)  # mean distance to the nearest other cluster
    s = np.where(sizes[own] > 1, (b - a) / np.maximum(a, b), 0.0)  # a singleton scores 0, as in scikit-learn
    return float(s.mean())


def silhouette_by_k(z: pd.DataFrame, tree: np.ndarray, ks=range(3, 16), **kw) -> pd.Series:
    """Mean silhouette of the Ward tree cut into each number of clusters in `ks`."""
    return pd.Series({k: silhouette(z, fcluster(tree, k, "maxclust"), **kw) for k in ks}, name="silhouette")


def cut_tree(tree: np.ndarray, z: pd.DataFrame, k: int) -> pd.Series:
    """Cut the tree into k clusters, named K1, K2, ... by the day their mean peaks, then the day it bottoms out."""
    raw = pd.Series(fcluster(tree, k, "maxclust"), index=z.index)
    mean = z.groupby(raw).mean()
    order = sorted(mean.index, key=lambda c: (mean.loc[c].to_numpy().argmax(), mean.loc[c].to_numpy().argmin()))
    return raw.map({c: f"K{i + 1}" for i, c in enumerate(order)})


if __name__ == "__main__":
    # self-check on synthetic data: three clear shapes, flat noise, and genes with no variance
    rng = np.random.default_rng(1)
    days = np.repeat([0, 1, 2, 3, 4], 4)
    shapes = {"rise": [0, 1, 2, 3, 4], "peak": [0, 2, 4, 2, 0], "fall": [4, 3, 2, 1, 0]}
    rows, truth = [], []
    for name, shape in shapes.items():
        for _ in range(50):
            base = 2 ** (np.array(shape, float)[days] * rng.uniform(0.5, 1.5) + rng.uniform(4, 8))
            rows.append(base * rng.lognormal(0, 0.1, len(days)))
            truth.append(name)
    rows += [2 ** rng.uniform(4, 8) * rng.lognormal(0, 0.1, len(days)) for _ in range(30)]
    truth += ["flat"] * 30
    rows += [np.zeros(len(days)), np.full(len(days), 50.0)]
    truth += ["zero", "constant"]
    cpm = pd.DataFrame(rows, columns=[f"d{d}_rep{i % 4 + 1}" for i, d in enumerate(days)])
    truth = pd.Series(truth, index=cpm.index)

    assert (parse_days(cpm.columns) == days).all()
    assert (parse_days(["day0_rep1", "day12_rep2"]) == [0, 12]).all()
    try:
        parse_days(["d0_rep1", "rep2"])
        raise AssertionError("a column without a day must raise")
    except ValueError:
        pass

    table = test_days(cpm, parse_days(cpm.columns))
    assert table.loc[truth.isin(shapes), "changing"].all(), "every shaped gene changes"
    assert not table.loc[truth.isin(["zero", "constant"]), "changing"].any(), "no variance means not changing"
    assert table.loc[truth == "flat", "changing"].mean() < 0.1, "flat noise rarely passes"
    same = test_days(cpm, parse_days(cpm.columns), values=np.log2(cpm + 1))  # values on the default scale: same answer
    assert np.allclose(same[["F", "log2_fold_range"]].fillna(0), table[["F", "log2_fold_range"]].fillna(0))
    assert np.allclose(day_means(same), day_means(table)) and (same["changing"] == table["changing"]).all()

    z = zscore_rows(day_means(table)[table["changing"]])
    tree = shape_tree(z)
    scores = silhouette_by_k(z, tree, ks=range(2, 7))
    assert scores.idxmax() == 3, scores
    clusters = cut_tree(tree, z, 3)
    assert (pd.crosstab(truth[clusters.index], clusters).gt(0).sum(axis=1) == 1).all(), "each shape in one cluster"
    named = pd.crosstab(truth[clusters.index], clusters).idxmax(axis=1)
    assert named.to_dict() == {"rise": "K3", "peak": "K2", "fall": "K1"}, named  # fall peaks d0, peak d2, rise d4
    print("gene_trajectories self-check passed")
