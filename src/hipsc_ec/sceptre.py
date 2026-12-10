"""pysceptre results: power, hits, IHW strata, long-range links, trans background.

Moved verbatim from the notebooks' helper cells on 2026-12-07."""

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
from hipsc_ec.style import headline, house_style


def plot_powered_by_effect(
    powered, totals=None, reference=None, reference_label="", legend_title="", title="", subtitle=""
):
    """Powered pairs against effect size, one line per ordered group, from none at no effect.

    `powered`: one row per effect size (0 to 1), one column per group, counts of pairs.
    `totals`: pairs per group; with `reference`, each group's dot there is labelled with its share.
    """
    # Okabe-Ito, warm to cool along the groups' order (yellow left out: too faint for a line on white),
    # and each one's text tint, at least 4.5:1 on white
    colours = ["#D55E00", "#E69F00", "#009E73", "#56B4E9", "#0072B2"]
    tints = ["#C35500", "#9F6D00", "#008661", "#0E7DB0", "#0072B2"]
    if powered.shape[1] > len(colours):
        raise ValueError(f"At most {len(colours)} groups, not {powered.shape[1]}.")
    effects = 100 * np.r_[0, powered.index.to_numpy(dtype=float)]
    top = powered.to_numpy().max() * 1.1
    fig, ax = plt.subplots(figsize=(7.5, 4.4))
    fig.subplots_adjust(left=0.11, right=0.95, bottom=0.12, top=0.74)
    if reference is not None:
        ax.axvline(100 * reference, color="0.1", linewidth=1)
        ax.annotate(reference_label, (100 * reference, 1), xycoords=("data", "axes fraction"),
                    xytext=(4, -9), textcoords="offset points", fontsize=8, color="0.1")
    # no pair is powered at no effect, where power is the test's own false-positive rate
    for (name, counts), colour in zip(powered.items(), colours):
        ax.plot(effects, np.r_[0, counts.to_numpy()] / 1e3, color=colour, linewidth=2, marker="o",
                markersize=4, markevery=slice(1, None), label=name)
    if reference is not None and totals is not None:
        # below and right of its dot; dots on the axis stack up its left side instead, lowest group lowest
        stacked = 0
        for (name, counts), tint in zip(powered.items(), tints):
            count = counts.loc[reference]
            share = count / totals.loc[name]
            text = f"{share:.1%}" if 0 < share < 0.01 else f"{share:.0%}"
            if count < 0.04 * top:
                offset, ha = (-5, 3 + 11 * stacked), "right"
                stacked += 1
            else:
                offset, ha = (5, -12), "left"
            ax.annotate(text, (100 * reference, count / 1e3), xytext=offset, textcoords="offset points",
                        ha=ha, fontsize=8.5, fontweight="bold", color=tint)
    ax.set_xticks(effects, [f"{e:g}" for e in effects])
    ax.set(xlim=(0, effects[-1] * 1.02), ylim=(0, top / 1e3), xlabel="Negative effect (%)", ylabel="Pairs, thousands")
    ax.tick_params(axis="x", length=0)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.03), ncol=powered.shape[1], frameon=False,
              fontsize=8.5, handlelength=1.6, columnspacing=1.4, title=legend_title, title_fontsize=8.5,
              alignment="left", borderaxespad=0, borderpad=0)
    house_style(ax)
    headline(fig, title, subtitle)
    return fig


def plot_hits_by_class(hits, tested=None, title="", subtitle=""):
    """Hits per class, negative effects leftward and positive rightward, each bar split by distance to the TSS.

    `hits`: one row per hit, with categorical `pair_class` and `distance` and boolean `down`.
    `tested`: pairs tested per class, printed under each class's name.
    """
    # Okabe-Ito, warm to cool from near to far, all at least 3:1 on white
    colours = ["#D55E00", "#009E73", "#0072B2"]
    gridline = "#B7C6CF"
    distances = list(hits["distance"].cat.categories)
    if len(distances) > len(colours):
        raise ValueError(f"At most {len(colours)} distance bins, not {len(distances)}.")
    counts = hits.groupby(["pair_class", "down", "distance"], observed=False).size()
    classes = list(hits.groupby("pair_class", observed=False).size().sort_values(kind="stable").index)  # most hits on top
    rows = np.arange(len(classes))
    height = 2.0 + 0.55 * len(classes)
    fig, ax = plt.subplots(figsize=(7.5, height))
    fig.subplots_adjust(left=0.2, right=0.95, bottom=0.5 / height, top=1 - 1.4 / height)
    widest = 0
    for side, down in ((-1, True), (1, False)):
        filled = np.zeros(len(classes))
        for distance, colour in zip(distances, colours):
            width = np.array([counts.loc[(c, down, distance)] for c in classes], dtype=float)
            ax.barh(rows, side * width, left=side * filled, height=0.62, color=colour, linewidth=0,
                    label=distance if down else None)
            filled += width
        widest = max(widest, filled.max())
        for row, total in zip(rows, filled):
            ax.annotate(f"{total:.0f}", (side * total, row), xytext=(4 * side, 0), textcoords="offset points",
                        ha="left" if side > 0 else "right", va="center", fontsize=8.5, color="0.1")
    limit = widest * 1.15
    ax.axvline(0, color="0.1", linewidth=1)
    ax.set_xlim(-limit, limit)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{abs(v):g}"))
    names = [f"{c}\n{tested[c]:,} tested" if tested is not None else c for c in classes]
    ax.set_yticks(rows, names)
    ax.set_ylim(-0.6, len(classes) - 0.4)
    ax.set_xlabel("Hits")
    ax.set_axisbelow(True)
    ax.grid(axis="x", linewidth=0.5, color=gridline)
    ax.grid(axis="y", visible=False)
    ax.spines[["top", "right", "left", "bottom"]].set_visible(False)
    ax.tick_params(axis="both", length=0)
    ax.tick_params(axis="y", labelsize=8.5)
    for x, text, ha in ((-0.02, "← Negative effect", "right"), (0.02, "Positive effect →", "left")):
        ax.annotate(text, (0.5 + x, 1), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points",
                    ha=ha, va="bottom", fontsize=9, fontweight="bold", color="0.1")
    ax.legend(loc="lower left", bbox_to_anchor=(-0.2 / 0.75 + 0.03 / 0.75, 1.1), ncol=len(distances), frameon=False,
              fontsize=8.5, handlelength=1.2, columnspacing=1.4, title="Distance to the TSS", title_fontsize=8.5,
              alignment="left", borderaxespad=0, borderpad=0)
    fig.text(0.03, 1 - 0.3 / height, title, fontsize=13, fontweight="bold", ha="left")
    fig.text(0.03, 1 - 0.55 / height, subtitle, fontsize=9.5, color="0.3", ha="left")
    return fig


def links_vs_trans(by_distance):
    """Per distance bin, cis links and how many of them the trans level accounts for, as counts.

    `by_distance`: `run_specificity_check`'s `by_distance` table. The trans count of a bin is its tested
    pairs times its matched trans rate; the links above it are the rest, with the bootstrap interval.
    """
    expected = by_distance["pairs"] * by_distance["background"]
    above = (by_distance["links"] - expected).clip(lower=0)
    return pd.DataFrame(
        {
            "tested pairs": by_distance["pairs"].to_numpy(),
            "significant cis": by_distance["links"].to_numpy(),
            "significant trans, expected": expected.round(3).to_numpy(),
            "cis above the trans level": above.round(1).to_numpy(),
            "above, 95% interval": [
                f"{max(n * lo, 0):.1f} to {n * hi:.1f}" if n > 0 else ""
                for n, lo, hi in zip(by_distance["links"], by_distance["above_lo"].fillna(0), by_distance["above_hi"].fillna(0))
            ],
        },
        index=pd.Index(by_distance["distance_bin"].astype(str), name="distance to the TSS"),
    )


def plot_links_vs_trans(counts, title="", subtitle=""):
    """Per distance bin, the cis links stacked as above and within the trans level, beside the trans count.

    `counts`: `links_vs_trans` output.
    """
    blue, vermillion, tint = "#0072B2", "#D55E00", "#C35500"  # Okabe-Ito; tint: vermillion text, 4.5:1
    x = np.arange(len(counts))
    links = counts["significant cis"].to_numpy(dtype=float)
    trans = counts["significant trans, expected"].to_numpy(dtype=float)
    within = np.minimum(trans, links)
    width = 0.34
    fig, ax = plt.subplots(figsize=(7.5, 4.4))
    fig.subplots_adjust(left=0.11, right=0.95, bottom=0.14, top=0.74)
    ax.bar(x - width / 2, within, width, color=vermillion, linewidth=0, label="Cis, within the trans level")
    ax.bar(x - width / 2, links - within, width, bottom=within, color=blue, linewidth=0, label="Cis, above the trans level")
    ax.bar(x + width / 2, trans, width, color=vermillion, linewidth=0, alpha=0.45,
           label="Trans level: significant pairs expected")
    top = max(links.max(), trans.max(), 1)
    for xi, n, t in zip(x, links, trans):
        ax.annotate(f"{n:.0f}", (xi - width / 2, n), xytext=(0, 3), textcoords="offset points", ha="center",
                    fontsize=9, fontweight="bold", color="0.1")
        label = "<0.1" if 0 < t < 0.05 else (f"{t:.1f}" if t < 10 else f"{t:.0f}")
        ax.annotate(label, (xi + width / 2, t), xytext=(0, 3),
                    textcoords="offset points", ha="center", fontsize=8.5, color=tint)
    ax.set_xticks(x, [f"{b}\n{n:,} tested" for b, n in zip(counts.index, counts["tested pairs"])])
    ax.set(xlim=(-0.6, len(counts) - 0.4), ylim=(0, top * 1.15), ylabel="Significant pairs")
    ax.tick_params(axis="x", length=0, labelsize=8.5)
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    handles, labels = ax.get_legend_handles_labels()
    order = [1, 0, 2]  # blue first: the cis links above the trans level are the point
    ax.legend([handles[i] for i in order], [labels[i] for i in order], loc="lower left", bbox_to_anchor=(0, 1.03), ncol=3, frameon=False, fontsize=8.5, handlelength=1.2,
              columnspacing=1.4, borderaxespad=0, borderpad=0)
    house_style(ax)
    headline(fig, title, subtitle)
    return fig


def plot_ihw_weights(weights, labels, xlabel="", title="", subtitle=""):
    """IHW's weight per stratum: each fold a thin grey line, their mean in blue, 1 (Benjamini-Hochberg's) in black.

    `weights`: strata x folds, as `IHWResult.weights(levels_only=True)` returns it.
    `labels`: one tick label per stratum.
    """
    strata = np.arange(len(weights))
    height = 4.4
    fig, ax = plt.subplots(figsize=(7.5, height))
    fig.subplots_adjust(left=0.08, right=0.97, bottom=0.17, top=1 - 1.05 / height)
    ax.axhline(1, color="0.1", linewidth=1, label="Benjamini-Hochberg, 1")
    for fold, column in enumerate(weights.T):
        ax.plot(strata, column, color="0.7", linewidth=0.8, marker="o", markersize=2.5,
                label="One fold" if fold == 0 else None)
    ax.plot(strata, weights.mean(axis=1), color="#0072B2", linewidth=2, marker="o", markersize=4,
            label="Mean of the folds")
    ax.set_xticks(strata, labels)
    ax.set_xlim(-0.6, len(strata) - 0.4)
    ax.set_ylim(0, None)
    ax.set_xlabel(xlabel, fontsize=9)
    ax.set_axisbelow(True)
    ax.grid(axis="y", linewidth=0.5, color="#B7C6CF")
    ax.grid(axis="x", visible=False)
    ax.spines[["top", "right", "left", "bottom"]].set_visible(False)
    ax.tick_params(axis="both", length=0, labelsize=8.5)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.02), ncol=3, frameon=False, fontsize=8.5,
              handlelength=1.6, borderaxespad=0, borderpad=0)
    fig.text(0.03, 1 - 0.3 / height, title, fontsize=13, fontweight="bold", ha="left")
    fig.text(0.03, 1 - 0.55 / height, subtitle, fontsize=9.5, color="0.3", ha="left")
    return fig


def plot_pvalues_by_stratum(pvalues, labels, bins=10, ncols=5, title="", subtitle=""):
    """P-value counts per stratum in small multiples, each with the count a bin holds if every pair is null.

    `pvalues`: one array per stratum.
    `labels`: one panel title per stratum.
    """
    edges = np.linspace(0, 1, bins + 1)
    counts = [np.histogram(p, edges)[0] for p in pvalues]
    nrows = -(-len(pvalues) // ncols)
    height = 1.3 + 1.25 * nrows
    fig, axes = plt.subplots(nrows, ncols, figsize=(7.5, height), sharex=True, sharey=True, squeeze=False)
    fig.subplots_adjust(left=0.08, right=0.97, bottom=0.45 / height, top=1 - 1.05 / height, hspace=0.55, wspace=0.15)
    top = max(c.max() for c in counts) * 1.08
    for ax, count, p, label in zip(axes.flat, counts, pvalues, labels):
        ax.bar(edges[:-1], count, width=1 / bins, align="edge", color="#0072B2", linewidth=0)
        ax.axhline(len(p) / bins, color="0.1", linewidth=1, linestyle=(0, (3, 2)))
        ax.set_title(label, fontsize=8.5, loc="left", pad=3)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, top)
        ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"])
        ax.set_axisbelow(True)
        ax.grid(axis="y", linewidth=0.5, color="#B7C6CF")
        ax.grid(axis="x", visible=False)
        ax.spines[["top", "right", "left", "bottom"]].set_visible(False)
        ax.tick_params(axis="both", length=0, labelsize=8.5)
    for ax in axes.flat[len(pvalues):]:
        ax.set_visible(False)
    fig.text(0.03, 1 - 0.3 / height, title, fontsize=13, fontweight="bold", ha="left")
    fig.text(0.03, 1 - 0.55 / height, subtitle, fontsize=9.5, color="0.3", ha="left")
    return fig


def plot_hits_by_stratum(hits, labels, xlabel="", title="", subtitle="", colours=("#D55E00", "#0072B2")):
    """Hits per stratum, one bar per correction side by side, each numbered.

    `hits`: one row per stratum, one column per correction (at most two), counts.
    `labels`: one tick label per stratum.
    `colours`: one per correction; the default is Okabe-Ito, both at least 3:1 on white.
    """
    if hits.shape[1] > len(colours):
        raise ValueError(f"At most {len(colours)} corrections, not {hits.shape[1]}.")
    strata = np.arange(len(hits))
    width = 0.4
    height = 4.4
    fig, ax = plt.subplots(figsize=(7.5, height))
    fig.subplots_adjust(left=0.08, right=0.97, bottom=0.17, top=1 - 1.05 / height)
    for i, ((name, count), colour) in enumerate(zip(hits.items(), colours)):
        x = strata + (i - 0.5) * width
        ax.bar(x, count, width=width, color=colour, linewidth=0, label=name)
        for xi, n in zip(x, count):
            if n:
                ax.annotate(f"{n:.0f}", (xi, n), xytext=(0, 2), textcoords="offset points", ha="center",
                            va="bottom", fontsize=7, color="0.1")
    ax.set_xticks(strata, labels)
    ax.set_xlim(-0.6, len(strata) - 0.4)
    ax.set_ylim(0, hits.to_numpy().max() * 1.1)
    ax.set_xlabel(xlabel, fontsize=9)
    ax.set_axisbelow(True)
    ax.grid(axis="y", linewidth=0.5, color="#B7C6CF")
    ax.grid(axis="x", visible=False)
    ax.spines[["top", "right", "left", "bottom"]].set_visible(False)
    ax.tick_params(axis="both", length=0, labelsize=8.5)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.02), ncol=hits.shape[1], frameon=False, fontsize=8.5,
              handlelength=1.2, borderaxespad=0, borderpad=0)
    fig.text(0.03, 1 - 0.3 / height, title, fontsize=13, fontweight="bold", ha="left")
    fig.text(0.03, 1 - 0.55 / height, subtitle, fontsize=9.5, color="0.3", ha="left")
    return fig


def above_background_at_cutoffs(links, background, cutoff, link, *, distance_bins, n_bootstrap=2000, seed=None):
    """pysceptre's `above_background_by_distance`, with each cis pair called at its own cutoff.

    IHW calls each pair at its weight times one threshold. A pair's matched background is then its gene's
    trans call rate at that pair's cutoff. With one cutoff for every pair this is pysceptre's function, draws
    included.

    `links`, `background`: `run_specificity_check`'s tables of the same names.
    `cutoff`, `link`: per row of `links`, the nominal p-value it is called at, and whether it is a link.

    Returns pysceptre's table: per bin `distance_bin`, `pairs`, `links`, then `cis_rate`, `background` and
    `above`, each with `_lo` and `_hi` (the 2.5 and 97.5 percentiles of a bootstrap over elements).
    """
    import warnings

    edges = np.asarray(distance_bins, dtype=float)
    n_bins = edges.size - 1
    elements = pd.Index(np.sort(links["grna_target"].unique()))
    genes = pd.Index(np.sort(links["response_id"].unique()))
    shape = (len(elements), len(genes))
    rng = np.random.default_rng(seed)
    weights = np.vstack(
        [np.ones(len(elements)), rng.multinomial(len(elements), np.full(len(elements), 1.0 / len(elements)), n_bootstrap)]
    ).astype(float)

    def per_gene(rows, cols):
        """Each draw's weighted count per gene of the (element, gene) entries given."""
        return (sparse.csc_matrix((np.ones(rows.size), (rows, cols)), shape=shape).T @ weights.T).T

    te = elements.get_indexer(background["grna_target"])
    tg = genes.get_indexer(background["response_id"])
    inside = (te >= 0) & (tg >= 0)
    te, tg = te[inside], tg[inside]
    p = background["p_value"].to_numpy(dtype=float)[inside]
    down = background["log_2_fold_change"].to_numpy(dtype=float)[inside] < 0
    tested = per_gene(te, tg)

    ce = elements.get_indexer(links["grna_target"])
    cg = genes.get_indexer(links["response_id"])
    cb = pd.cut(links["distance"], edges, include_lowest=True, labels=False).to_numpy()
    if np.isnan(cb).any():
        raise ValueError(f"{int(np.isnan(cb).sum())} pair(s) have a distance outside distance_bins")
    cb = cb.astype(int)
    pairs_eb, links_eb = np.zeros((len(elements), n_bins)), np.zeros((len(elements), n_bins))
    np.add.at(pairs_eb, (ce, cb), 1.0)
    np.add.at(links_eb, (ce, cb), np.asarray(link, dtype=float))

    cutoff = np.asarray(cutoff, dtype=float)
    expected = np.zeros((weights.shape[0], n_bins))
    for c in np.unique(cutoff):
        # a trans test is a call at c as a cis pair is: p <= c with a negative effect
        called = down & (p <= c)
        with np.errstate(divide="ignore", invalid="ignore"):
            rate = np.nan_to_num(per_gene(te[called], tg[called]) / tested)
        rows = np.flatnonzero(cutoff == c)
        for b in range(n_bins):
            r = rows[cb[rows] == b]
            expected[:, b] += (per_gene(ce[r], cg[r]) * rate).sum(axis=1)

    n = weights @ pairs_eb
    out = pd.DataFrame(
        {
            "distance_bin": [
                f"> {a / 1000:g} kb" if np.isinf(b) else f"{a / 1000:g} to {b / 1000:g} kb"
                for a, b in zip(edges[:-1], edges[1:])
            ],
            "pairs": pairs_eb.sum(0).astype(int),
            "links": links_eb.sum(0).astype(int),
        }
    )
    with np.errstate(divide="ignore", invalid="ignore"), warnings.catch_warnings():
        # a bin no draw can estimate is NaN, as in pysceptre
        warnings.simplefilter("ignore", RuntimeWarning)
        cis, back = (weights @ links_eb) / n, expected / n
        for name, d in (("cis_rate", cis), ("background", back), ("above", (cis - back) / cis)):
            out[name] = d[0]
            out[f"{name}_lo"], out[f"{name}_hi"] = np.nanpercentile(d[1:], [2.5, 97.5], axis=0)
    return out
