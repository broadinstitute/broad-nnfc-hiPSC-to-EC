"""Guide QC: depth, calls by threshold, replicates, cells per guide, pairs.

Moved verbatim from the notebooks' helper cells on 2026-12-07."""

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from hipsc_ec.style import headline, house_style


def plot_depth(guides, gene_umis, cap=16, title="", subtitle=""):
    """Median gene UMIs by guides assigned, relative to one-guide cells, against a doublet's 2."""
    blue = "#006BA2"
    frame = pd.DataFrame({"guides": np.minimum(guides, cap), "gene": gene_umis})
    median = frame.groupby("guides")["gene"].median()
    ratio = median / median.loc[1]
    fig, ax = plt.subplots(figsize=(7.5, 3.6))
    fig.subplots_adjust(left=0.11, right=0.93, bottom=0.15, top=0.76)
    ax.axhline(2, color="0.1", linewidth=1, linestyle=(0, (4, 2)))
    ax.annotate("a doublet: twice one cell's UMIs", (ratio.index[0], 2), xytext=(0, 4),
                textcoords="offset points", fontsize=8, color="0.1")
    ax.plot(ratio.index, ratio.to_numpy(), color=blue, linewidth=2, marker="o", markersize=4)
    ax.annotate(f"{ratio.iloc[-1]:.2f}×", (ratio.index[-1], ratio.iloc[-1]), xytext=(6, 0),
                textcoords="offset points", va="center", fontsize=9, color=blue, fontweight="bold")
    ax.set_xticks(ratio.index, [str(v) for v in ratio.index[:-1]] + [f"{cap}+"])
    ax.set(xlim=(ratio.index[0] - 0.5, cap + 0.5), ylim=(0, 2.3), xlabel="Guides assigned to the cell",
           ylabel="Gene UMIs, × one-guide cells")
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.tick_params(axis="x", length=0, labelsize=8)
    house_style(ax)
    headline(fig, title, subtitle)
    return fig


def calls_by_threshold(umis, top=200):
    """Guide calls (counts at or above the threshold) for every threshold from 1 to `top`."""
    tally = np.bincount(np.minimum(np.asarray(umis, dtype=np.int64), top + 1), minlength=top + 2)
    at_least = tally[::-1].cumsum()[::-1]
    return pd.Series(at_least[1 : top + 1], index=pd.RangeIndex(1, top + 1, name="threshold"), name="calls")


def plot_calls_by_threshold(calls, chosen, title="", subtitle=""):
    """Guide calls against the threshold, from 2 UMIs, with the chosen threshold and the stretch from half to twice it."""
    blue = "#006BA2"
    calls = calls.loc[2:]
    fig, ax = plt.subplots(figsize=(7.5, 3.6))
    fig.subplots_adjust(left=0.11, right=0.95, bottom=0.15, top=0.76)
    ax.axvspan(chosen / 2, chosen * 2, color="#E9EDF0", linewidth=0)
    ax.plot(calls.index, calls.to_numpy() / 1e6, color=blue, linewidth=2)
    ax.axvline(chosen, color="0.1", linewidth=1)
    ax.annotate(f"{chosen:,.0f} UMIs: {calls.loc[int(chosen)] / 1e6:.2f}M calls", (chosen, 1),
                xycoords=("data", "axes fraction"), xytext=(4, -9), textcoords="offset points",
                fontsize=8, color="0.1")
    ticks = [t for t in (2, 5, 10, 20, 50, 100, 200, 500) if t <= calls.index[-1]]
    ax.set_xscale("log")
    ax.set_xticks(ticks, [str(t) for t in ticks])
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set(xlim=(2, calls.index[-1]), ylim=(0, calls.max() / 1e6 * 1.1),
           xlabel="UMI threshold", ylabel="Guide calls, millions")
    house_style(ax)
    headline(fig, title, subtitle)
    return fig


def plot_by_group(values, groups, bin_width=2, unit="", xlabel="", title="", subtitle=""):
    """One histogram row per group, each as % of its own members, with its median."""
    blue = "#006BA2"
    values, groups = np.asarray(values), np.asarray(groups)
    names = sorted(set(groups))
    gap, row_height = 0.3, 0.75
    height = 1.5 + (row_height + gap) * len(names)
    bottom, top = 0.55 / height, 1 - 0.95 / height
    axes_height = (height * (top - bottom) - gap * (len(names) - 1)) / len(names)
    fig, axes = plt.subplots(len(names), 1, figsize=(7.5, height), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.11, right=0.95, bottom=bottom, top=top, hspace=gap / axes_height)
    edges = bin_width * np.arange(values.max() // bin_width + 2)
    tallest = 0
    for ax, name in zip(axes, names):
        part = values[groups == name]
        heights, _, _ = ax.hist(part, bins=edges, weights=np.full(len(part), 100 / len(part)), color=blue, linewidth=0)
        tallest = max(tallest, heights.max())
        median = np.median(part)
        ax.axvline(median, color="0.1", linewidth=1)
        ax.annotate(f"median {median:,.0f}", (median, 1), xycoords=("data", "axes fraction"),
                    xytext=(4, -9), textcoords="offset points", fontsize=8, color="0.1")
        ax.set_title(f"{name} · {len(part):,} {unit}", loc="left", fontsize=9, color="0.3")
        house_style(ax)
    axes[0].set(xlim=(0, edges[-1]), ylim=(0, tallest * 1.3))
    axes[-1].set_xlabel(xlabel)
    fig.text(0.02, 0.5, "% of the row", rotation=90, va="center", fontsize=10)
    fig.text(0.11, 1 - 0.3 / height, title, fontsize=13, fontweight="bold", ha="left")
    fig.text(0.11, 1 - 0.52 / height, subtitle, fontsize=9.5, color="0.3", ha="left")
    return fig


def plot_replicates(per_replicate, pairs, title="", subtitle=""):
    """Each guide's UMIs in one replicate against another, log axes, one panel per pair; one dot per guide."""
    blue = "#006BA2"
    short = matplotlib.ticker.FuncFormatter(
        lambda v, _: f"{v / 1e6:,.0f}M" if v >= 1e6 else f"{v / 1e3:,.0f}k" if v >= 1e3 else f"{v:,.0f}"
    )
    top = 10 ** np.ceil(np.log10(per_replicate.to_numpy().max()))
    fig, axes = plt.subplots(1, len(pairs), figsize=(7.5, 4.4))
    fig.subplots_adjust(left=0.11, right=0.95, bottom=0.13, top=0.78, wspace=0.35)
    for ax, (a, b) in zip(np.atleast_1d(axes), pairs):
        x, y = per_replicate[a].to_numpy(), per_replicate[b].to_numpy()
        both = (x > 0) & (y > 0)
        ax.scatter(x[both], y[both], s=2, color=blue, alpha=0.1, linewidths=0, rasterized=True)
        r = np.corrcoef(np.log10(x[both]), np.log10(y[both]))[0, 1]
        ax.set_title(f"r = {r:.2f} (log UMIs)", loc="left", fontsize=9, color="0.3")
        ax.set(xscale="log", yscale="log", xlim=(1, top), ylim=(1, top), aspect="equal",
               xlabel=f"UMIs per guide, replicate {a}", ylabel=f"UMIs per guide, replicate {b}")
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_locator(matplotlib.ticker.LogLocator(base=100))
            axis.set_major_formatter(short)
            axis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.spines[["top", "right"]].set_visible(False)
    fig.text(0.11, 0.94, title, fontsize=13, fontweight="bold", ha="left")
    fig.text(0.11, 0.895, subtitle, fontsize=9.5, color="0.3", ha="left")
    return fig


def plot_one_channel(observed, expected, title="", subtitle=""):
    """Share of identical-guide groups with every cell in one channel, observed and expected from channel sizes."""
    blue, grey = "#006BA2", "#B7C6CF"
    fig, ax = plt.subplots(figsize=(7.5, 2.6))
    fig.subplots_adjust(left=0.31, right=0.93, bottom=0.2, top=0.66)
    values = [100 * expected, 100 * observed]
    ax.barh(["Expected from channel sizes", "Observed"], values, color=[grey, blue], height=0.6)
    for y, v in enumerate(values):
        ax.annotate(f"{v:.0f}%", (v, y), xytext=(4, 0), textcoords="offset points", va="center", fontsize=10)
    ax.set(xlim=(0, 100), xlabel="Groups with all their cells in one channel, %")
    ax.grid(axis="x", linewidth=0.5, color="#B7C6CF")
    ax.grid(axis="y", visible=False)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    headline(fig, title, subtitle, left=0.02, top=0.9)
    return fig


def plot_pairwise_qc(pairs, trt_cut, cntrl_cut, title="", subtitle=""):
    """Each pair's treated against control cells with a nonzero count of its gene, log scales, the cuts dashed."""
    fig, ax = plt.subplots(figsize=(7.5, 5.4))
    fig.subplots_adjust(left=0.13, right=0.95, bottom=0.11, top=0.78)
    for passed, colour, label, alpha in ((True, "#006BA2", "pass", 0.25), (False, "#A81829", "fail", 0.9)):
        sub = pairs[pairs["pass_qc"] == passed]
        ax.scatter(
            sub["n_nonzero_trt"], sub["n_nonzero_cntrl"], s=5, color=colour, alpha=alpha,
            linewidths=0, rasterized=True, clip_on=False, zorder=3, label=f"{label}: {len(sub):,} pairs",
        )
    for line in (ax.axvline(trt_cut), ax.axhline(cntrl_cut)):
        line.set(color="0.1", linewidth=1, linestyle=(0, (4, 2)))
    for set_scale in (ax.set_xscale, ax.set_yscale):
        set_scale("symlog", linthresh=1, linscale=0.3)
    ax.set_xlim(0, pairs["n_nonzero_trt"].max() * 1.5)
    ax.set_ylim(0, pairs["n_nonzero_cntrl"].max() * 1.5)
    count = matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}")
    ax.xaxis.set_major_formatter(count)
    ax.yaxis.set_major_formatter(count)
    ax.set(xlabel="Treated cells with a nonzero count", ylabel="Control cells with a nonzero count")
    ax.tick_params(labelsize=8)
    house_style(ax)
    ax.spines["left"].set_visible(True)
    legend = ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, frameon=False, fontsize=9,
                        markerscale=2.5, handletextpad=0.2, borderaxespad=0.3)
    for handle in legend.legend_handles:
        handle.set_alpha(1)
    headline(fig, title, subtitle, left=0.13)
    return fig


def plot_cells_per(cells, unit="guide", bin_width=2, cap=None, title="", subtitle=""):
    """Histogram of cells per guide or per element, with the median; values past `cap` share the last bar."""
    blue, grey, gridline = "#006BA2", "#758D99", "#B7C6CF"
    cells = np.asarray(cells)
    top = cap if cap is not None else cells.max()
    edges = bin_width * np.arange(top // bin_width + 2)
    fig, ax = plt.subplots(figsize=(7.5, 3.6))
    fig.subplots_adjust(left=0.11, right=0.95, bottom=0.15, top=0.76)
    heights, _, bars = ax.hist(
        np.minimum(cells, top), bins=edges, color=blue, linewidth=0
    )
    ax.set(xlim=(0, edges[-1]), ylim=(0, heights.max() * 1.2))
    ax.set(xlabel=f"Cells assigned to the {unit}", ylabel=f"{unit.capitalize()}s")
    if cap is not None and (over := int((cells >= cap).sum())):
        bars[-1].set_color(grey)
        ax.annotate(
            f"{over:,} at {cap:,}+", (edges[-1], heights[-1]), xytext=(0, 3),
            textcoords="offset points", ha="right", fontsize=8, color="0.3",
        )
    median = np.median(cells)
    ax.axvline(median, ymax=1 / 1.2 + 0.08, color="0.1", linewidth=1)
    ax.annotate(
        f"median {median:,.0f} cells", (median, 1), xycoords=("data", "axes fraction"),
        xytext=(4, -9), textcoords="offset points", fontsize=8, color="0.1",
    )
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.grid(axis="y", linewidth=0.5, color=gridline)
    ax.grid(axis="x", visible=False)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    fig.text(0.11, 0.93, title, fontsize=13, fontweight="bold", ha="left")
    fig.text(0.11, 0.875, subtitle, fontsize=9.5, color="0.3", ha="left")
    return fig


def pair_table(pairs, pair_type, elements, readout_genes):
    """Label element-gene pairs and add the gene's symbol and the element's distance to its TSS.

    `pairs` holds `grna_target` (an `elements` id) and `response_id` (a readout gene id).
    The distance runs from the element's midpoint to the TSS, in the gene's orientation:
    negative is upstream.
    """
    out = (
        pairs[["grna_target", "response_id"]]
        .join(elements[["start", "end", "genomic_element"]], on="grna_target")
        .join(readout_genes[["symbol", "gene_tss", "gene_strand"]], on="response_id")
    )
    out["distance_to_tss"] = np.where(out["gene_strand"] == "-", -1, 1) * (
        (out["start"] + out["end"]) // 2 - out["gene_tss"]
    )
    return (
        out.assign(pair_type=pair_type)
        .rename(columns={"symbol": "gene_symbol"})
        [["grna_target", "response_id", "gene_symbol", "pair_type", "genomic_element", "distance_to_tss"]]
        .reset_index(drop=True)
    )


def guide_cells(guide_type, guides, assigned):
    """Each guide of one type, with the positions of the cells it is assigned to."""
    calls = assigned.tocsr()
    rows = np.flatnonzero(guides["type"].astype(str).to_numpy() == guide_type)
    return {guides.index[i]: calls.indices[calls.indptr[i] : calls.indptr[i + 1]] for i in rows}
