"""RNA QC figures and the guide-threshold sweep of the day-object QC notebooks.

Moved verbatim from the notebooks' helper cells on 2026-12-07."""

import jscatter
import marimo as mo
import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from hipsc_ec.style import headline, house_style


def plot_knees(curves, cut=None, ylabel="UMIs per barcode", title="", subtitle=""):
    """Each channel's barcodes ranked by UMIs (left) and their geometric mean ± 1 SD (right).

    The mean is taken over log10 UMIs, only at ranks every channel reaches.
    """
    blue, gridline = "#006BA2", "#B7C6CF"
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(7.5, 3.8), sharey=True, gridspec_kw={"wspace": 0.14}
    )
    fig.subplots_adjust(left=0.11, right=0.95, bottom=0.14, top=0.74)

    grid = np.unique(np.geomspace(1, curves["rank"].max(), 200).round().astype(int))
    logs = []
    for _, channel in curves.groupby("measurement_set", observed=True):
        rank = channel["rank"].to_numpy(float)
        umis = channel["umis"].to_numpy(float)
        left.plot(rank, umis, color="0.55", linewidth=0.6, alpha=0.5)
        reach = grid <= rank.max()
        values = np.full(len(grid), np.nan)
        values[reach] = np.interp(np.log10(grid[reach]), np.log10(rank), np.log10(umis))
        logs.append(values)
    logs = np.vstack(logs)
    shared = ~np.isnan(logs).any(axis=0)
    mean = logs[:, shared].mean(axis=0)
    sd = logs[:, shared].std(axis=0, ddof=1)
    right.fill_between(
        grid[shared], 10 ** (mean - sd), 10 ** (mean + sd), color=blue, alpha=0.2, linewidth=0
    )
    right.plot(grid[shared], 10**mean, color=blue, linewidth=1.5)

    plain = matplotlib.ticker.FuncFormatter(lambda value, _: f"{value:,.0f}")
    for ax in (left, right):
        ax.set(xscale="log", yscale="log", xlabel="Barcode rank")
        ax.xaxis.set_major_locator(matplotlib.ticker.LogLocator(base=100))
        ax.xaxis.set_major_formatter(plain)
        ax.yaxis.set_major_formatter(plain)
        ax.minorticks_off()
        ax.grid(axis="y", linewidth=0.5, color=gridline)
        ax.grid(axis="x", visible=False)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
        if cut:
            ax.axhline(cut, color="0.1", linewidth=1, linestyle=(0, (3, 1)))
    left.set_ylabel(ylabel)
    left.set_title(f"{len(logs)} channels", loc="left", fontsize=9, color="0.3")
    right.set_title("Geometric mean ± 1 SD", loc="left", fontsize=9, color="0.3")
    if cut:
        right.annotate(
            f"cut: {cut:,.0f} UMIs",
            (grid[0], cut),
            xytext=(2, 3),
            textcoords="offset points",
            fontsize=8,
            color="0.1",
        )
    fig.text(0.11, 0.94, title, fontsize=13, fontweight="bold", ha="left")
    fig.text(0.11, 0.885, subtitle, fontsize=9.5, color="0.3", ha="left")
    return fig


def plot_share(share, mark=None, xlabel="", title="", subtitle=""):
    """Histogram of a per-cell share (0 to 1), with its median and an optional reference line."""
    blue, gridline = "#006BA2", "#B7C6CF"
    fig, ax = plt.subplots(figsize=(7.5, 3.6))
    fig.subplots_adjust(left=0.11, right=0.95, bottom=0.15, top=0.76)
    percent = 100 * np.asarray(share)
    heights, _, _ = ax.hist(percent, bins=np.arange(0, 101, 1), color=blue, linewidth=0)
    ax.set(xlim=(0, 100), ylim=(0, heights.max() * 1.2), xlabel=xlabel, ylabel="Cells")

    def label(x, text, side):
        ax.axvline(x, ymax=1 / 1.2 + 0.08, color="0.1", linewidth=1,
                   linestyle="-" if side > 0 else (0, (3, 1)))
        ax.annotate(text, (x, 1), xycoords=("data", "axes fraction"), xytext=(4 * side, -9),
                    textcoords="offset points", fontsize=8, color="0.1",
                    ha="left" if side > 0 else "right")

    median = np.median(percent)
    label(median, f"median {median:.0f}%", +1)
    if mark is not None:
        below = int((percent < 100 * mark).sum())
        label(100 * mark, f"{below:,} cells below {100 * mark:.0f}%", -1)

    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.grid(axis="y", linewidth=0.5, color=gridline)
    ax.grid(axis="x", visible=False)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    fig.text(0.11, 0.93, title, fontsize=13, fontweight="bold", ha="left")
    fig.text(0.11, 0.875, subtitle, fontsize=9.5, color="0.3", ha="left")
    return fig


def plot_share_by(share, groups, label="Batch", row_height=0.85, xlim=(0, 100), xlabel="", title="", subtitle=""):
    """One histogram row per group of a per-cell share (0 to 1), each as % of its own cells."""
    blue, gridline = "#006BA2", "#B7C6CF"
    groups = pd.Series(np.asarray(groups), index=share.index)
    names = sorted(groups.unique(), key=str)
    gap = 0.3  # inches between rows, room for each row's title
    height = 1.5 + (row_height + gap) * len(names)
    bottom, top = 0.55 / height, 1 - 0.95 / height
    axes_height = (height * (top - bottom) - gap * (len(names) - 1)) / len(names)
    fig, axes = plt.subplots(len(names), 1, figsize=(7.5, height), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.11, right=0.95, bottom=bottom, top=top, hspace=gap / axes_height)
    bins = np.arange(xlim[0], xlim[1] + 1, 1)
    tallest = 0
    for ax, name in zip(axes, names):
        percent = 100 * share[groups == name].to_numpy()
        heights, _, _ = ax.hist(
            percent, bins=bins, weights=np.full(len(percent), 100 / len(percent)),
            color=blue, linewidth=0,
        )
        tallest = max(tallest, heights.max())
        median = np.median(percent)
        ax.axvline(median, color="0.1", linewidth=1)
        ax.annotate(
            f"median {median:.0f}%", (median, 1), xycoords=("data", "axes fraction"),
            xytext=(4, -9), textcoords="offset points", fontsize=8, color="0.1",
        )
        ax.set_title(f"{label} {name} · {len(percent):,} cells".strip(), loc="left", fontsize=9, color="0.3")
        ax.grid(axis="y", linewidth=0.5, color=gridline)
        ax.grid(axis="x", visible=False)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axes[0].set(xlim=xlim, ylim=(0, tallest * 1.3))
    axes[-1].set_xlabel(xlabel)
    fig.text(0.02, 0.5, "Cells, % of the row's cells", rotation=90, va="center", fontsize=10)
    fig.text(0.11, 1 - 0.3 / height, title, fontsize=13, fontweight="bold", ha="left")
    fig.text(0.11, 1 - 0.52 / height, subtitle, fontsize=9.5, color="0.3", ha="left")
    return fig


def plot_hist_median(values, bins=50, xlabel="", title="", subtitle=""):
    """Histogram of a per-cell value, in cells, with its median."""
    values = np.asarray(values, dtype=float)
    fig, ax = plt.subplots(figsize=(7.5, 3.6))
    fig.subplots_adjust(left=0.11, right=0.95, bottom=0.15, top=0.76)
    ax.hist(values, bins=bins, color="#006BA2", linewidth=0)
    median = np.median(values)
    ax.axvline(median, color="0.1", linewidth=1)
    ax.annotate(f"median {median:.2f}%", (median, 1), xycoords=("data", "axes fraction"), xytext=(4, -9),
                textcoords="offset points", fontsize=8, color="0.1")
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.set(xlabel=xlabel, ylabel="Cells")
    ax.tick_params(labelsize=8)
    house_style(ax)
    headline(fig, title, subtitle)
    return fig


def plot_upm_box(upm, readout, title="", subtitle=""):
    """Mean UPM plus 1 of the readout genes and of all other genes, as box plots on a log scale."""
    readout = np.asarray(readout, dtype=bool)
    upm = np.asarray(upm, dtype=float)
    groups = {"Readout genes": upm[readout], "Other genes": upm[~readout]}
    fig, ax = plt.subplots(figsize=(7.5, 3.8))
    fig.subplots_adjust(left=0.11, right=0.95, bottom=0.15, top=0.76)
    ax.boxplot(
        [values + 1 for values in groups.values()],
        tick_labels=[f"{name}\n{len(values):,} genes" for name, values in groups.items()],
        widths=0.5,
        patch_artist=True,
        boxprops=dict(facecolor="#98DAFF", edgecolor="#006BA2"),
        whiskerprops=dict(color="#006BA2"),
        capprops=dict(color="#006BA2"),
        medianprops=dict(color="#A81829", linewidth=2),
        flierprops=dict(marker=".", markersize=2, markerfacecolor="#006BA2", markeredgewidth=0, alpha=0.3),
    )
    ax.set_yscale("log")
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,g}"))
    ax.set(ylabel="Mean UPM + 1")
    ax.tick_params(axis="x", length=0)
    ax.tick_params(labelsize=8)
    house_style(ax)
    headline(fig, title, subtitle)
    return fig


def plot_marker_strip(upm, classes, order, title="", subtitle="", seed=0):
    """Each gene's mean UPM by class, spread sideways, on a log scale, with the class median."""
    rng = np.random.default_rng(seed)
    upm, classes = np.asarray(upm, dtype=float), np.asarray(classes)
    fig, ax = plt.subplots(figsize=(7.5, 3.8))
    fig.subplots_adjust(left=0.11, right=0.95, bottom=0.15, top=0.76)
    for i, name in enumerate(order):
        values = upm[classes == name]
        shown = values[values > 0]
        ax.scatter(i + rng.uniform(-0.2, 0.2, len(shown)), shown, s=16, color="#006BA2", alpha=0.8, linewidths=0)
        median = np.median(values)
        if median > 0:
            ax.hlines(median, i - 0.3, i + 0.3, color="#A81829", linewidth=2)
            ax.annotate(f"{median:,.1f}", (i + 0.32, median), va="center", fontsize=8, color="#A81829")
    ax.set_xticks(range(len(order)), [f"{name}\n{int((classes == name).sum())} genes" for name in order])
    ax.set_yscale("log")
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,g}"))
    ax.set(xlim=(-0.6, len(order) - 0.4), ylabel="Mean UPM")
    ax.tick_params(axis="x", length=0)
    ax.tick_params(labelsize=8)
    house_style(ax)
    headline(fig, title, subtitle)
    return fig


def threshold_scatter(data, x, y, x_cut=None, y_cut=None, xlabel="", ylabel="", scale="linear", tooltip=("x", "y"),
                      line=None, title="", subtitle="", caption=""):
    """An interactive jscatter plot of two columns of `data` under a headline: lines at the cuts given, and a red line
    through the (x, y) vertices of `line`."""
    scatter = jscatter.Scatter(x=x, y=y, data=data, x_scale=scale, y_scale=scale, height=420)
    scatter.color(default="#006BA2")
    scatter.axes(True, grid=True, labels=[xlabel, ylabel])
    annotations = [jscatter.VLine(x_cut, line_color="#1A1A1A")] if x_cut is not None else []
    if y_cut is not None:
        annotations.append(jscatter.HLine(y_cut, line_color="#1A1A1A"))
    if line is not None:
        annotations.append(jscatter.Line(list(line), line_color="#A81829", line_width=2))
    if annotations:
        scatter.annotations(annotations)
    scatter.tooltip(True, properties=list(tooltip))
    return mo.vstack(
        [
            mo.md(f"**{title}**<br><span style='color:#595959'>{subtitle}</span>"),
            mo.ui.anywidget(scatter.widget),
            mo.md(caption),
        ]
    )


def plot_counts(counts, cap=20, xlabel="", title="", subtitle=""):
    """Bar per whole-number value, as % of cells; values above `cap` share one last bar."""
    blue, gridline = "#006BA2", "#B7C6CF"
    counts = np.asarray(counts)
    values = np.arange(counts.min(), cap + 2)
    tally = np.bincount(np.minimum(counts, cap + 1), minlength=cap + 2)[values]
    percent = 100 * tally / len(counts)
    fig, ax = plt.subplots(figsize=(7.5, 3.6))
    fig.subplots_adjust(left=0.11, right=0.95, bottom=0.15, top=0.76)
    ax.bar(values, percent, width=0.8, color=blue, linewidth=0)
    ax.set_xticks(values, [str(v) for v in values[:-1]] + [f"{cap + 1}+"])
    ax.set(xlim=(values[0] - 0.6, values[-1] + 0.6), xlabel=xlabel, ylabel="Cells, %")
    ax.grid(axis="y", linewidth=0.5, color=gridline)
    ax.grid(axis="x", visible=False)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", length=0, labelsize=8)
    fig.text(0.11, 0.93, title, fontsize=13, fontweight="bold", ha="left")
    fig.text(0.11, 0.875, subtitle, fontsize=9.5, color="0.3", ha="left")
    return fig


def guides_at(counts, threshold):
    """Guides per cell with at least `threshold` UMIs, from a cells × guides CSR matrix."""
    above = np.concatenate([[0], np.cumsum(counts.data >= threshold)])
    return np.diff(above[counts.indptr])


def plot_sweep(sweep, chosen=None, title="", subtitle=""):
    """Cells keeping a guide (left) and guides per cell (right) against the threshold, a line per replicate."""
    colours = ["#006BA2", "#AA7C00", "#3EBCD2", "#A81829"]
    gridline = "#B7C6CF"
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.5, 3.8), gridspec_kw={"wspace": 0.35})
    fig.subplots_adjust(left=0.09, right=0.88, bottom=0.14, top=0.68)
    panels = ((left, "with_guide", 100, "Cells with ≥ 1 guide, %"), (right, "moi", 1, "Guides per cell, mean"))
    for (name, rows), colour in zip(sweep.groupby("replicate", observed=True), colours):
        for ax, column, scale, _ in panels:
            ax.plot(rows["threshold"], scale * rows[column], color=colour, linewidth=1.5,
                    label=f"Replicate {name}")
        right.annotate(
            f"Rep {name}", (rows["threshold"].iloc[-1], rows["moi"].iloc[-1]),
            xytext=(4, 0), textcoords="offset points", va="center", fontsize=8, color=colour,
        )
    fig.legend(*left.get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(0.08, 0.86),
               ncol=4, frameon=False, fontsize=8.5, handlelength=1.5)
    for ax, _, _, label in panels:
        ax.set_title(label, loc="left", fontsize=9, color="0.3")
        ax.set_xlabel("Guide UMI threshold")
        ax.grid(axis="y", linewidth=0.5, color=gridline)
        ax.grid(axis="x", visible=False)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
        if chosen is not None:
            ax.axvline(chosen, color="0.1", linewidth=1, linestyle=(0, (3, 1)))
    fig.text(0.09, 0.94, title, fontsize=13, fontweight="bold", ha="left")
    fig.text(0.09, 0.885, subtitle, fontsize=9.5, color="0.3", ha="left")
    return fig
