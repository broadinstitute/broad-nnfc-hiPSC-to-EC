"""Pipeline (kb) against Cell Ranger, all 110 channels, in one figure.

Reads ``per_channel.tsv`` from `compare_all_channels.py` and publishes
``figures/pipeline_vs_cellranger`` (PDF, numbers, caption) with the
`cau.qc` house style. One point per channel, grouped by sequencing batch:

- (a) total gene UMIs, pipeline over Cell Ranger, over Cell Ranger's cells;
- (b) the same for guide UMIs;
- (c) per-cell Pearson r of log10(1 + UMIs), gene and guide.

Usage::

    pixi run --manifest-path ~/GitHub/crispr-analysis-utils/pyproject.toml -e dev \
        python summary_figure.py [--png PATH]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from crispr_analysis_utils import qc

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_all_channels import OUT, SAMPLES, channels  # noqa: E402


def table() -> pd.DataFrame:
    d = pd.read_csv(OUT / "per_channel.tsv", sep="\t")
    meta = pd.read_csv(SAMPLES, sep="\t")[["entity:endothelial_id", "batch"]].drop_duplicates()
    t = channels().merge(meta, on="entity:endothelial_id")[["measurement_sets", "batch"]]
    d = d.merge(t, left_on="measurement_set", right_on="measurement_sets").drop(columns="measurement_sets")
    d["batch"] = d["batch"].astype(int)
    return d


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--png", type=Path)
    args = parser.parse_args(argv)

    d = table()
    plt = qc.style()
    figure, axes = plt.subplots(1, 3, figsize=(7.2, 2.8), sharey=True, gridspec_kw={"wspace": 0.16})
    figure.subplots_adjust(left=0.09, right=0.98, bottom=0.18, top=0.86)
    batches = sorted(d["batch"].unique())
    rng = np.random.default_rng(0)
    jitter = rng.uniform(-0.18, 0.18, len(d))
    y = d["batch"].map({b: i for i, b in enumerate(batches)}).to_numpy() + jitter

    panels = (
        (axes[0], [("rna_total_ratio", qc.KEPT)], "gene UMI ratio", 1.0),
        (axes[1], [("guide_total_ratio", qc.KEPT)], "guide UMI ratio", 1.0),
        (axes[2], [("rna_cell_r", qc.OKABE_ITO[4]), ("guide_cell_r", qc.OKABE_ITO[0])], "per-cell r", None),
    )
    for axis, series, label, ref in panels:
        for column, colour in series:
            axis.scatter(d[column], y, s=10, color=colour, alpha=0.8, linewidths=0,
                         label=column.split("_")[0].replace("rna", "gene"))
        if ref is not None:
            axis.axvline(ref, color="0.3", linewidth=0.8, linestyle="--")
        axis.set_xlabel(label)
        axis.grid(axis="y", visible=False)
    axes[2].legend(frameon=False, fontsize=8, ncol=2, loc="lower right", bbox_to_anchor=(1.0, 1.0), handletextpad=0.1)
    axes[0].set_yticks(range(len(batches)), [f"batch {b}" for b in batches])
    for letter, axis in zip("abc", axes, strict=True):
        axis.text(-0.02 if letter != "a" else -0.3, 1.04, letter, transform=axis.transAxes,
                  fontweight="bold", fontsize=11, va="bottom")

    numbers = d[["measurement_set", "sample", "day", "batch", "cr_cells", "rna_total_ratio",
                 "guide_total_ratio", "rna_cell_r", "guide_cell_r", "rna_feature_r", "guide_feature_r"]]
    med = d[["rna_total_ratio", "guide_total_ratio", "rna_cell_r", "guide_cell_r"]].median()
    by_batch = d.groupby("batch")["rna_total_ratio"].median()
    caption = (
        f"The IGVF CRISPR pipeline's kb counts against Cell Ranger, one point per channel"
        f" ({len(d)} channels), over Cell Ranger's cells, all of which kb holds. "
        f"(a) Gene UMIs: the pipeline gives {med['rna_total_ratio']:.2f} times Cell Ranger's"
        f" (median; range {d['rna_total_ratio'].min():.2f}-{d['rna_total_ratio'].max():.2f}),"
        f" {by_batch.loc[4]:.2f} in batch 4 against {by_batch.drop(4).min():.2f}-{by_batch.drop(4).max():.2f}"
        f" in the others. (b) Guide UMIs: {med['guide_total_ratio']:.2f} times"
        f" (range {d['guide_total_ratio'].min():.2f}-{d['guide_total_ratio'].max():.2f})."
        f" (c) Per-cell Pearson r of log10(1 + UMIs) between the two: median"
        f" {med['rna_cell_r']:.3f} for genes, {med['guide_cell_r']:.3f} for guides."
        " Ratios are the pipeline's total UMIs over Cell Ranger's. Dashed lines mark equal counts."
    )
    qc.publish(OUT / "figures" / "pipeline_vs_cellranger", figure, numbers, caption)
    if args.png:
        figure.savefig(args.png, dpi=150)
    print(caption)
    return 0


if __name__ == "__main__":
    sys.exit(main())
