"""Which elements' guides are under-represented by day 2 and day 4, beyond chance.

Reads the tables `build_counts.py` writes and fits, with edgePython (a port of
edgeR), a quasi-likelihood negative-binomial GLM per element:

    cells with the element's guides ~ replicate + day

over the 12 replicate × day samples. Each sample's library size is its
non-targeting guide calls (normalisation factors 1), so a log fold change is
relative to guides that target nothing, and the general loss of guides per
cell between days drops out. Day 2 and day 4 are each tested against day 0,
and Benjamini-Hochberg runs over all elements.

Two tests per contrast: TREAT (``PValue``, ``FDR``), of H0 |log2 FC| <= ``LFC``
(1.2-fold), the main one; and the plain test of H0 log2 FC = 0
(``PValue_vs0``, ``FDR_vs0``). The plain test is not calibrated on day 4:
safe-targeting guides drift about +0.07 log2 against non-targeting ones by
then, in every replicate, and a shift that small already makes the null
significant. TREAT is calibrated on both days.

Calibration: each of the `build_counts.N_PARTITIONS` partitions of
safe-targeting guides into pseudo-elements is fitted alongside the real
elements, and its p-values are kept. Safe-targeting guides cut the genome
where nothing is expected to change, and are not used to normalise, so their
p-values should be uniform.

Writes to ``results/2026-12-04_guide_depletion/``:

- ``depletion_day2.tsv``, ``depletion_day4.tsv``: every element, its log fold
  change and both tests' p-values and FDRs;
- ``calibration.tsv``: every safe-targeting pseudo-element's p-values, both
  tests.

Usage::

    pixi run python test_depletion.py
"""

from __future__ import annotations

from pathlib import Path

import edgepython as ep
import numpy as np
import pandas as pd
from scipy import stats

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "results" / "2026-12-04_guide_depletion"
CONTRASTS = {"day2": "day[T.2]", "day4": "day[T.4]"}
FDR = 0.05
LFC = float(np.log2(1.2))  # TREAT's minimum effect


def fit(counts: pd.DataFrame, samples: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """TREAT and plain QL F-tests of day 2 and day 4 against day 0, one row per feature, in input order."""
    design = ep.model_matrix("~ replicate + day", samples)
    columns = ["Intercept", "replicate[T.2]", "replicate[T.3]", "replicate[T.4]", "day[T.2]", "day[T.4]"]
    if design.shape[1] != len(columns):
        raise SystemExit(f"design has {design.shape[1]} columns, expected {columns}")
    y = ep.make_dgelist(
        counts[samples["sample"]].to_numpy(),
        lib_size=samples["nt_calls"].to_numpy(),
        genes=counts[["element"]].reset_index(drop=True),
    )
    y = ep.estimate_disp(y, design)
    glm = ep.glm_ql_fit(y, design)
    out = {}
    for name, column in CONTRASTS.items():
        coef = columns.index(column)
        treat = ep.top_tags(ep.glm_ql_ftest(glm, coef=coef, lfc=LFC), n=np.inf, sort_by="none")["table"]
        plain = ep.top_tags(ep.glm_ql_ftest(glm, coef=coef), n=np.inf, sort_by="none")["table"]
        table = treat.set_index("element")[["logFC", "logCPM", "PValue", "FDR"]].join(
            plain.set_index("element")[["F", "PValue", "FDR"]].rename(
                columns={"F": "F_vs0", "PValue": "PValue_vs0", "FDR": "FDR_vs0"}
            )
        )
        out[name] = table.loc[counts["element"]]
    return out


def main() -> None:
    samples = pd.read_csv(OUT / "samples.tsv", sep="\t", dtype={"replicate": str, "day": str})
    elements = pd.read_csv(OUT / "element_counts.tsv", sep="\t")
    safe = pd.read_csv(OUT / "safe_targeting_counts.tsv", sep="\t")

    results = fit(elements, samples)
    annotation = elements.set_index("element").drop(columns=samples["sample"])
    for name, table in results.items():
        table = annotation.join(table).sort_values("PValue")
        table.to_csv(OUT / f"depletion_{name}.tsv", sep="\t")
        hits = table[table["FDR"] < FDR]
        print(
            f"{name} vs day 0, TREAT at 1.2-fold: {len(hits):,} of {len(table):,} elements at FDR < {FDR}: "
            f"{int((hits['logFC'] < 0).sum()):,} depleted, {int((hits['logFC'] > 0).sum()):,} enriched; by type:"
        )
        print(hits.assign(direction=np.where(hits["logFC"] < 0, "depleted", "enriched"))
              .groupby(["type", "direction"]).size().unstack(fill_value=0).to_string())

    rows = []
    for partition, pseudo in safe.groupby("partition"):
        both = pd.concat([elements, pseudo], ignore_index=True)
        tested = fit(both, samples)
        for name, table in tested.items():
            t = table.loc[pseudo["element"]]
            rows.append(pd.DataFrame({
                "partition": partition, "contrast": name, "element": pseudo["element"].to_numpy(),
                "logFC": t["logFC"].to_numpy(), "PValue": t["PValue"].to_numpy(), "PValue_vs0": t["PValue_vs0"].to_numpy(),
            }))
    calibration = pd.concat(rows, ignore_index=True)
    calibration.to_csv(OUT / "calibration.tsv", sep="\t", index=False)

    print(f"\ncalibration: {calibration['element'].nunique():,} safe-targeting pseudo-elements in "
          f"{calibration['partition'].nunique()} partitions")
    for (name, c), test in ((g, t) for g in calibration.groupby("contrast") for t in ("PValue", "PValue_vs0")):
        p = c[test].to_numpy()
        ks = stats.kstest(p, "uniform")
        label = "TREAT 1.2-fold" if test == "PValue" else "plain, vs 0"
        print(f"  {name}, {label}: p < 0.05 in {np.mean(p < 0.05):.1%} (at most 5%), p < 0.01 in {np.mean(p < 0.01):.1%} "
              f"(at most 1%), min p {p.min():.1e}; KS against uniform D = {ks.statistic:.3f}")
    print("  median log2 FC of the pseudo-elements:", calibration.groupby("contrast")["logFC"].median().round(3).to_dict())


if __name__ == "__main__":
    main()
