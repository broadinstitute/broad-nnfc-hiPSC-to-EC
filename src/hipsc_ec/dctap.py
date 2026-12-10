"""DC-TAP's direct/indirect model (EngreitzLab/CRISPR_indirect_effects), with a pair-specific indirect rate.

Moved from day0_pysceptre.py's direct_indirect and direct_indirect_pair cells on 2026-12-09, so the days share it.
`links` is pysceptre's long_range.links (cis pairs, `link` = a negative-effect hit), `background` its trans tests."""

import numpy as np
import pandas as pd
from scipy import optimize, stats


def called(d, cutoff):
    """A call at `cutoff`: p <= cutoff with a negative effect. A NaN p (screened out) is tested, not called."""
    return ((d["p_value"] <= cutoff) & (d["log_2_fold_change"] < 0)).to_numpy()


def distal_elements(discovery_table, links):
    """The elements the rates come from: those in `links` that are neither a promoter nor a labelled enhancer."""
    types = discovery_table.loc[
        discovery_table["grna_target"].isin(links["grna_target"]), ["grna_target", "genomic_element"]
    ].drop_duplicates()
    assert not types["grna_target"].duplicated().any(), "an element with more than one genomic_element"
    assert set(types["grna_target"]) == set(links["grna_target"])
    return set(types.loc[~types["genomic_element"].isin(["promoter", "enhancer"]), "grna_target"])


def fit_direct_rate(links, trans, distal, cutoff, bin_width=50_000, max_distance=1_000_000):
    """The indirect rate (the share of `trans` tests called at `cutoff`), the distal pairs' cis rates in bins of
    distance to the TSS, and the power law through the bins whose direct rate (cis minus indirect) is above 0.

    Returns the bins, with each bin's expected indirect and fitted direct links, and the fit
    {a, b, indirect_rate, cutoff}: direct rate = a × distance^b."""
    indirect = float(called(trans, cutoff).mean())
    cis = links[links["grna_target"].isin(distal)]
    d = cis["distance"].abs()
    edges = np.arange(0, max_distance + 1, bin_width)
    bin_ = pd.cut(
        d, edges, include_lowest=True, labels=[f"{a / 1e3:g} to {b / 1e3:g} kb" for a, b in zip(edges[:-1], edges[1:])]
    )
    assert bin_.notna().all(), f"a distal pair beyond {max_distance / 1e6:g} Mb"
    rows = cis.groupby(bin_, observed=False)
    bins = pd.DataFrame(
        {"pairs": rows.size(), "links": rows["link"].sum(), "mean_distance": d.groupby(bin_, observed=False).mean()}
    )
    bins["direct_rate"] = (bins["links"] / bins["pairs"] - indirect).clip(lower=0)
    fitted = bins["direct_rate"] > 0
    b, log_a = np.polyfit(np.log(bins.loc[fitted, "mean_distance"]), np.log(bins.loc[fitted, "direct_rate"]), 1)
    fit = {"a": float(np.exp(log_a)), "b": float(b), "indirect_rate": indirect, "cutoff": float(cutoff)}
    bins["indirect_expected"] = bins["pairs"] * indirect
    bins["direct_fitted"] = pd.Series(direct_rate(d, fit), index=cis.index).groupby(bin_, observed=False).sum()
    return bins, fit


def direct_rate(distance, fit):
    """The fitted direct rate at each distance to the TSS, capped at 1."""
    return np.minimum(fit["a"] * np.abs(np.asarray(distance, dtype=float)) ** fit["b"], 1)


def p_direct(distance, fit, indirect_rate=None):
    """The probability that an effect at each distance is direct: direct / (direct + indirect). The indirect rate
    is the screen's unless one is given, a number or one per distance."""
    direct = direct_rate(distance, fit)
    return direct / (direct + (fit["indirect_rate"] if indirect_rate is None else indirect_rate))


def shrunk_rates(background, called_mask, by):
    """Each group's trans tests and calls (`by`: a column of `background`), its rate shrunk to a beta prior fitted
    by maximum likelihood, and that rate over the prior's mean: 1 for a group like the rest.

    Returns the per-group table (tests, calls, rate, factor) and the prior {prior_mean, prior_size}."""
    t = pd.DataFrame({"by": background[by].to_numpy(), "called": called_mask}).groupby("by")["called"].agg(
        tests="size", calls="sum"
    )

    def nll(theta):
        mean, size = 1 / (1 + np.exp(-theta[0])), np.exp(theta[1])
        return -stats.betabinom.logpmf(t["calls"], t["tests"], mean * size, (1 - mean) * size).sum()

    start = np.log(t["calls"].sum() / (t["tests"].sum() - t["calls"].sum()))
    result = optimize.minimize(nll, [start, np.log(100.0)], bounds=[(-12, 0), (0, np.log(1e7))])
    assert result.success, result.message
    mean, size = 1 / (1 + np.exp(-result.x[0])), np.exp(result.x[1])
    t["rate"] = (t["calls"] + mean * size) / (t["tests"] + size)
    t["factor"] = t["rate"] / mean
    return t, {"prior_mean": float(mean), "prior_size": float(size)}


def pair_probabilities(pairs, fit, gene_rates, element_rates):
    """For each pair (grna_target, response_id, distance_to_tss): DC-TAP's p_direct, the pair's indirect rate (the
    screen's × its gene's and its element's factor; 1 where they have no trans test) and p_direct_pair."""
    distance = pairs["distance_to_tss"].to_numpy(dtype=float)
    gene_factor = pairs["response_id"].map(gene_rates["factor"]).fillna(1).to_numpy()
    element_factor = pairs["grna_target"].map(element_rates["factor"]).fillna(1).to_numpy()
    indirect_pair = np.minimum(fit["indirect_rate"] * gene_factor * element_factor, 1)
    out = pairs[["grna_target", "response_id"]].assign(
        p_direct=p_direct(distance, fit),
        indirect_rate_pair=indirect_pair,
        p_direct_pair=p_direct(distance, fit, indirect_pair),
    )
    assert out[["p_direct", "indirect_rate_pair", "p_direct_pair"]].notna().all().all()
    return out
