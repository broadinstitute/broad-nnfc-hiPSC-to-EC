"""Write the sidecar JSON for the per-day discovery tables.

Run from this folder, after the three notebooks have been exported:

    pixi run python write_sidecar.py

The filter values are read from each notebook's source, not repeated here.
"""

import ast
import datetime
import hashlib
import importlib.metadata
import json
import pathlib
import sys

import anndata
import h5py
import pandas as pd
import pysceptre

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RESULTS = ROOT / "results" / "2026-12-04_pysceptre"
INPUTS = ROOT / "results" / "2026-12-04_day_objects_qc"
DAYS = [int(d) for d in sys.argv[1:]] or [0, 2, 4]
PACKAGES = ["pysceptre", "ihw-py", "marimo", "numpy", "scipy", "pandas", "anndata", "mudata"]

# the notebook's constant -> its name in the sidecar
CONSTANTS = {
    "N_NONZERO_TRT": "n_nonzero_trt",
    "N_NONZERO_CNTRL": "n_nonzero_cntrl",
    "MAX_DISTANCE": "max_distance_to_tss",
    "SIDE": "side",
    "SEED": "seed",
    "FDR": "fdr",
    "IHW_STRATA": "ihw_strata",
    "EFFECT_SIZES": "power_effect_sizes",
    "FOLD_CHANGE_SD": "power_fold_change_sd",
    "MIN_POWER": "min_power",
    "FDR_ELEMENTS": "fdr_genomic_elements",
    "MIN_GENE_UMI": "min_gene_mean_umi",
}
# settings passed as a keyword: (the function called, the keyword) -> its name in the sidecar
KEYWORDS = {
    ("run_discovery_analysis", "moi"): "moi",
}
# widgets whose value= is a setting: the variable the notebook assigns it to -> its name in the sidecar
WIDGETS = {
    "guide_threshold": "guide_umi_threshold",
}


def notebook_settings(path):
    """The literal value of each setting, each assigned exactly once in the notebook."""
    found = {}

    def add(name, node):
        assert name not in found, f"{path.name}: {name} is set twice"
        found[name] = ast.literal_eval(node)

    for node in ast.walk(ast.parse(path.read_text())):
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            target = node.targets[0]
            if not isinstance(target, ast.Tuple):
                pairs = [(target, node.value)]
            elif isinstance(node.value, ast.Tuple):
                pairs = zip(target.elts, node.value.elts, strict=True)
            else:  # unpacked from a call: no literal, so a setting set this way fails in literal_eval
                pairs = [(name, node.value) for name in target.elts]
            for name, value in pairs:
                if isinstance(name, ast.Name) and name.id in CONSTANTS:
                    add(CONSTANTS[name.id], value)
                elif isinstance(name, ast.Name) and name.id in WIDGETS and isinstance(value, ast.Call):
                    add(WIDGETS[name.id], next(k.value for k in value.keywords if k.arg == "value"))
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
            for keyword in node.keywords:
                if (node.func.attr, keyword.arg) in KEYWORDS:
                    add(KEYWORDS[node.func.attr, keyword.arg], keyword.value)
    missing = (set(CONSTANTS.values()) | set(KEYWORDS.values()) | set(WIDGETS.values())) - found.keys()
    assert not missing, f"{path.name}: no {sorted(missing)}"
    return found


def md5(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def counts(table, q_column, fdr):
    """Hits at fdr for one correction, split by direction, and those on distal elements."""
    hit = table[q_column] < fdr
    negative = table["fold_change"] < 1
    distal = table["genomic_element"].eq("distal element")
    return {
        "hits": int(hit.sum()),
        "hits_negative_effect": int((hit & negative).sum()),
        "hits_positive_effect": int((hit & ~negative).sum()),
        "distal_positives": int((hit & distal).sum()),
        "distal_positives_negative_effect": int((hit & distal & negative).sum()),
        "distal_positives_positive_effect": int((hit & distal & ~negative).sum()),
        "hits_by_genomic_element": {k: int(v) for k, v in table.loc[hit, "genomic_element"].value_counts().items()},
    }


def day_entry(day):
    notebook = HERE / f"day{day}_pysceptre.py"
    settings = notebook_settings(notebook)
    fdr, min_power = settings["fdr"], settings["min_power"]

    path = RESULTS / f"day{day}_discovery_with_power.tsv"
    table = pd.read_csv(path, sep="\t")
    assert table["in_fdr"].dtype == bool, "in_fdr has missing values"
    in_fdr = table["in_fdr"]
    assert table.loc[in_fdr, "power_15pct"].notna().all() and table.loc[~in_fdr, "q_value"].isna().all()
    element_ok = table["genomic_element"].isin(settings["fdr_genomic_elements"])
    expressed = table["gene_mean_umi"] >= settings["min_gene_mean_umi"]
    assert (in_fdr == (element_ok & expressed)).all(), "in_fdr does not follow the notebook's filters"
    bedpe = RESULTS / f"day{day}_ihw_links.bedpe"
    n_links = sum(1 for _ in open(bedpe))
    assert n_links == int((table["ihw5_q_value"] < fdr).sum()), "the BEDPE does not hold the IHW hits"
    with h5py.File(INPUTS / f"day{day}_pass_qc.h5mu", "r") as handle:
        n_cells = len(anndata.io.read_elem(handle["obs"]))

    bh = counts(table, "q_value", fdr)
    powered = in_fdr & (table["power_15pct"] >= min_power)
    bh["true_negatives"] = int((powered & ~(table["q_value"] < fdr)).sum())
    return {
        "file": path.name,
        "md5": md5(path),
        "notebook": notebook.name,
        "notebook_md5": md5(notebook),
        "input": str((INPUTS / f"day{day}_pass_qc.h5mu").relative_to(ROOT)),
        "filters": settings,
        "cells": n_cells,
        "pairs_tested": len(table),
        "pairs_in_fdr": int(in_fdr.sum()),
        "pairs_not_in_fdr": int((~in_fdr).sum()),
        "pairs_not_in_fdr_genomic_element": int((~element_ok).sum()),
        "pairs_not_in_fdr_gene_below_min_umi": int((element_ok & ~expressed).sum()),
        "bh_nominal_p_cutoff": float(
            pysceptre.analytical_power.bh_nominal_cutoff(table.loc[in_fdr, "p_value"].to_numpy(), fdr)
        ),
        "pairs_powered_15pct": int(powered.sum()),
        "benjamini_hochberg": bh,
        **{f"ihw_{n}_strata": counts(table, f"ihw{n}_q_value", fdr) for n in settings["ihw_strata"]},
        "ihw_links_bedpe": {"file": bedpe.name, "md5": md5(bedpe), "links": n_links},
    }


ihw_url = json.loads(importlib.metadata.distribution("ihw-py").read_text("direct_url.json"))
sidecar = {
    "description": "pysceptre discovery on the hiPSC-to-EC day objects, one table per day, with power",
    "generated": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
    "tools": {
        "python": sys.version.split()[0],
        **{name: importlib.metadata.version(name) for name in PACKAGES},
        "ihw-py_commit": ihw_url["vcs_info"]["commit_id"],
    },
    "definitions": {
        "in_fdr": "in the multiple-testing correction: a pair whose genomic_element is in fdr_genomic_elements and whose gene has at least min_gene_mean_umi mean UMIs per cell (gene_mean_umi, over all cells)",
        "hit": "q_value < fdr; bh_hit in the tables is the Benjamini-Hochberg one",
        "true_negative": "in_fdr, not a Benjamini-Hochberg hit, power_15pct >= min_power",
        "distal_positive": 'a hit whose genomic_element is "distal element"; exon and intron elements never count',
        "negative_effect": "fold_change < 1",
        "power": "one-sided (negative effect), at half of the Benjamini-Hochberg nominal p cutoff",
        "ihw_covariate": "absolute distance to the TSS",
        "p_direct": "DC-TAP's probability that an effect at the pair's distance to the TSS is direct, from a power law fitted to the day's distal elements; 1 - p_direct is indirect",
        "p_direct_pair": "as p_direct, with the indirect rate scaled by the gene's and the element's trans-call rates (beta-binomial shrinkage), indirect_rate_pair",
        "trans_tests_calls": "gene_trans_tests/calls and element_trans_tests/calls: the pair's gene's, or element's, trans tests (elements against genes on other chromosomes) and those called at DC-TAP's cutoff with a negative effect; missing when there is no trans test",
        "ihw_links_bedpe": "the IHW hits (ihw5_q_value < fdr) as element-to-TSS BEDPE for IGV, no header: element, gene TSS (one base), gene symbol, -log10 ihw5_q_value, strands '.', colour 219,68,75 for a negative effect and 0,107,162 for a positive one",
    },
    "days": {f"day{day}": day_entry(day) for day in DAYS},
}

out = RESULTS / "discovery_with_power.json"
out.write_text(json.dumps(sidecar, indent=4) + "\n")
print(f"wrote {out}")
