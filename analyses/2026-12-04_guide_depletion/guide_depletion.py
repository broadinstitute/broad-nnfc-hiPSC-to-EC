import marimo

__generated_with = "0.26.1"
app = marimo.App(width="medium")


@app.cell
def imports():
    import marimo as mo

    import edgepython as ep
    import h5py
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    from anndata.io import read_elem
    from scipy import stats

    return ep, h5py, mo, np, pd, read_elem, sp


@app.cell
def plot_imports():
    import matplotlib.pyplot as plt
    from hipsc_ec.style import headline, house_style

    return headline, house_style, plt


@app.cell(hide_code=True)
def title_md(mo):
    mo.md(r"""
    # Guide depletion across days

    Which elements' guides are carried by fewer cells on day 2 or day 4 than on day 0, relative to non-targeting
    guides, consistently across the four replicates.

    **Counts.** From `results/2026-12-04_day_objects_qc/day{0,2,4}_pass_qc.h5mu` (QC'd cells, after the
    shared-guide filter): for each of the 12 replicate × day samples, the cells with a called guide (the 20-UMI
    `guide_assignment` layer, checked to equal `X >= 20`) of each element, a cell counted once per element.
    Elements are targeting and positive-control guides grouped by target coordinates. A sample's library size is
    its non-targeting guide calls (normalisation factors 1), so a log fold change is relative to guides that
    target nothing, and the general loss of guides per cell between days drops out.

    **Test.** edgePython's (edgeR's) quasi-likelihood negative-binomial GLM, `~ replicate + day`; day 2 and day 4
    each against day 0, and day 4 against day 2 (a contrast of the two day terms),
    Benjamini-Hochberg over all elements. Two tests per contrast:

    - **TREAT, H0 |log2 FC| ≤ log2(1.2)**: the main test (`PValue`, `FDR`);
    - **plain, H0 log2 FC = 0**: kept as `PValue_vs0`, `FDR_vs0`. Not calibrated on day 4: safe-targeting guides
      drift about +0.07 log2 against non-targeting ones by then, and a shift that small makes the null significant.

    **Calibration.** Random partitions of the safe-targeting guides into pseudo-elements, each partition fitted
    alongside the real elements. Safe-targeting guides cut where nothing is expected to change and are not used to
    normalise, so their p-values should be uniform.
    """)


@app.cell
def paths(mo):
    REPO_DIR = mo.notebook_dir().parents[1]
    QC_DIR = REPO_DIR / "results" / "2026-12-04_day_objects_qc"
    OUT_DIR = REPO_DIR / "results" / "2026-12-04_guide_depletion"
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    return OUT_DIR, QC_DIR, REPO_DIR


@app.cell
def run_settings():
    DAYS = (0, 2, 4)
    THRESHOLD = 20  # UMIs for a guide call
    N_PARTITIONS = 20
    PSEUDO_SIZE = 15  # the median targeting element's guides
    SEED = 0
    return DAYS, N_PARTITIONS, PSEUDO_SIZE, SEED, THRESHOLD


@app.cell
def thresholds():
    import math as _math

    FDR = 0.05
    LFC = _math.log2(1.2)  # TREAT's minimum effect
    return FDR, LFC


@app.cell
def counts(OUT_DIR, count_cells):
    element_counts, safe_counts, samples = count_cells()
    element_counts.to_csv(OUT_DIR / "element_counts.tsv", sep="\t", index=False)
    safe_counts.to_csv(OUT_DIR / "safe_targeting_counts.tsv", sep="\t", index=False)
    samples.to_csv(OUT_DIR / "samples.tsv", sep="\t", index=False)
    return element_counts, safe_counts, samples


@app.cell
def library_sizes_plot(as_png, headline, house_style, plt, samples):
    _colors = ["#006BA2", "#AA7C00", "#3EBCD2", "#A81829"]

    _fig, _ax = plt.subplots(figsize=(7.5, 3.8))
    _fig.subplots_adjust(left=0.11, right=0.95, bottom=0.14, top=0.76)
    for (_rep, _s), _c in zip(samples.groupby("replicate"), _colors):
        _s = _s.sort_values("day")
        _ax.plot(_s["day"], _s["nt_calls"], color=_c, linewidth=2, marker="o", label=f"replicate {_rep}")
    _ax.set(xticks=sorted(samples["day"].unique()), ylim=(0, samples["nt_calls"].max() * 1.15),
            xlabel="Day", ylabel="Non-targeting calls")
    house_style(_ax)
    _ax.legend(frameon=False, loc="lower left", fontsize=8, ncol=4)
    headline(
        _fig,
        "Library sizes",
        "Library size: non-targeting guide calls, per replicate × day sample",
    )
    as_png(_fig)


@app.cell
def depletion(OUT_DIR, element_counts, fit, samples):
    _annotation = element_counts.set_index("element").drop(columns=samples["sample"])
    depletion = {
        _name: _annotation.join(_table).sort_values("PValue")
        for _name, _table in fit(element_counts, samples).items()
    }
    for _name, _table in depletion.items():
        _table.to_csv(OUT_DIR / f"depletion_{_name}.tsv", sep="\t")
    return (depletion,)


@app.cell
def volcano_day2(CONTRASTS, depletion, volcano):
    volcano(depletion["day2"], CONTRASTS["day2"][0])


@app.cell
def volcano_day4_vs_day2(CONTRASTS, depletion, volcano):
    volcano(depletion["day4_vs_day2"], CONTRASTS["day4_vs_day2"][0])


@app.cell
def volcano_day4(CONTRASTS, depletion, volcano):
    volcano(depletion["day4"], CONTRASTS["day4"][0])


@app.cell
def calibration(OUT_DIR, element_counts, fit, pd, safe_counts, samples):
    _rows = []
    for _partition, _pseudo in safe_counts.groupby("partition"):
        _tested = fit(pd.concat([element_counts, _pseudo], ignore_index=True), samples)
        for _name, _table in _tested.items():
            _t = _table.loc[_pseudo["element"]]
            _rows.append(pd.DataFrame({
                "partition": _partition, "contrast": _name, "element": _pseudo["element"].to_numpy(),
                "logFC": _t["logFC"].to_numpy(), "PValue": _t["PValue"].to_numpy(),
                "PValue_vs0": _t["PValue_vs0"].to_numpy(),
            }))
    calibration = pd.concat(_rows, ignore_index=True)
    calibration.to_csv(OUT_DIR / "calibration.tsv", sep="\t", index=False)
    return (calibration,)


@app.cell
def calibration_treat_plot(calibration, qq):
    qq(calibration, "PValue", "TREAT")


@app.cell
def calibration_plain_plot(calibration, qq):
    qq(calibration, "PValue_vs0", "Plain test")


@app.cell
def edge_calibration(
    CONTRASTS,
    LFC,
    OUT_DIR,
    SEED,
    calibration,
    element_counts,
    fit,
    np,
    pd,
    safe_counts,
    samples,
):
    # TREAT at its own edge: each partition's safe-targeting pseudo-elements thinned on the later day of a
    # contrast, so their true log2 FC sits at -log2(1.2) against non-targeting guides. Binomial thinning keeps
    # a negative binomial's dispersion. TREAT's p-values should then be close to uniform.
    _later_day = {"day2": 2, "day4": 4, "day4_vs_day2": 4}
    assert _later_day.keys() == CONTRASTS.keys()
    _drift = calibration.groupby("contrast")["logFC"].median()  # untouched safe-targeting vs non-targeting
    _rng = np.random.default_rng(SEED)
    _rows = []
    # shortcut: 10 of the partitions (30 fits), over 1,000 pseudo-elements per contrast; all 20 for a final figure
    for _partition, _pseudo in list(safe_counts.groupby("partition"))[:10]:
        for _name, _day in _later_day.items():
            _keep = 2.0 ** (-LFC - _drift[_name])
            assert 0 < _keep < 1, (_name, _keep)
            _cols = samples.loc[samples["day"].astype(int) == _day, "sample"]
            _thinned = _pseudo.copy()
            _thinned[_cols] = _rng.binomial(_pseudo[_cols].to_numpy(), _keep)
            _t = fit(pd.concat([element_counts, _thinned], ignore_index=True), samples)[_name].loc[_pseudo["element"]]
            _rows.append(pd.DataFrame({
                "partition": _partition, "contrast": _name, "element": _pseudo["element"].to_numpy(),
                "keep": _keep, "logFC": _t["logFC"].to_numpy(), "PValue": _t["PValue"].to_numpy(),
            }))
    edge_calibration = pd.concat(_rows, ignore_index=True)
    edge_calibration.to_csv(OUT_DIR / "edge_calibration.tsv", sep="\t", index=False)
    return (edge_calibration,)


@app.cell
def edge_calibration_plot(edge_calibration, qq):
    qq(edge_calibration, "PValue", "TREAT at the 1.2-fold edge")


@app.cell
def cycling(
    DAYS,
    OUT_DIR,
    QC_DIR,
    element_membership,
    h5py,
    np,
    pd,
    read_elem,
):
    # The panel's cell-cycle genes (Tirosh et al. 2016 lists): per day and phase, the share of cells with at least one
    # UMI of the phase's genes, among those carrying each element's guides, and among those carrying a non-targeting guide
    CYCLING_GENES = {"TOP2A": "G2/M", "G2E3": "G2/M", "CDC6": "S", "TIPIN": "S"}
    CYCLING_ELEMENTS = {
        "chr4:55125345-55125845": "KDR promoter",
        "chr4:55181616-55182218": "chr4:55181616-55182218",
        "chr4:55127531-55127833": "chr4:55127531-55127833",
    }


    def _gene_columns(f, js, step=20_000_000):
        """Some genes' UMIs per cell (cells × genes, in the order of `js`) from the on-disk CSR matrix, scanning
        `indices` a slice at a time."""
        X = f["mod/gene/X"]
        indptr = X["indptr"][:]
        js = np.asarray(js)
        order = np.argsort(js)
        out = np.zeros((len(indptr) - 1, len(js)), dtype=np.int64)
        for start in range(0, X["indices"].shape[0], step):
            idx = X["indices"][start : start + step]
            hit = np.flatnonzero(np.isin(idx, js))
            if hit.size:
                rows = np.searchsorted(indptr, hit + start, side="right") - 1
                out[rows, order[np.searchsorted(js[order], idx[hit])]] = X["data"][hit + start]
        return out


    _rows = []
    for _day in DAYS:
        with h5py.File(QC_DIR / f"day{_day}_pass_qc.h5mu", "r") as _f:
            _calls = read_elem(_f["mod/guide/layers/guide_assignment"]).tocsr() > 0  # cells × guides
            _guide_var = read_elem(_f["mod/guide/var"])
            _order = read_elem(_f["mod/gene/obs"]).index.get_indexer(read_elem(_f["mod/guide/obs"]).index)
            assert (_order >= 0).all(), f"day {_day}: guide cells missing from the gene modality"
            _symbols = read_elem(_f["mod/gene/var"])["symbol"].to_numpy()
            _js = [np.flatnonzero(_symbols == _g) for _g in CYCLING_GENES]
            assert all(len(_j) == 1 for _j in _js), "a cell-cycle gene missing or duplicated"
            _umis = _gene_columns(_f, [int(_j[0]) for _j in _js])[_order]  # guide-cell order
        _member, _annotation = element_membership(_guide_var)
        _picked = _member[[_annotation.index.get_loc(_e) for _e in CYCLING_ELEMENTS]]
        _carried = (_picked @ _calls.T.astype(np.int32)).toarray() > 0  # elements × cells
        _nt = (_guide_var["type"].astype(str) == "non-targeting").to_numpy()
        _groups = {"non-targeting": np.asarray(_calls[:, _nt].sum(axis=1)).ravel() > 0}
        _groups |= dict(zip(CYCLING_ELEMENTS.values(), _carried))
        for _phase in dict.fromkeys(CYCLING_GENES.values()):
            # a cell is in the phase when it has at least one UMI of any of the phase's genes
            _in_phase = (_umis[:, [_p == _phase for _p in CYCLING_GENES.values()]] > 0).any(axis=1)
            for _group, _mask in _groups.items():
                _rows.append({"day": _day, "group": _group, "phase": _phase, "cells": int(_mask.sum()),
                              "positive": int(_in_phase[_mask].sum())})
    cycling = pd.DataFrame(_rows)
    cycling["share"] = cycling["positive"] / cycling["cells"]
    cycling.to_csv(OUT_DIR / "cycling.tsv", sep="\t", index=False)
    return CYCLING_GENES, cycling


@app.cell
def cycling_g2m(CYCLING_GENES, cycling, cycling_plot):
    cycling_plot(cycling, "G2/M", CYCLING_GENES)


@app.cell
def cycling_s(CYCLING_GENES, cycling, cycling_plot):
    cycling_plot(cycling, "S", CYCLING_GENES)


@app.cell
def count_helpers(
    DAYS,
    N_PARTITIONS,
    PSEUDO_SIZE,
    QC_DIR,
    SEED,
    THRESHOLD,
    h5py,
    np,
    pd,
    read_elem,
    sp,
):
    def element_membership(var: pd.DataFrame) -> tuple[sp.csr_matrix, pd.DataFrame]:
        """Elements × guides membership, and one annotation row per element."""
        targeted = var["intended_target_chr"].notna().to_numpy()
        g = var.loc[targeted]
        key = (
            g["intended_target_chr"].astype(str)
            + ":" + g["intended_target_start"].astype("int64").astype(str)
            + "-" + g["intended_target_end"].astype("int64").astype(str)
        )
        codes, ids = pd.factorize(key)
        member = sp.csr_matrix(
            (np.ones(len(codes), dtype=np.int32), (codes, np.flatnonzero(targeted))),
            shape=(len(ids), len(var)),
        )
        annotation = (
            g.assign(element=key)
            .groupby("element", sort=False, observed=True)
            .agg(
                type=("type", "first"),
                intended_target_name=("intended_target_name", "first"),
                genomic_element=("genomic_element", "first"),
                putative_target_genes=("putative_target_genes", "first"),
                guides=("type", "size"),
            )
            .reindex(ids)
            .rename_axis("element")
        )
        return member, annotation


    def pseudo_elements(var: pd.DataFrame) -> tuple[sp.csr_matrix, pd.DataFrame]:
        """Random groups of safe-targeting guides, ``N_PARTITIONS`` partitions of them."""
        safe = np.flatnonzero((var["type"].astype(str) == "safe-targeting").to_numpy())
        rng = np.random.default_rng(SEED)
        rows, cols, names = [], [], []
        for p in range(N_PARTITIONS):
            order = rng.permutation(safe)
            for i in range(len(order) // PSEUDO_SIZE):
                rows.extend([len(names)] * PSEUDO_SIZE)
                cols.extend(order[i * PSEUDO_SIZE : (i + 1) * PSEUDO_SIZE])
                names.append(f"safe_p{p:02d}_{i:03d}")
        member = sp.csr_matrix(
            (np.ones(len(rows), dtype=np.int32), (rows, cols)), shape=(len(names), len(var))
        )
        annotation = pd.DataFrame(
            {"partition": [int(n[6:8]) for n in names], "guides": PSEUDO_SIZE},
            index=pd.Index(names, name="element"),
        )
        return member, annotation


    def count_cells() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
        """Element counts, safe-targeting pseudo-element counts and samples, from the three QC outputs."""
        counts, safe_counts, samples = [], [], []
        var0 = None
        for day in DAYS:
            with h5py.File(QC_DIR / f"day{day}_pass_qc.h5mu", "r") as f:
                calls = read_elem(f["mod/guide/layers/guide_assignment"]).tocsr()  # cells × guides
                umis = read_elem(f["mod/guide/X"]).tocsr()
                var = read_elem(f["mod/guide/var"])
                obs = read_elem(f["obs"])
                guide_cells = read_elem(f["mod/guide/obs"]).index
            expected = (umis >= THRESHOLD).astype(np.uint8)
            if (expected != (calls > 0)).nnz:
                raise ValueError(f"day {day}: guide_assignment is not X >= {THRESHOLD}")
            if var0 is None:
                var0 = var
                member, annotation = element_membership(var)
                safe_member, safe_annotation = pseudo_elements(var)
                nt = (var["type"].astype(str) == "non-targeting").to_numpy()
            elif not var.index.equals(var0.index):
                raise ValueError(f"day {day}: guides differ from day {DAYS[0]}")

            replicate = obs.loc[guide_cells, "replicate"].astype(str).to_numpy()
            reps, codes = np.unique(replicate, return_inverse=True)
            by_sample = sp.csr_matrix(
                (np.ones(len(codes)), (np.arange(len(codes)), codes)), shape=(len(codes), len(reps))
            )
            names = [f"r{r}_d{day}" for r in reps]
            calls_t = (calls > 0).T.tocsr().astype(np.int32)  # guides × cells
            for m, sink in ((member, counts), (safe_member, safe_counts)):
                carried = m @ calls_t  # elements × cells: guides of the element the cell carries
                carried.data[:] = 1  # each cell once per element
                sink.append(pd.DataFrame((carried @ by_sample).toarray().astype(int), columns=names))
            nt_per_cell = np.asarray(calls_t[nt].sum(axis=0)).ravel()
            # cells whose only call is a non-targeting guide: the library size
            single_nt = (np.asarray(calls_t.sum(axis=0)).ravel() == 1) & (nt_per_cell == 1)
            samples.append(
                pd.DataFrame(
                    {
                        "sample": names,
                        "replicate": reps,
                        "day": day,
                        "cells": np.bincount(codes),
                        "nt_calls": nt_per_cell @ by_sample.toarray(),
                        "nt_single_cells": np.bincount(codes, weights=single_nt, minlength=len(reps)).astype(int),
                    }
                )
            )

        element_counts = pd.concat([annotation.reset_index(), pd.concat(counts, axis=1)], axis=1)
        safe = pd.concat([safe_annotation.reset_index(), pd.concat(safe_counts, axis=1)], axis=1)
        samples = pd.concat(samples, ignore_index=True)
        samples["nt_calls"] = samples["nt_calls"].astype(int)
        return element_counts, safe, samples

    return count_cells, element_membership


@app.cell
def fit_helper(LFC, ep, np, pd):
    CONTRASTS = {  # output name: (label, weights over the design's columns)
        "day2": ("day 2 vs day 0", {"day[T.2]": 1}),
        "day4": ("day 4 vs day 0", {"day[T.4]": 1}),
        "day4_vs_day2": ("day 4 vs day 2", {"day[T.4]": 1, "day[T.2]": -1}),
    }


    def fit(counts: pd.DataFrame, samples: pd.DataFrame) -> dict[str, pd.DataFrame]:
        """TREAT and plain QL F-tests of every contrast in ``CONTRASTS``, one row per feature, in input order."""
        samples = samples.astype({"replicate": str, "day": str})  # factors, not numbers
        design = ep.model_matrix("~ replicate + day", samples)
        columns = ["Intercept", "replicate[T.2]", "replicate[T.3]", "replicate[T.4]", "day[T.2]", "day[T.4]"]
        if design.shape[1] != len(columns):
            raise ValueError(f"design has {design.shape[1]} columns, expected {columns}")
        y = ep.make_dgelist(
            counts[samples["sample"]].to_numpy(),
            lib_size=samples["nt_calls"].to_numpy(),
            genes=counts[["element"]].reset_index(drop=True),
        )
        y = ep.estimate_disp(y, design)
        glm = ep.glm_ql_fit(y, design)
        out = {}
        for name, (_label, weights) in CONTRASTS.items():
            contrast = np.array([weights.get(c, 0) for c in columns], dtype=float)
            treat = ep.top_tags(ep.glm_ql_ftest(glm, contrast=contrast, lfc=LFC), n=np.inf, sort_by="none")["table"]
            plain = ep.top_tags(ep.glm_ql_ftest(glm, contrast=contrast), n=np.inf, sort_by="none")["table"]
            table = treat.set_index("element")[["logFC", "logCPM", "PValue", "FDR"]].join(
                plain.set_index("element")[["F", "PValue", "FDR"]].rename(
                    columns={"F": "F_vs0", "PValue": "PValue_vs0", "FDR": "FDR_vs0"}
                )
            )
            out[name] = table.loc[counts["element"]]
        return out

    return CONTRASTS, fit


@app.cell
def plot_helpers(
    CONTRASTS,
    FDR,
    LFC,
    REPO_DIR,
    headline,
    house_style,
    mo,
    np,
    pd,
    plt,
):
    GENOMIC_COLORS = {"promoter": "#006BA2", "distal element": "#AA7C00", "exon": "#3EBCD2", "intron": "#A81829"}
    _genes = pd.read_csv(REPO_DIR / "metadata" / "genes" / "metadata_genes_final.tsv", sep="	")
    _design = pd.read_csv(REPO_DIR / "metadata" / "guides" / "elements.tsv", sep="	",
                          usecols=["intended_gene_id", "intended_gene_symbol"]).dropna()
    SYMBOLS = {  # Ensembl id -> symbol: the design's elements, then the readout and control genes
        **dict(zip(_design["intended_gene_id"], _design["intended_gene_symbol"])),
        **dict(zip(_genes["intended_target_gene_id"], _genes["intended_target_gene_symbol"])),
    }


    def element_label(row):
        """A promoter by its gene's symbol; any other element by its coordinates (its design target gene need not
        be the gene it regulates)."""
        if str(row["genomic_element"]) != "promoter" or pd.isna(row["putative_target_genes"]):
            return row.name
        ids = str(row["putative_target_genes"]).replace(",", ";").split(";")
        return "/".join(SYMBOLS.get(i.strip(), i.strip()) for i in ids)


    def volcano(table, label, n_named=10):
        """log2 FC against TREAT p, one dot per element: elements at FDR < FDR coloured by genomic class, the top ones named."""
        genomic = table["genomic_element"].astype(str).replace({"enhancer": "distal element"})  # validated enhancers off their own gene's promoter
        hits = (table["FDR"] < FDR).to_numpy()
        x, y = table["logFC"].to_numpy(), -np.log10(table["PValue"].to_numpy())
        fig, ax = plt.subplots(figsize=(7.5, 5.4))
        fig.subplots_adjust(left=0.11, right=0.95, bottom=0.1, top=0.8)
        ax.scatter(x[~hits], y[~hits], s=5, color="0.8", linewidth=0, rasterized=True,
                   label=f"FDR ≥ {FDR} ({(~hits).sum():,})")
        for name, color in GENOMIC_COLORS.items():
            part = hits & (genomic == name).to_numpy()
            ax.scatter(x[part], y[part], s=16, color=color, linewidth=0, label=f"{name} ({part.sum():,})")
        for edge in (-LFC, LFC):
            ax.axvline(edge, color="0.1", linewidth=0.8, linestyle="--")
        if hits.any():  # BH: the FDR cut falls at the largest p among the hits
            cut = -np.log10(table.loc[hits, "PValue"].max())
            ax.axhline(cut, color="0.5", linewidth=0.8, linestyle="--")
            ax.annotate(f"FDR {FDR:.0%}", (1, cut), xycoords=("axes fraction", "data"), xytext=(0, 3),
                        textcoords="offset points", ha="right", fontsize=8, color="0.5")
        named = table[hits].nsmallest(n_named, "PValue")
        gap, previous = y.max() * 0.04, np.inf  # labels at least `gap` apart vertically, top down
        for _, row in named.iterrows():
            py = -np.log10(row["PValue"])
            previous = min(py, previous - gap)
            ax.annotate(element_label(row), (row["logFC"], py), xytext=(row["logFC"] + 0.08, previous),
                        fontsize=7, color="0.2", va="center",
                        arrowprops=dict(arrowstyle="-", color="0.6", linewidth=0.5, shrinkA=0, shrinkB=2,
                                        relpos=(0, 0.5)))  # leader from the label's left edge
        lim = np.abs(x).max() * 1.05
        ax.set(xlim=(-lim, lim), ylim=(0, y.max() * 1.1),
               xlabel="log2 fold change, relative to non-targeting guides", ylabel="−log10 p, TREAT at 1.2-fold")
        house_style(ax)
        ax.legend(frameon=False, loc="upper right", fontsize=8, markerscale=1.5)
        headline(
            fig,
            f"{label}: {int((hits & (x < 0)).sum())} elements depleted, {int((hits & (x > 0)).sum())} enriched",
            f"One dot per element, coloured by genomic class at FDR < {FDR} (enhancers as distal);\n"
            f"dashed: TREAT's 1.2-fold margin (black), FDR {FDR:.0%} (grey); the {n_named} lowest p named",
        )
        return as_png(fig)


    def qq(calibration, test, label):
        """Null p-values of the safe-targeting pseudo-elements against uniform, one line per contrast."""
        fig, ax = plt.subplots(figsize=(7.5, 6.6))
        fig.subplots_adjust(left=0.13, right=0.95, bottom=0.1, top=0.8)
        top, worst = 0.0, 0.0
        for (name, c), color in zip(calibration.groupby("contrast", sort=False), ["#006BA2", "#AA7C00", "#3EBCD2"]):
            p = np.sort(np.clip(c[test].to_numpy(), 1e-300, 1))
            expected = -np.log10((np.arange(1, len(p) + 1) - 0.5) / len(p))
            observed = -np.log10(p)
            share = np.mean(p < 0.05)
            worst = max(worst, share)
            ax.plot(expected, observed, color=color, linewidth=2,
                    label=f"{CONTRASTS[name][0]}: {share:.1%} at p < 0.05")
            top = max(top, expected.max(), observed.max())
        ax.plot([0, top], [0, top], color="0.1", linewidth=1, linestyle="--")
        ax.set(xlim=(0, top * 1.03), ylim=(0, top * 1.03), aspect="equal",
               xlabel="Expected −log10 p, uniform", ylabel="Observed −log10 p")
        house_style(ax)
        ax.legend(frameon=False, loc="upper left", fontsize=8)
        headline(
            fig,
            f"{label}: up to {worst:.1%} of null p below 0.05",
            f"{calibration['element'].nunique():,} safe-targeting pseudo-elements in {calibration['partition'].nunique()} "
            "partitions, against uniform p;\ndashed: a calibrated test",
            left=0.13,
        )
        return as_png(fig)


    def as_png(fig, dpi=100):
        """The figure as a PNG drawn at its display size. marimo's default PNG is drawn at 2x and halved by 1x
        screens, which makes some 0.5 pt gridlines darker than others; SVG blurs thin lines and text."""
        import io

        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=dpi)
        width, height = (fig.get_size_inches() * dpi).round().astype(int)
        plt.close(fig)
        return mo.image(buf.getvalue(), width=int(width), height=int(height))


    def cycling_plot(table, phase, genes):
        """The share of cells in `phase` against day, one line per guide group, Wilson 95%; `genes`: gene -> phase."""
        markers = " or ".join(g for g, p in genes.items() if p == phase)
        d_all = table[table["phase"] == phase]
        groups = list(dict.fromkeys(d_all["group"]))
        colors = dict(zip(groups, ["0.55", "#006BA2", "#AA7C00", "#3EBCD2"]))
        dodge = dict(zip(groups, [-0.09, -0.03, 0.03, 0.09]))
        z = 1.96
        fig, ax = plt.subplots(figsize=(7.5, 4.4))
        fig.subplots_adjust(left=0.11, right=0.95, bottom=0.13, top=0.78)
        for group, d in d_all.groupby("group", sort=False):
            n, p = d["cells"].to_numpy(), d["share"].to_numpy()
            centre = (p + z**2 / (2 * n)) / (1 + z**2 / n)
            half = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / (1 + z**2 / n)
            ax.errorbar(d["day"] + dodge[group], 100 * p, yerr=[100 * (p - centre + half), 100 * (centre + half - p)],
                        color=colors[group], linewidth=2, marker="o", capsize=0, elinewidth=1,
                        label=f"{group} ({n[-1]:,} cells on day {d['day'].iloc[-1]})")
        ax.set(xticks=sorted(d_all["day"].unique()), ylim=(0, 100), xlabel="Day", ylabel=f"{phase} cells, %")
        house_style(ax)
        ax.legend(frameon=False, loc="lower left", fontsize=8)
        headline(fig, f"{phase} cells, by guide",
                 f"Cells with at least one {markers} UMI, by the guide they carry; bars: 95% Wilson interval")
        return as_png(fig)


    return as_png, cycling_plot, qq, volcano


if __name__ == "__main__":
    app.run()
