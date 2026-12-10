# /// script
# requires-python = ">=3.13"
# dependencies = [
#     "anndata==0.13.4",
#     "ihw-py @ git+https://github.com/broadinstitute/pyIHW.git@5cff71403f1e21d602d014537b83dc32fcfa8a09",
#     "marimo>=0.25.2",
#     "matplotlib==3.11.2",
#     "mudata==0.4.1",
#     "numpy==2.5.5",
#     "pandas==3.1.1",
#     "pysceptre[fast,io]==0.6.0",
#     "scipy==1.18.1",
# ]
# ///

import marimo

__generated_with = "0.26.1"
app = marimo.App(width="medium", auto_download=["html"])


@app.cell(hide_code=True)
def title(mo):
    mo.md(r"""
    # Day-2 discovery with pysceptre

    Day 2 of the hiPSC-to-endothelial-cell differentiation screen, read out on a
    targeted panel of 292 genes: which elements regulate which genes. It starts
    from the cells the day-2 QC notebook kept (`analyses/2026-12-04_day_objects_qc`)
    and rebuilds the guide calls, the pairs and the covariates exactly as that
    notebook did. Then come the pysceptre tutorial's calibration check, power
    check, discovery, power and long-range steps
    (`analyses/2026-11-17_pysceptre_tutorial`).

    The six long cells start disabled: `calibration_nt`, `calibration_safe`,
    `power_check`, `discovery_run`, `gene_fits` and `trans_results`. Enable them
    in that order.
    """)


@app.cell
def import_marimo():
    import marimo as mo

    return (mo,)


@app.cell(hide_code=True)
def imports():
    import matplotlib
    import matplotlib.pyplot as plt
    import mudata
    import numpy as np
    import pandas as pd
    import pysceptre
    from scipy import optimize, sparse, stats

    # marimo shows figures as SVG, with labels as real text: sharp at any zoom
    plt.rcParams["savefig.format"] = "svg"
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    return matplotlib, mudata, np, pd, plt, pysceptre, sparse, stats


@app.cell
def imports_report(mo, mudata, pysceptre):
    mo.md(f"pysceptre **{pysceptre.__version__}**, mudata **{mudata.__version__}**")


@app.cell(hide_code=True)
def md_get_data(mo):
    mo.md(r"""
    ## Get the data

    The cells `day2_qc.py` kept and wrote: `pass_qc` and the R QC's three day-2
    limits, with `gene_tss` and `gene_strand` on the genes and the limits in
    `uns["cell_limits"]`.
    """)


@app.cell
def get_data(mo):
    data_path = mo.notebook_dir().parents[1] / "results" / "2026-12-04_day_objects_qc" / "day2_pass_qc.h5mu"
    return (data_path,)


@app.cell
def get_data_report(data_path, mo):
    mo.md(f"`{data_path}`: {data_path.stat().st_size / 1e9:.2f} GB")


@app.cell(hide_code=True)
def md_load(mo):
    mo.md(r"""
    ## Load the screen

    Two modalities over the same cells: `gene` (UMIs per gene) and `guide` (UMIs
    per guide, plus a `guide_assignment` layer saying which guides each cell
    carries).
    """)


@app.cell
def load(data_path, mudata):
    mdata = mudata.read_h5mu(data_path)
    return (mdata,)


@app.cell
def load_report(mdata, mo):
    mo.vstack(
        [
            mo.md(f"**{mdata.n_obs:,}** cells; limits {dict(mdata.uns['cell_limits'])}"),
            mo.plain_text(repr(mdata)),
        ]
    )


@app.cell(hide_code=True)
def md_guides(mo):
    mo.md(r"""
    ## The guide library

    `mdata["guide"].var` is the per-guide table, in the IGVF format. For each
    guide it says what kind of guide it is (`type`), which element it targets
    (`intended_target_name` and its coordinates), and which genes the design
    expects it to act on (`putative_target_genes`), where it names any.

    An element is identified by its coordinates, not its name: a promoter is named
    by its gene (`ENSG…`) and an exon by its exon (`ENSE…`), so several elements
    can share one name.
    """)


@app.cell
def guides(mdata):
    guides = mdata["guide"].var
    return (guides,)


@app.cell
def guides_report(guides, mo):
    _elements = (
        guides[["intended_target_chr", "intended_target_start", "intended_target_end"]]
        .dropna()
        .drop_duplicates()
    )

    mo.vstack(
        [
            mo.md(
                f"**{len(guides):,} guides** against **{len(_elements):,} elements**"
            ),
            guides["type"].value_counts().rename("guides").to_frame(),
        ]
    )


@app.cell(hide_code=True)
def md_genes(mo):
    mo.md(r"""
    ## The genes

    `mdata["gene"].var` describes every gene of the GENCODE v43 annotation the
    counts were made against, and `mdata.uns["reference"]` records which file that
    was. Only the `readout` genes are captured by the
    targeted panel, so those are the genes we can test. `gene_tss` and
    `gene_strand` give one TSS per gene, which we need to pair elements with
    nearby genes.
    """)


@app.cell
def genes(mdata):
    genes = mdata["gene"].var
    return (genes,)


@app.cell
def genes_report(genes, mdata, mo, pd):
    mo.vstack(
        [
            mo.md(
                f"**{len(genes):,} genes**, **{int(genes['readout'].sum()):,}** of them "
                "in the readout panel"
            ),
            pd.Series(mdata.uns["reference"], name="value").to_frame(),
        ]
    )


@app.cell(hide_code=True)
def md_assignment(mo):
    mo.md(r"""
    ## Assign guides to cells

    A cell carries a guide when it holds at least a threshold of that guide's
    UMIs. The day object called guides at 20 UMIs and kept only the cells with at
    least one, so this file can show only what a *higher* threshold changes: how
    many cells keep a guide, and how many guides each carries (the MOI), per
    replicate. Pick a threshold with the slider; pysceptre's thresholding method
    then makes the calls.
    """)


@app.cell
def guide_threshold(mo):
    guide_threshold = mo.ui.slider(
        start=20, stop=200, step=10, value=20, label="Guide UMI threshold", show_value=True
    )
    guide_threshold
    return (guide_threshold,)


@app.cell
def guide_assignment(guide_threshold, mdata, pysceptre):
    _guide = mdata["guide"]
    assignment = pysceptre.assign_grnas_thresholding(
        _guide.X.T, _guide.var_names, threshold=guide_threshold.value
    )
    return (assignment,)


@app.cell
def guide_assignment_report(
    assignment,
    headline,
    house_style,
    mdata,
    mo,
    np,
    plt,
):
    _guide = mdata["guide"]
    _per_cell = np.asarray(assignment.assigned.sum(axis=0)).ravel().astype(int)
    _replicate = mdata.obs.loc[_guide.obs_names, "replicate"].to_numpy()
    _names = sorted(set(_replicate))
    _cap = 20  # about the 99th percentile; the long tail shares the last bar
    _values = np.arange(0, _cap + 2)

    _fig, _axes = plt.subplots(len(_names), 1, figsize=(7.5, 1.5 + 1.05 * len(_names)), sharex=True, sharey=True)
    _fig.subplots_adjust(left=0.11, right=0.95, bottom=0.1, top=0.84, hspace=0.55)
    for _ax, _name in zip(_axes, _names):
        _part = _per_cell[_replicate == _name]
        _percent = 100 * np.bincount(np.minimum(_part, _cap + 1), minlength=_cap + 2) / len(_part)
        _ax.bar(_values, _percent, width=0.8, color="#006BA2", linewidth=0)
        _moi = _part.mean()  # mean of the uncapped counts
        _ax.axvline(_moi, color="0.1", linewidth=1, linestyle="--")
        _ax.annotate(f"mean {_moi:.2f} = MOI", (_moi, 1), xycoords=("data", "axes fraction"),
                     xytext=(4, -9), textcoords="offset points", fontsize=8, color="0.1")
        _ax.set_title(
            f"Replicate {_name} · {len(_part):,} cells · {100 * (_part > 0).mean():.1f}% with ≥ 1 guide",
            loc="left", fontsize=9, color="0.3",
        )
        house_style(_ax)
        _ax.tick_params(axis="x", length=0, labelsize=8)
    _axes[-1].set_xticks(_values, [str(_v) for _v in _values[:-1]] + [f"{_cap + 1}+"])
    _axes[-1].set(xlim=(-0.6, _cap + 1.6), xlabel="Guides per cell")
    _fig.text(0.02, 0.47, "Cells, %", rotation=90, va="center", fontsize=10)
    headline(_fig, "Guides per cell, by replicate",
             f"Assigned guides per cell, % of the replicate's cells; dashed line is the mean (MOI). Threshold {assignment.threshold:.0f} UMIs",
             top=0.95)

    _check = ""
    if assignment.threshold == _guide.uns["guide_assignment"]["threshold"]:
        _differ = (assignment.assigned != _guide.layers["guide_assignment"].T.astype(bool)).nnz
        _check = f" Entries that differ from the stored layer: **{_differ}**."
    mo.vstack(
        [
            mo.md(
                f"Threshold **{assignment.threshold:.0f} UMIs**: "
                f"**{assignment.assigned.nnz:,}** guide-cell assignments.{_check}"
            ),
            _fig,
        ]
    )

    return


@app.cell(hide_code=True)
def md_guides_per_element(mo):
    mo.md(r"""
    ## Guides per targeted element
    Each targeted element carries several guides. How many, by the element's
    type, each element keyed by its coordinates as in the next section.
    """)


@app.cell
def guides_per_element(guides, headline, house_style, matplotlib, np, pd, plt):
    _g = guides.dropna(subset=["intended_target_chr"])
    _per_element = _g.groupby(
        [
            _g["intended_target_chr"].astype(str),
            _g["intended_target_start"].astype("int64"),
            _g["intended_target_end"].astype("int64"),
        ]
    ).agg(type=("type", "first"), guides=("type", "size"))
    # one bar per guide count, the gaps included, stacked by the element's type
    _counts = pd.crosstab(_per_element["guides"], _per_element["type"].astype(str)).reindex(
        range(1, _per_element["guides"].max() + 1), fill_value=0
    )

    _fig, _ax = plt.subplots(figsize=(7.5, 3.6))
    _fig.subplots_adjust(left=0.11, right=0.95, bottom=0.15, top=0.72)
    _bottom = np.zeros(len(_counts))
    for _type, _color in [("targeting", "#006BA2"), ("positive control", "#AA7C00")]:
        _ax.bar(_counts.index, _counts[_type], bottom=_bottom, width=0.8, color=_color, linewidth=0, label=_type)
        _bottom += _counts[_type].to_numpy()
    _ax.set(xlim=(0.4, len(_counts) + 0.6), xlabel="Guides targeting the element", ylabel="Elements")
    _ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    _ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    house_style(_ax)
    _fig.legend(
        loc="upper left", bbox_to_anchor=(0.11, 0.82), ncols=2, frameon=False,
        fontsize=9, handlelength=1, borderaxespad=0, borderpad=0,
    )
    headline(
        _fig,
        f"The median element carries {_per_element['guides'].median():.0f} guides",
        f"Day 2: guides per targeted element, {len(_per_element):,} elements by type",
    )
    _fig


@app.cell
def cells_per_guide_report(assignment, np, plot_cells_per):
    _cells = np.asarray(assignment.assigned.sum(axis=1)).ravel()
    plot_cells_per(
        _cells,
        unit="guide",
        bin_width=2,
        cap=150,
        title=f"The average guide lands in {_cells.mean():,.1f} cells",
        subtitle=(
            f"Day 2: cells assigned to each of the {len(_cells):,} guides "
            f"({assignment.threshold:.0f}-UMI threshold)"
        ),
    )

    return


@app.cell(hide_code=True)
def md_cells_per_element(mo):
    mo.md(r"""
    ## Cells per targeted element

    An element is tested in every cell that carries any of its guides, so its
    cells are the union of its guides' cells: a cell with two guides of one element
    counts once. Positive controls and targeting elements together, each element
    keyed by its coordinates.
    """)


@app.cell
def cells_per_element(assignment, guides, np, pd, sparse):
    _targeted = guides["intended_target_chr"].notna().to_numpy()
    _g = guides.loc[_targeted].assign(
        chr=lambda d: d["intended_target_chr"].astype(str),
        start=lambda d: d["intended_target_start"].astype("int64"),
        end=lambda d: d["intended_target_end"].astype("int64"),
    )
    _codes, _ids = pd.factorize(_g["chr"] + ":" + _g["start"].astype(str) + "-" + _g["end"].astype(str))
    # elements × guides: 1 where the guide targets the element
    _member = sparse.csr_matrix(
        (np.ones(len(_codes), dtype=np.int32), (_codes, np.flatnonzero(_targeted))),
        shape=(len(_ids), len(guides)),
    )
    # elements × cells: a cell carrying two guides of one element counts once
    element_cells = (_member @ assignment.assigned.astype(np.int32)).tocsr()
    element_cells.sort_indices()

    elements = (
        _g[["chr", "start", "end", "type", "genomic_element", "element_location", "intended_target_name", "putative_target_genes"]]
        .groupby(_codes, observed=True)
        .first()
        .set_axis(pd.Index(_ids, name="element"))
        .assign(guides=np.diff(_member.indptr), cells=np.diff(element_cells.indptr))
    )
    return element_cells, elements


@app.cell
def cells_per_element_report(assignment, elements, plot_cells_per):
    plot_cells_per(
        elements["cells"],
        unit="element",
        bin_width=20,
        cap=1000,
        title=f"The median element is tested in {elements['cells'].median():,.0f} cells",
        subtitle=(
            f"Day 2: cells carrying any guide of each of the {len(elements):,} targeted elements "
            f"({assignment.threshold:.0f}-UMI threshold)"
        ),
    )


@app.cell
def expected_cells_report(
    assignment,
    elements,
    headline,
    house_style,
    np,
    plt,
):
    # expected: the element's designed guides × the mean cells per guide (all guides)
    _cells_per_guide = np.asarray(assignment.assigned.sum(axis=1)).ravel().mean()
    _expected = elements["guides"] * _cells_per_guide
    _ratio = elements["cells"] / _expected
    _colors = {"targeting": "#006BA2", "positive control": "#AA7C00"}
    _top = 1.05 * max(_expected.max(), elements["cells"].max())

    _fig, _ax = plt.subplots(figsize=(6.5, 6.8))
    _fig.subplots_adjust(left=0.13, right=0.95, bottom=0.09, top=0.83)
    _ax.plot([0, _top], [0, _top], color="0.1", linewidth=1, linestyle="--")
    _ax.annotate("observed = expected", (_top, _top), xytext=(-4, -12), textcoords="offset points",
                 ha="right", fontsize=8, color="0.1")
    for _type, _part in elements.groupby("type", observed=True):
        _ax.scatter(_expected[_part.index], _part["cells"], s=6, alpha=0.5, linewidth=0,
                    color=_colors.get(_type, "0.6"), label=f"{_type} ({len(_part):,})")
    house_style(_ax)
    _ax.set(xlim=(0, _top), ylim=(0, _top), aspect="equal",
            xlabel=f"Expected cells: designed guides × {_cells_per_guide:.1f} cells per guide",
            ylabel="Observed cells")
    _ax.legend(frameon=False, loc="upper left", fontsize=8, markerscale=3)
    headline(
        _fig,
        f"The median element reaches {100 * _ratio.median():.0f}% of its expected cells",
        "Day 2: cells carrying any guide of the element, observed vs expected;\n"
        f"one dot per element ({assignment.threshold:.0f}-UMI threshold)",
        left=0.13, top=0.95,
    )
    _fig

    return


@app.cell(hide_code=True)
def md_positive_controls(mo):
    mo.md(r"""
    ## Pairs: positive controls

    pysceptre tests **pairs**: an element (`grna_target`, the cells carrying any of
    its guides) against a gene (`response_id`). Positive controls are the pairs
    whose effect we already expect: each positive-control element of the design,
    its promoters and validated enhancers, against the gene the design names for
    it. Only readout genes are paired: TAP-seq measures nothing else.
    """)


@app.cell
def positive_controls(elements, genes, pair_table, pd):
    readout_genes = (
        genes.loc[genes["readout"], ["symbol", "gene_chr", "gene_start", "gene_end", "gene_tss", "gene_strand"]]
        .astype({"gene_chr": str, "gene_strand": str, "gene_tss": "int64"})
        .assign(gene_id=lambda d: d.index.str.replace(r"\.\d+$", "", regex=True))
        .rename_axis("response_id")
    )

    # each positive-control element with each gene the design names for it
    named_positive_controls = (
        elements.loc[elements["type"] == "positive control", "putative_target_genes"]
        .astype(str)
        .str.split(",")
        .explode()
        .rename("gene_id")
        .rename_axis("grna_target")
        .reset_index()
    )
    # targeting elements the design aimed at a gene's own promoter (intended_target_name is the gene ID): they sit
    # 1-2 kb upstream of the annotated gene start, so they are not host-gene pairs, and are positive controls too
    _own_promoters = (
        elements.loc[elements["type"] == "targeting", "intended_target_name"]
        .astype(str)
        .rename("gene_id")
        .rename_axis("grna_target")
        .reset_index()
    )
    named_positive_controls = pd.concat(
        [named_positive_controls, _own_promoters[_own_promoters["gene_id"].isin(readout_genes["gene_id"])]],
        ignore_index=True,
    ).drop_duplicates()
    _measured = named_positive_controls.merge(readout_genes["gene_id"].reset_index(), on="gene_id")
    positive_controls = pair_table(_measured, "positive_control", elements, readout_genes)
    return named_positive_controls, positive_controls, readout_genes


@app.cell
def positive_controls_report(mo, named_positive_controls, positive_controls):
    mo.vstack(
        [
            mo.md(
                f"The design names **{len(named_positive_controls)} pairs** for its {named_positive_controls['grna_target'].nunique()} "
                f"positive-control elements. **{len(positive_controls)}** have a readout gene and are the "
                f"positive controls; the other {len(named_positive_controls) - len(positive_controls)} name a gene TAP-seq "
                "does not measure."
            ),
            positive_controls.groupby("genomic_element", observed=True).agg(
                pairs=("grna_target", "size"),
                elements=("grna_target", "nunique"),
                genes=("response_id", "nunique"),
            )
        ]
    )


@app.cell(hide_code=True)
def md_host_genes(mo):
    mo.md(r"""
    ## Pairs: host genes

    An element inside a gene's body is paired with that gene. CRISPRi there is
    expected to have a negative effect on the gene, so these pairs are positive controls: they go to the
    power check, not to discovery. They keep their own type, `host_gene`, so they
    are reported apart from the pairs the design names. A pair the design already
    names stays a `positive_control`.
    """)


@app.cell
def host_gene_pairs(
    elements,
    pair_table,
    pd,
    positive_controls,
    readout_genes,
):
    # every element with every readout gene on its chromosome, kept where it overlaps the gene's body
    _by_chr = (
        elements.rename_axis("grna_target")
        .reset_index()
        .merge(readout_genes.reset_index(), left_on="chr", right_on="gene_chr")
    )
    host_gene_overlaps = _by_chr[(_by_chr["start"] < _by_chr["gene_end"]) & (_by_chr["end"] > _by_chr["gene_start"])]

    # a pair the design already names stays a positive control
    _designed = pd.MultiIndex.from_frame(host_gene_overlaps[["grna_target", "response_id"]]).isin(
        pd.MultiIndex.from_frame(positive_controls[["grna_target", "response_id"]])
    )
    host_gene_pairs = pair_table(host_gene_overlaps[~_designed], "host_gene", elements, readout_genes)
    return host_gene_overlaps, host_gene_pairs


@app.cell
def host_gene_pairs_report(elements, host_gene_overlaps, host_gene_pairs, mo):
    # the overlaps left out of host_gene_pairs are positive controls (pair_table keeps every row)
    _designed = len(host_gene_overlaps) - len(host_gene_pairs)
    _genic = (elements["type"] == "targeting") & (elements["element_location"] == "genic")
    _hosted = elements.index.isin(host_gene_overlaps["grna_target"])

    mo.vstack(
        [
            mo.md(
                f"**{len(host_gene_overlaps):,}** pairs of an element and the readout gene it sits in; "
                f"{_designed} are already positive controls, which leaves "
                f"**{len(host_gene_pairs):,} host-gene pairs**: "
                f"{host_gene_pairs['grna_target'].nunique():,} elements in "
                f"{host_gene_pairs['response_id'].nunique()} readout genes. "
                f"{'All' if elements.loc[_hosted, 'element_location'].eq('genic').all() else 'Not all'} "
                "of these elements are labelled genic in the guide table; "
                f"{int((_genic & ~_hosted).sum()):,} genic targeting elements sit only in genes "
                "TAP-seq does not measure, so they have no host-gene pair."
            ),
            host_gene_pairs.groupby("genomic_element", observed=True).agg(
                pairs=("grna_target", "size"),
                elements=("grna_target", "nunique"),
                genes=("response_id", "nunique"),
            )
        ]
    )


@app.cell
def host_gene_day2_expression(
    headline,
    host_gene_pairs,
    house_style,
    mo,
    np,
    pd,
    plt,
):
    # day-2 pseudobulks of the 10x multiome time course (5 bioreps), raw counts by gene symbol
    _pb = pd.read_csv(
        "/Users/emattei/GitHub/broad-nnfc-cmo-multiome/results/10X_multiome_5_timepoints/gene_trajectories/pseudobulk_counts.tsv.gz",
        sep="\t", index_col="gene",
    )
    _pb = _pb.groupby(level=0).sum()  # a symbol listed twice counts once
    _cpm = (_pb / _pb.sum() * 1e6).filter(regex=r"^d2_")
    _min_cpm, _min_reps = 1, 3  # expressed: at least 1 CPM in at least 3 of the 5 day-2 bioreps

    _host = host_gene_pairs.groupby(["response_id", "gene_symbol"]).agg(elements=("grna_target", "nunique")).reset_index()
    _found = _host["gene_symbol"].isin(_cpm.index)
    _day2 = _cpm.reindex(_host["gene_symbol"])
    host_gene_day2 = _host.assign(
        day2_cpm=_day2.mean(axis=1).to_numpy(),
        expressed=(_day2 >= _min_cpm).sum(axis=1).ge(_min_reps).to_numpy() & _found.to_numpy(),
        in_pseudobulk=_found.to_numpy(),
    ).sort_values("day2_cpm")

    _shown = host_gene_day2[host_gene_day2["in_pseudobulk"]]
    _bins = np.logspace(-1, 4, 26)
    _fig, _ax = plt.subplots(figsize=(7.5, 3.6))
    _fig.subplots_adjust(left=0.11, right=0.95, bottom=0.15, top=0.76)
    _ax.hist(np.clip(_shown["day2_cpm"], _bins[0], _bins[-1]), bins=_bins, color="#006BA2", linewidth=0)
    _ax.set_xscale("log")
    _ax.axvline(_min_cpm, color="0.1", linewidth=1, linestyle="--")
    _ax.annotate(f"{_min_cpm} CPM", (_min_cpm, 1), xycoords=("data", "axes fraction"),
                 xytext=(4, -9), textcoords="offset points", fontsize=8, color="0.1")
    house_style(_ax)
    _ax.set(xlabel="Mean day-2 CPM (values under 0.1 in the first bar)", ylabel="Host genes")
    headline(
        _fig,
        f"{int(host_gene_day2['expressed'].sum())} of {len(host_gene_day2)} host genes are expressed at day 2",
        f"Readout genes holding a targeted element; 10x multiome day-2 pseudobulks, expressed = ≥ {_min_cpm} CPM in ≥ {_min_reps} of 5 bioreps",
    )

    _not = host_gene_day2[~host_gene_day2["expressed"]]
    mo.vstack(
        [
            _fig,
            mo.md(
                f"**{int((~_found).sum())}** host genes are missing from the pseudobulk table "
                f"(symbol mismatch). Not expressed at day 2 ({len(_not)}, with their elements): "
                + ", ".join(f"{_s} ({_e})" for _s, _e in zip(_not["gene_symbol"], _not["elements"]))
            ),
        ]
    )

    return


@app.cell
def orphan_host_gene_day2_expression(
    elements,
    genes,
    headline,
    host_gene_overlaps,
    house_style,
    mo,
    np,
    pd,
    plt,
):
    # genic targeting elements with no host-gene pair: they sit only in genes TAP-seq does not read out
    _orphans = elements[
        (elements["type"] == "targeting")
        & (elements["element_location"] == "genic")
        & ~elements.index.isin(host_gene_overlaps["grna_target"])
    ]
    _by_chr = (
        _orphans[["chr", "start", "end", "genomic_element"]].rename_axis("element").reset_index()
        .merge(genes.loc[~genes["readout"], ["symbol", "gene_type", "gene_chr", "gene_start", "gene_end"]]
               .rename_axis("gene_id").reset_index(), left_on="chr", right_on="gene_chr")
    )
    _overlaps = _by_chr[(_by_chr["start"] < _by_chr["gene_end"]) & (_by_chr["end"] > _by_chr["gene_start"])]

    # day-2 pseudobulks of the 10x multiome time course (5 bioreps), raw counts by gene symbol
    _pb = pd.read_csv(
        "/Users/emattei/GitHub/broad-nnfc-cmo-multiome/results/10X_multiome_5_timepoints/gene_trajectories/pseudobulk_counts.tsv.gz",
        sep="\t", index_col="gene",
    )
    _pb = _pb.groupby(level=0).sum()
    _cpm = (_pb / _pb.sum() * 1e6).filter(regex=r"^d2_")
    _min_cpm, _min_reps = 1, 3  # expressed: at least 1 CPM in at least 3 of the 5 day-2 bioreps
    _day2 = _cpm.reindex(_overlaps["symbol"])

    # one row per element and the non-readout gene it sits in
    orphan_host_genes = _overlaps[["element", "genomic_element", "gene_id", "symbol", "gene_type"]].assign(
        day2_cpm=_day2.mean(axis=1).to_numpy(),
        expressed=(_day2 >= _min_cpm).sum(axis=1).ge(_min_reps).to_numpy(),
        in_pseudobulk=_overlaps["symbol"].isin(_cpm.index).to_numpy(),
    )
    # per element: its most expressed host gene
    _per_element = (
        orphan_host_genes.groupby("element")
        .agg(day2_cpm=("day2_cpm", "max"), expressed=("expressed", "any"), measured=("in_pseudobulk", "any"))
        .reindex(_orphans.index)
    )
    _no_gene = int(_per_element["measured"].isna().sum())
    _unmeasured = int((_per_element["measured"] == False).sum())
    _shown = _per_element["day2_cpm"].dropna()

    _bins = np.logspace(-1, 4, 26)
    _fig, _ax = plt.subplots(figsize=(7.5, 3.6))
    _fig.subplots_adjust(left=0.11, right=0.95, bottom=0.15, top=0.76)
    _ax.hist(np.clip(_shown, _bins[0], _bins[-1]), bins=_bins, color="#006BA2", linewidth=0)
    _ax.set_xscale("log")
    _ax.axvline(_min_cpm, color="0.1", linewidth=1, linestyle="--")
    _ax.annotate(f"{_min_cpm} CPM", (_min_cpm, 1), xycoords=("data", "axes fraction"),
                 xytext=(4, -9), textcoords="offset points", fontsize=8, color="0.1")
    house_style(_ax)
    _ax.set(xlabel="Day-2 CPM of the element's most expressed host gene (under 0.1 in the first bar)", ylabel="Elements")
    headline(
        _fig,
        f"{int(_per_element['expressed'].eq(True).sum())} of {len(_orphans)} elements sit in a gene expressed at day 2",
        f"Genic targeting elements in non-readout genes only; 10x multiome day-2 pseudobulks, expressed = ≥ {_min_cpm} CPM in ≥ {_min_reps} of 5 bioreps",
    )

    mo.vstack(
        [
            _fig,
            mo.md(
                f"**{len(_orphans)}** genic targeting elements sit only in non-readout genes: "
                f"**{orphan_host_genes['symbol'].nunique():,}** genes, "
                f"{len(orphan_host_genes):,} element-gene overlaps. "
                f"{_no_gene} elements overlap no gene in the annotation; "
                f"{_unmeasured} overlap only genes missing from the pseudobulk table."
            ),
            orphan_host_genes.groupby("gene_type")
            .agg(overlaps=("element", "size"), genes=("gene_id", "nunique"),
                 in_pseudobulk=("in_pseudobulk", "sum"), expressed=("expressed", "sum"))
            .sort_values("overlaps", ascending=False),
        ]
    )

    return


@app.cell
def orphan_elements(elements, host_gene_overlaps):
    # genic targeting elements that sit only in non-readout (and lowly expressed) genes: kept for later
    orphan_elements = elements.index[
        (elements["type"] == "targeting")
        & (elements["element_location"] == "genic")
        & ~elements.index.isin(host_gene_overlaps["grna_target"])
    ]

    return


@app.cell(hide_code=True)
def md_discovery(mo):
    mo.md(r"""
    ## Pairs: discovery

    Every element is tested against each readout gene whose TSS lies within 1 Mb of
    the element's midpoint, unless the pair is already a positive control or a
    host-gene pair. Only pairs of a **distal element** or an **enhancer**
    (`FDR_ELEMENTS`) whose gene has at least `MIN_GENE_UMI` (1) mean UMI per cell
    enter the multiple-testing correction; the threshold is fixed, the same on every
    day. The other pairs are tested, but `in_fdr` is `False` for them.
    """)


@app.cell
def discovery_pairs(
    elements,
    host_gene_pairs,
    mdata,
    np,
    pair_table,
    pd,
    positive_controls,
    readout_genes,
):
    MAX_DISTANCE = 1_000_000  # bases from the element's midpoint to the gene's TSS

    # every element with every readout gene on its chromosome, kept where the TSS is within MAX_DISTANCE
    _by_chr = (
        elements.rename_axis("grna_target")
        .reset_index()
        .merge(readout_genes.reset_index(), left_on="chr", right_on="gene_chr")
    )
    discovery_candidates = _by_chr[((_by_chr["start"] + _by_chr["end"]) // 2 - _by_chr["gene_tss"]).abs() <= MAX_DISTANCE]

    # a pair already tested as a positive control or a host gene is not tested again
    _taken = pd.MultiIndex.from_frame(pd.concat([positive_controls, host_gene_pairs])[["grna_target", "response_id"]])
    _new = ~pd.MultiIndex.from_frame(discovery_candidates[["grna_target", "response_id"]]).isin(_taken)
    discovery_pairs = pair_table(discovery_candidates[_new], "discovery", elements, readout_genes)

    # only pairs of a distal element or an enhancer, on a gene with at least MIN_GENE_UMI mean UMIs per cell,
    # enter the multiple-testing correction; the others are tested but kept out
    FDR_ELEMENTS = ["distal element", "enhancer"]
    MIN_GENE_UMI = 1  # mean UMIs per cell over all cells, the same on every day
    _gene_mean = pd.Series(
        np.asarray(mdata["gene"][:, readout_genes.index].X.mean(axis=0)).ravel(), index=readout_genes.index
    )
    discovery_pairs["gene_mean_umi"] = discovery_pairs["response_id"].map(_gene_mean).to_numpy()
    _element_ok = discovery_pairs["genomic_element"].isin(FDR_ELEMENTS).to_numpy()
    _expressed = (discovery_pairs["gene_mean_umi"] >= MIN_GENE_UMI).to_numpy()
    discovery_pairs["in_fdr"] = _element_ok & _expressed
    assert discovery_pairs["gene_mean_umi"].notna().all()
    assert discovery_pairs["in_fdr"].any(), f"no {FDR_ELEMENTS} pair on a gene with {MIN_GENE_UMI}+ mean UMIs"
    return (
        FDR_ELEMENTS,
        MAX_DISTANCE,
        MIN_GENE_UMI,
        discovery_candidates,
        discovery_pairs,
    )


@app.cell
def discovery_pairs_report(
    FDR_ELEMENTS,
    MIN_GENE_UMI,
    discovery_candidates,
    discovery_pairs,
    elements,
    host_gene_pairs,
    mo,
    pd,
    positive_controls,
):
    _element_ok = discovery_pairs["genomic_element"].isin(FDR_ELEMENTS).to_numpy()
    _expressed = (discovery_pairs["gene_mean_umi"] >= MIN_GENE_UMI).to_numpy()
    _paired = pd.concat([positive_controls, host_gene_pairs, discovery_pairs])["grna_target"]
    _unpaired = int((~elements.index.isin(_paired)).sum())

    mo.vstack(
        [
            mo.md(
                f"**{len(discovery_pairs):,} discovery pairs**: "
                f"{discovery_pairs['grna_target'].nunique():,} elements against "
                f"{discovery_pairs['response_id'].nunique()} readout genes. "
                f"**{int(discovery_pairs['in_fdr'].sum()):,}** enter the multiple-testing correction; "
                f"the other {int((~discovery_pairs['in_fdr']).sum()):,} are tested but do not: "
                f"{int((~_element_ok).sum()):,} are promoter, exon or intron pairs and "
                f"{int((_element_ok & ~_expressed).sum()):,} are on a gene below {MIN_GENE_UMI} mean UMI per cell. "
                f"{int(discovery_candidates.shape[0] - len(discovery_pairs)):,} pairs within 1 Mb are already positive "
                f"controls or host-gene pairs, and {_unpaired:,} elements have no pair of any type."
            ),
            discovery_pairs.groupby("genomic_element", observed=True).agg(
                pairs=("grna_target", "size"),
                elements=("grna_target", "nunique"),
                genes=("response_id", "nunique"),
                in_fdr=("in_fdr", "sum"),
            ),
        ]
    )


@app.cell(hide_code=True)
def md_pysceptre_inputs(mo):
    mo.md(r"""
    ## Inputs for pysceptre

    pysceptre takes plain arrays, not the MuData object:

    - `response_matrix`: genes × cells counts, here the readout genes only;
    - `gene_ids` and `cell_ids`: its row and column names, the genes and the
      barcodes. pysceptre is given `gene_ids` but never the barcodes: it works on
      positions, and `cell_ids` maps them back;
    - `grna_target_cells`: for each element, the positions of the cells carrying any
      of its guides;
    - `pairs`: the element–gene pairs from the three steps above.

    Cells are referred to by position, so the gene and guide matrices must list
    them in the same order.
    """)


@app.cell
def pysceptre_inputs(
    discovery_pairs,
    element_cells,
    elements,
    host_gene_pairs,
    mdata,
    pd,
    positive_controls,
    readout_genes,
):
    # pysceptre refers to cells by position, so both modalities must list them in the same order
    assert mdata["gene"].obs_names.equals(mdata["guide"].obs_names)

    cell_ids = mdata["gene"].obs_names  # barcodes: column i of response_matrix is cell_ids[i]
    gene_ids = list(readout_genes.index)  # genes: row i of response_matrix is gene_ids[i]
    response_matrix = mdata["gene"][:, gene_ids].X.T.tocsr()  # readout genes × cells

    grna_target_cells = {
        _target: element_cells.indices[element_cells.indptr[_i] : element_cells.indptr[_i + 1]]
        for _i, _target in enumerate(elements.index)
    }

    pairs = pd.concat([positive_controls, host_gene_pairs, discovery_pairs], ignore_index=True)
    pairs["in_fdr"] = pairs["in_fdr"].astype("boolean")  # set for discovery pairs only
    assert not pairs.duplicated(["grna_target", "response_id"]).any()
    return cell_ids, gene_ids, grna_target_cells, pairs, response_matrix


@app.cell
def pysceptre_inputs_report(
    cell_ids,
    gene_ids,
    grna_target_cells,
    mo,
    np,
    pairs,
    response_matrix,
):
    mo.vstack(
        [
            mo.md(
                f"- `response_matrix`: {response_matrix.shape[0]} readout genes × "
                f"{response_matrix.shape[1]:,} cells, {response_matrix.nnz:,} nonzero\n"
                f"- `gene_ids`: its {len(gene_ids)} rows, versioned Ensembl ids (symbols in `readout_genes`)\n"
                f"- `cell_ids`: its {len(cell_ids):,} columns, the barcodes, e.g. `{cell_ids[0]}`\n"
                f"- `grna_target_cells`: {len(grna_target_cells):,} elements, a median of "
                f"{np.median([len(_c) for _c in grna_target_cells.values()]):,.0f} cells each, as "
                "positions in `cell_ids`\n"
                f"- `pairs`: {len(pairs):,}, no element–gene pair twice; `in_fdr` is set for the "
                f"discovery pairs only, {int(pairs['in_fdr'].sum()):,} of which enter the "
                "multiple-testing correction"
            ),
            pairs.groupby("pair_type", sort=False).agg(
                pairs=("grna_target", "size"),
                elements=("grna_target", "nunique"),
                genes=("response_id", "nunique"),
            ),
        ]
    )


@app.cell(hide_code=True)
def md_pairwise_qc(mo):
    mo.md(r"""
    ## Pairwise QC

    A pair can be tested only if its gene is detected in enough cells on both
    sides: at least 20 **treated** cells (carrying any of the element's guides) and
    90,000 **control** cells (all the other cells) with a nonzero count. sceptre's
    defaults are 7 and 7. These are day 0's cuts: there the readout genes split at
    about 100,000 nonzero control cells, and the control cut sat in the gap. We keep
    the same cuts on every day, so the days compare. pysceptre's power check applies
    this itself; discovery expects pairs that already pass, so we apply it here, with
    the same function, to every pair.
    """)


@app.cell
def pairwise_qc(
    gene_ids,
    grna_target_cells,
    pairs,
    pysceptre,
    response_matrix,
):
    N_NONZERO_TRT, N_NONZERO_CNTRL = 20, 90_000

    # the function pysceptre's power check uses; control cells are all the others (high MOI)
    pairs_qc = pysceptre.pipeline.power.annotate_pairwise_qc(
        pairs,
        response_matrix,
        gene_ids,
        grna_target_cells,
        response_matrix.shape[1],
        n_nonzero_trt_thresh=N_NONZERO_TRT,
        n_nonzero_cntrl_thresh=N_NONZERO_CNTRL,
    )
    return N_NONZERO_CNTRL, N_NONZERO_TRT, pairs_qc


@app.cell
def pairwise_qc_report(
    N_NONZERO_TRT,
    gene_ids,
    mo,
    np,
    pairs_qc,
    pd,
    response_matrix,
):
    _summary = pairs_qc.groupby("pair_type", sort=False).agg(
        pairs=("pass_qc", "size"),
        pass_qc=("pass_qc", "sum"),
    )
    _summary["fail_qc"] = _summary["pairs"] - _summary["pass_qc"]
    _summary["pass_qc_pct"] = (100 * _summary["pass_qc"] / _summary["pairs"]).round(1)

    # where the failures come from: the share of cells in which each gene is detected
    _detected = pd.Series(
        100 * np.diff(response_matrix.indptr) / response_matrix.shape[1], index=gene_ids, name="cells_detected_pct"
    )
    _by_gene = (
        pairs_qc.groupby(["response_id", "gene_symbol"])
        .agg(pairs=("pass_qc", "size"), fail_qc=("pass_qc", lambda _p: int((~_p).sum())))
        .reset_index("gene_symbol")
        .join(_detected)
    )
    _failing = _by_gene["fail_qc"] > 0
    _fails = pairs_qc.loc[~pairs_qc["pass_qc"]]

    mo.vstack(
        [
            mo.md(
                f"**{int(pairs_qc['pass_qc'].sum()):,} of {len(pairs_qc):,} pairs pass**; "
                f"{len(_fails):,} fail. "
                f"{int((pairs_qc['pass_qc'] & pairs_qc['in_fdr'].fillna(False)).sum()):,} discovery pairs "
                "that pass enter the multiple-testing correction."
            ),
            _summary,
            mo.md(
                f"{'Every' if (_fails['n_nonzero_trt'] < N_NONZERO_TRT).all() else 'Not every'} failure is "
                f"on the treated side, and they fall on {int(_failing.sum())} of {len(gene_ids)} genes. "
                f"Those genes are detected in a median "
                f"{_by_gene.loc[_failing, 'cells_detected_pct'].median():.1f}% of cells, against "
                f"{_by_gene.loc[~_failing, 'cells_detected_pct'].median():.0f}% for the genes whose pairs "
                "all pass."
            ),
        ]
    )


@app.cell(hide_code=True)
def md_pairwise_qc_scatter(mo):
    mo.md(r"""
    ### Treated against control cells, pair by pair

    Each pair's two counts that the QC cuts on: the cells carrying the element's
    guides (treated) and all the other cells (control) that have a nonzero count of
    the pair's gene. A pair needs enough of each.
    """)


@app.cell
def pairwise_qc_scatter(
    N_NONZERO_CNTRL,
    N_NONZERO_TRT,
    mo,
    pairs_qc,
    plot_pairwise_qc,
):
    _fail = int((~pairs_qc["pass_qc"]).sum())
    _on_control = int((pairs_qc["n_nonzero_cntrl"] < N_NONZERO_CNTRL).sum())
    mo.vstack(
        [
            plot_pairwise_qc(
                pairs_qc,
                N_NONZERO_TRT,
                N_NONZERO_CNTRL,
                title=f"{_fail:,} pairs fail, "
                + (f"{_on_control:,} of them on the control cut" if _on_control else "all on the treated cut"),
                subtitle="Day 2: cells with a nonzero count of the pair's gene; log scales",
            ),
            mo.md(
                "One dot per pair. Treated: cells carrying any guide of the pair's element. Control: all the other cells. "
                "Each axis counts only the cells with a nonzero count of the pair's gene. "
                f"Dashed lines: the cuts, {N_NONZERO_TRT} treated and {N_NONZERO_CNTRL} control cells; "
                "a pair below either line fails."
            ),
        ]
    )


@app.cell
def md_covariates(mo):
    mo.md(r"""
    ## Covariates

    pysceptre tests each pair with a regression, so whatever else moves a gene's
    count in a cell goes in as a covariate. We use sceptre's own high-MOI design,
    each count as a log:

    - **sequencing depth**: the cell's UMIs and genes detected over the readout
      genes, the response matrix, as sceptre computes them (R's run did the same);
    - **guide load**: the cell's guide UMIs and guides detected (every guide with a
      UMI, assigned or not).

    To these we add the **channel**. Each channel is its own library and sequencing
    run, and channels sit inside replicates, so the channel term also covers the
    differences between replicates. sceptre's automatic formula drops any factor
    with 15 or more levels, so we add the channel by hand: one column per channel
    but the first, which the intercept stands for.

    pysceptre takes the design as a plain matrix, `covariate_matrix`: one row per
    cell, in `cell_ids` order, intercept included.
    """)


@app.cell
def covariates(cell_ids, mdata, np, pd, response_matrix):
    _guides = mdata["guide"].obs.loc[cell_ids]

    # sceptre's high-MOI covariates, in its order, the gene counts over the readout genes only, as sceptre
    # computes them from its response matrix; every cell has at least one of each, so no log(x + 1)
    covariates = pd.DataFrame(
        {
            "log_response_n_nonzero": np.log(np.diff(response_matrix.tocsc().indptr).astype(float)),
            "log_response_n_umis": np.log(np.asarray(response_matrix.sum(axis=0), dtype=float).ravel()),
            "log_grna_n_nonzero": np.log(_guides["n_guides_detected"].to_numpy(dtype=float)),
            "log_grna_n_umis": np.log(_guides["total_guide_umis"].to_numpy(dtype=float)),
            "channel": mdata.obs.loc[cell_ids, "channel_name"].astype(str).to_numpy(),
        },
        index=cell_ids,
    )
    # one column per channel but the first, which the intercept stands for
    _channels = pd.get_dummies(covariates["channel"], prefix="channel", drop_first=True, dtype=float)
    _logs = covariates.drop(columns="channel")

    covariate_matrix = np.column_stack([np.ones(len(cell_ids)), _logs.to_numpy(), _channels.to_numpy()])
    covariate_names = ["intercept", *_logs.columns, *_channels.columns]
    return covariate_matrix, covariate_names, covariates


@app.cell
def covariates_report(
    cell_ids,
    covariate_matrix,
    covariate_names,
    covariates,
    mdata,
    mo,
    np,
):
    _logs = covariates.drop(columns="channel")
    _n_channels = len(covariate_names) - 1 - _logs.shape[1]  # the columns after the intercept and logs
    _rank = np.linalg.matrix_rank(covariate_matrix)

    mo.vstack(
        [
            mo.md(
                f"`covariate_matrix`: {covariate_matrix.shape[0]:,} cells × {covariate_matrix.shape[1]} columns, "
                f"the intercept, {_logs.shape[1]} log counts and {_n_channels} channel columns "
                f"(reference channel `{sorted(covariates['channel'].unique())[0]}`). "
                + (
                    "Full rank: no column is a combination of the others."
                    if _rank == covariate_matrix.shape[1]
                    else f"**Rank {_rank} of {covariate_matrix.shape[1]}**: some column is a combination of others."
                )
                + "\n\nMedian per cell, by replicate:"
            ),
            np.exp(_logs)
            .set_axis(["readout genes detected", "readout UMIs", "guides detected", "guide UMIs"], axis=1)
            .groupby(mdata.obs.loc[cell_ids, "replicate"].astype(str).to_numpy())
            .median()
            .round()
            .astype(int)
            .rename_axis("replicate"),
        ]
    )


@app.cell(hide_code=True)
def md_gene_fit_check(mo):
    mo.md(r"""
    ### Check: are the gene fits degenerate?

    On day 0, the first calibration run warned that 80 of 208 gene fits had a numerically
    rank-deficient design: the smallest eigenvalue of the weighted covariate
    cross-product sits within roundoff of zero, so statistics built from it are
    unreliable. pysceptre flags a fit when that eigenvalue is at most the largest
    × the number of covariates × machine epsilon.

    Twelve tested genes, spread across the expression range, fitted four ways:
    the current design (five covariates and one dummy per channel but the first), without the
    channel dummies, with replicate dummies instead, all in one job; and the
    current design again with `N_JOBS` workers, as the calibration fits them.

    On a Mac pysceptre runs parallel jobs as threads (Linux forks processes).
    On day 0 the threaded run gave the same coefficients and theta, bit for bit, but
    negative eigenvalues, which a weighted cross-product cannot have: the
    precomputation was not safe to run in several threads at once. The degenerate
    fits were that, not the design.
    """)


@app.cell
def gene_fit_check(
    N_JOBS,
    cell_ids,
    covariate_matrix,
    covariate_names,
    gene_ids,
    genes,
    mdata,
    np,
    pairs_qc,
    pd,
    pysceptre,
    response_matrix,
):
    # twelve genes of the pairs that pass QC, evenly spaced by mean UMIs per cell
    _mean = pd.Series(np.asarray(response_matrix.sum(axis=1)).ravel() / response_matrix.shape[1], index=gene_ids)
    _tested = _mean[pd.unique(pairs_qc.loc[pairs_qc["pass_qc"], "response_id"])].sort_values()
    _pick = _tested.index[np.linspace(0, len(_tested) - 1, 12).round().astype(int)]
    _rows = pd.Index(gene_ids).get_indexer(_pick).tolist()

    _base = [_i for _i, _n in enumerate(covariate_names) if not _n.startswith("channel_")]
    _replicate = pd.get_dummies(mdata.obs.loc[cell_ids, "replicate"].astype(str), drop_first=True).to_numpy(dtype=float)
    _designs = {
        "channel": covariate_matrix,
        "none": covariate_matrix[:, _base],
        "replicate": np.hstack([covariate_matrix[:, _base], _replicate]),
    }

    # the calibration's own call: one shared outer-product array, N_JOBS workers
    _runs = {_name: (_z, 1) for _name, _z in _designs.items()} | {f"channel, {N_JOBS} jobs": (covariate_matrix, N_JOBS)}

    _rows_out = []
    for _name, (_z, _jobs) in _runs.items():
        _fits = pysceptre.pipeline.discovery.fit_all_genes(
            response_matrix,
            list(_pick),
            _z,
            gene_rows=_rows,
            batch_width=1,
            n_jobs=_jobs,
            x_outer_flat_shared=pysceptre.glm.irls.x_outer_flat(_z) if _jobs > 1 else None,
        )
        _flags = pysceptre.pipeline.discovery.summarize_gene_fits(_fits)
        for _g, _fit in _fits.items():
            _rows_out.append(
                {
                    "design": _name,
                    "covariates": _z.shape[1],
                    "jobs": _jobs,
                    "gene": genes.loc[_g, "symbol"],
                    "mean_umi": _mean[_g],
                    "eig_ratio": _fit.min_eigenvalue / _fit.max_eigenvalue,
                    "singular": _g in _flags["singular_design"],
                    "glm_converged": bool(_fit.glm_converged),
                    "theta_fallback": _g in _flags["theta_fallback"],
                }
            )
    gene_fit_check = pd.DataFrame(_rows_out)
    return (gene_fit_check,)


@app.cell
def gene_fit_check_report(N_JOBS, gene_fit_check, mo):
    _bad = gene_fit_check["singular"] | gene_fit_check["theta_fallback"] | ~gene_fit_check["glm_converged"]
    _eig = gene_fit_check.pivot(index="gene", columns="design", values="eig_ratio")
    _jobs_match = (_eig["channel"] == _eig[f"channel, {N_JOBS} jobs"]).all()
    mo.md(
        (
            "**Nothing to worry about in the fits.** "
            if not _bad.any() and _jobs_match
            else "**Check the fits.** "
        )
        + f"Across {gene_fit_check['gene'].nunique()} genes and {gene_fit_check['design'].nunique()} designs, "
        f"{int(_bad.sum())} fits are singular, unconverged or on the theta fallback; "
        f"{N_JOBS} jobs {'match' if _jobs_match else 'do not match'} 1 job exactly."
    )

    return


@app.cell
def md_calibration(mo):
    mo.md(r"""
    ## Calibration check

    Before testing real pairs, we ask whether the test invents effects. pysceptre
    builds fake targets out of control guides, as many guides per fake target as a
    median element has, pairs them with readout genes, and runs exactly the test the
    discovery run will use. No fake target is real, so the p-values should be
    uniform between 0 and 1, and almost nothing should pass the multiple-testing
    correction. Too many small p-values mean the test, with these covariates and
    settings, would call false hits in discovery too.

    The check doesn't set anything for discovery: it is only meaningful if both runs
    get the same settings, so they are defined once here. We run it twice, with two
    kinds of control guide:

    - **non-targeting**: guides with no site in the genome;
    - **safe-targeting**: guides that cut or bind the genome, but away from every
      element. A safe-targeting guide close enough to a gene to repress it would show
      up as a real effect, not as noise.
    """)


@app.cell
def run_settings():
    SIDE = "both"  # two-sided: decreases and increases
    SEED = 1
    N_JOBS = 8  # parallel jobs
    return N_JOBS, SEED, SIDE


@app.cell
def thresholds():
    FDR = 0.2  # Benjamini-Hochberg level, the DC-TAP-seq paper's, for the calibration and for discovery
    MIN_EFFECT = 0.15  # a hit also changes the gene by at least 15%: the power analysis's reference effect
    return FDR, MIN_EFFECT


@app.cell
def calibration_settings(assignment, elements, guide_cells, guides, pairs_qc):
    # R's defaults: as many pairs as discovery will test, and the median element's number of guides
    _tested = pairs_qc["pair_type"] == "discovery"
    N_CALIBRATION_PAIRS = int((pairs_qc["pass_qc"] & _tested).sum())
    PASS_QC_RATE = N_CALIBRATION_PAIRS / int(_tested.sum())
    CALIBRATION_GROUP_SIZE = int(elements["guides"].median())

    # non-targeting guides that move one gene on their own, each reused in ~20 fake targets: on day 0, 12 of the
    # 14 calibration hits. TSS_1927 binds POLDIP2's promoter; for the others no site has been found yet. See
    # NON_TARGETING_GUIDES_TO_CHECK.md of v3, archived in ~/GitHub/broad-nnfc-hiPSC-to-EC_archive/2026-12-07/analyses/2026-12-04_guide_design_v3/
    EXCLUDED_CONTROL_GUIDES = [
        "240913_EC_TAPseq_TSS_1927",  # POLDIP2
        "240913_EC_TAPseq_TSS_5175",  # DDX56
        "240913_EC_TAPseq_TSS_5387",  # KIFC2
        "240913_EC_TAPseq_TSS_5336",  # PIF1
        "240913_EC_TAPseq_TSS_5087",  # TOP2A
    ]
    control_guide_cells = {
        _kind: {
            _g: _c for _g, _c in guide_cells(_kind, guides, assignment.assigned).items() if _g not in EXCLUDED_CONTROL_GUIDES
        }
        for _kind in ("non-targeting", "safe-targeting")
    }
    assert sum(_g in _cells for _cells in control_guide_cells.values() for _g in EXCLUDED_CONTROL_GUIDES) == 0
    assert all(_g in guides.index for _g in EXCLUDED_CONTROL_GUIDES)
    return (
        CALIBRATION_GROUP_SIZE,
        EXCLUDED_CONTROL_GUIDES,
        N_CALIBRATION_PAIRS,
        PASS_QC_RATE,
        control_guide_cells,
    )


@app.cell
def calibration_settings_report(
    CALIBRATION_GROUP_SIZE,
    EXCLUDED_CONTROL_GUIDES,
    FDR,
    MIN_EFFECT,
    N_CALIBRATION_PAIRS,
    PASS_QC_RATE,
    SIDE,
    control_guide_cells,
    mo,
    np,
):
    mo.md(
        f"- `SIDE` = `{SIDE}`, `moi=\"high\"`: each fake target against every other cell\n"
        f"- `FDR` = {FDR}: the Benjamini-Hochberg level, here and in discovery\n"
        f"- `MIN_EFFECT` = {MIN_EFFECT:.0%}: a hit must also move the gene by at least this much, |fold change − 1|\n"
        f"- **{N_CALIBRATION_PAIRS:,}** calibration pairs, as many as the discovery pairs that pass QC "
        f"({PASS_QC_RATE:.1%} of them)\n"
        f"- **{CALIBRATION_GROUP_SIZE}** guides per fake target, the median element's\n"
        + "\n".join(
            f"- {_kind}: {len(_cells):,} guides, a median of "
            f"{np.median([len(_c) for _c in _cells.values()]):.0f} cells each"
            for _kind, _cells in control_guide_cells.items()
        )
        + f"\n- left out of the controls: {len(EXCLUDED_CONTROL_GUIDES)} non-targeting guides that move a gene "
        "on their own (`EXCLUDED_CONTROL_GUIDES`)"
    )


@app.cell
def calibration_nt(
    CALIBRATION_GROUP_SIZE,
    N_CALIBRATION_PAIRS,
    N_JOBS,
    N_NONZERO_CNTRL,
    N_NONZERO_TRT,
    PASS_QC_RATE,
    SEED,
    SIDE,
    control_guide_cells,
    covariate_matrix,
    gene_ids,
    pysceptre,
    response_matrix,
):
    calibration_nt = pysceptre.run_calibration_check(
        response_matrix,
        gene_ids,
        covariate_matrix,
        control_guide_cells["non-targeting"],
        n_calibration_pairs=N_CALIBRATION_PAIRS,
        calibration_group_size=CALIBRATION_GROUP_SIZE,
        n_nonzero_trt_thresh=N_NONZERO_TRT,
        n_nonzero_cntrl_thresh=N_NONZERO_CNTRL,
        pass_qc_rate=PASS_QC_RATE,
        side=SIDE,
        moi="high",
        seed=SEED,
        n_jobs=N_JOBS,
    )
    return (calibration_nt,)


@app.cell(hide_code=True)
def calibration_nt_report(FDR, MIN_EFFECT, calibration_nt, mo, stats):
    _q = stats.false_discovery_control(calibration_nt["p_value"], method="bh")
    mo.md(
        f"**non-targeting**: {len(calibration_nt):,} pairs tested, "
        f"{calibration_nt['grna_target'].nunique():,} fake targets. "
        f"{(calibration_nt['p_value'] < 0.05).mean():.1%} have p < 0.05 (5% expected); "
        f"**{int((_q < FDR).sum())}** pass Benjamini-Hochberg at {FDR} (0 expected). "
        f" Of these, **{int(((_q < FDR) & ((calibration_nt["fold_change"] - 1).abs() >= MIN_EFFECT)).sum())}** "
        f"change the gene by at least {MIN_EFFECT:.0%}, the call discovery will make."
    )


@app.cell
def calibration_safe(
    CALIBRATION_GROUP_SIZE,
    N_CALIBRATION_PAIRS,
    N_JOBS,
    N_NONZERO_CNTRL,
    N_NONZERO_TRT,
    PASS_QC_RATE,
    SEED,
    SIDE,
    control_guide_cells,
    covariate_matrix,
    gene_ids,
    pysceptre,
    response_matrix,
):
    calibration_safe = pysceptre.run_calibration_check(
        response_matrix,
        gene_ids,
        covariate_matrix,
        control_guide_cells["safe-targeting"],
        n_calibration_pairs=N_CALIBRATION_PAIRS,
        calibration_group_size=CALIBRATION_GROUP_SIZE,
        n_nonzero_trt_thresh=N_NONZERO_TRT,
        n_nonzero_cntrl_thresh=N_NONZERO_CNTRL,
        pass_qc_rate=PASS_QC_RATE,
        side=SIDE,
        moi="high",
        seed=SEED,
        n_jobs=N_JOBS,
    )
    return (calibration_safe,)


@app.cell(hide_code=True)
def calibration_safe_report(FDR, MIN_EFFECT, calibration_safe, mo, stats):
    _q = stats.false_discovery_control(calibration_safe["p_value"], method="bh")
    mo.md(
        f"**safe-targeting**: {len(calibration_safe):,} pairs tested, "
        f"{calibration_safe['grna_target'].nunique():,} fake targets. "
        f"{(calibration_safe['p_value'] < 0.05).mean():.1%} have p < 0.05 (5% expected); "
        f"**{int((_q < FDR).sum())}** pass Benjamini-Hochberg at {FDR} (0 expected). "
        f" Of these, **{int(((_q < FDR) & ((calibration_safe["fold_change"] - 1).abs() >= MIN_EFFECT)).sum())}** "
        f"change the gene by at least {MIN_EFFECT:.0%}, the call discovery will make."
    )


@app.cell
def md_calibration_hits(mo):
    mo.md(r"""
    ### Which guide makes a non-targeting hit?

    A fake target is 15 non-targeting guides pooled. If one of them really acts on
    the gene it is paired with, the hit is a real effect, not a failure of the test.
    For each hit, the gene's expression in each guide's cells, relative to all
    cells (UMIs scaled by each cell's gene UMIs): a guide near 1 does nothing, a
    guide far from 1 carries the effect.
    """)


@app.cell
def calibration_hits(
    FDR,
    MIN_EFFECT,
    calibration_nt,
    cell_ids,
    control_guide_cells,
    gene_ids,
    mdata,
    np,
    pd,
    readout_genes,
    response_matrix,
    stats,
):
    _q = stats.false_discovery_control(calibration_nt["p_value"], method="bh")
    calibration_hit_pairs = calibration_nt.loc[_q < FDR].sort_values("p_value")
    _depth = mdata["gene"].obs.loc[cell_ids, "total_counts"].to_numpy()
    _depth = _depth / np.median(_depth)

    _rows, calibration_hit_tops = [], []
    for _pair in calibration_hit_pairs.itertuples():
        _gene = readout_genes.loc[_pair.response_id, "symbol"]
        _expression = response_matrix[gene_ids.index(_pair.response_id)].toarray().ravel() / _depth
        _guides = _pair.grna_target.split("&")
        # a cell can carry several of the element's guides: count it once
        _element_cells = len(np.unique(np.concatenate([control_guide_cells["non-targeting"][_g] for _g in _guides])))
        _fold = {_g: _expression[control_guide_cells["non-targeting"][_g]].mean() / _expression.mean() for _g in _guides}
        # the guide furthest from 1 on a log scale
        _top = max(_guides, key=lambda _g: abs(np.log2(max(_fold[_g], 1e-3))))
        _hit = {"gene": _gene, "pair_fold_change": _pair.fold_change, "p_value": _pair.p_value, "element_cells": _element_cells,
                "above_min_effect": abs(_pair.fold_change - 1) >= MIN_EFFECT}
        calibration_hit_tops.append({**_hit, "guides": _guides, "top_guide": _top, "top_guide_fold_change": _fold[_top]})
        _rows += [{**_hit, "guide": _g, "guide_fold_change": _fold[_g]} for _g in _guides]
    calibration_hit_guides = pd.DataFrame(
        _rows, columns=["gene", "pair_fold_change", "p_value", "element_cells", "above_min_effect", "guide", "guide_fold_change"]
    )
    return calibration_hit_guides, calibration_hit_pairs, calibration_hit_tops


@app.cell
def calibration_hits_report(
    FDR,
    MIN_EFFECT,
    calibration_hit_guides,
    calibration_hit_pairs,
    calibration_hit_tops,
    mo,
    pd,
):
    # day-2 expression of each hit gene in the 10x multiome time course: CPM, mean of the 5 day-2 bioreps
    _pb = pd.read_csv(
        "/Users/emattei/GitHub/broad-nnfc-cmo-multiome/results/10X_multiome_5_timepoints/gene_trajectories/pseudobulk_counts.tsv.gz",
        sep="\t", index_col="gene",
    )
    _pb = _pb.groupby(level=0).sum()
    _day2_cpm = (_pb / _pb.sum() * 1e6).filter(regex=r"^d2_").mean(axis=1)

    _hits = (
        pd.DataFrame(calibration_hit_tops, columns=["gene", "pair_fold_change", "above_min_effect", "top_guide", "top_guide_fold_change"])
        .assign(
            guides_median_fold_change=lambda d: d["gene"].map(calibration_hit_guides.groupby("gene")["guide_fold_change"].median()),
            multiome_day2_cpm=lambda d: d["gene"].map(_day2_cpm),
        )
        .round(2)
    )

    mo.vstack(
        [
            mo.md(
                f"**{len(calibration_hit_pairs)}** non-targeting pairs pass Benjamini-Hochberg at {FDR}, "
                f"**{int(((calibration_hit_pairs['fold_change'] - 1).abs() >= MIN_EFFECT).sum())}** of them by at least {MIN_EFFECT:.0%} "
                "(`above_min_effect`). Per hit, the guide that moves the gene most against the median of the element's guides, "
                "and the gene's day-2 expression in the 10x multiome (CPM):"
            ),
            _hits,
        ]
        if len(calibration_hit_pairs)
        else [mo.md(f"**0** non-targeting pairs pass Benjamini-Hochberg at {FDR}: no hit to trace to a guide.")]
    )

    return


@app.cell
def few_cell_drivers_report(
    calibration_hit_pairs,
    cell_ids,
    control_guide_cells,
    gene_ids,
    mdata,
    mo,
    np,
    pd,
    readout_genes,
    response_matrix,
):
    # few-cell drivers: does a hit's increase come from a handful of extreme cells?
    # excess = the group's depth-normalized expression above the all-cell mean; a hit is few-cell driven
    # when its top cells carry at least half of that excess. Decreases cannot be made by a few cells: n/a.
    mo.stop(calibration_hit_pairs.empty, mo.md("No calibration hit to check."))
    _TOP, _SHARE = 3, 0.5
    _depth = mdata["gene"].obs.loc[cell_ids, "total_counts"].to_numpy()
    _depth = _depth / np.median(_depth)
    _rows = []
    for _pair in calibration_hit_pairs.itertuples():
        _y = response_matrix[gene_ids.index(_pair.response_id)].toarray().ravel() / _depth
        _cells = np.unique(np.concatenate([control_guide_cells["non-targeting"][_g] for _g in _pair.grna_target.split("&")]))
        _v = np.sort(_y[_cells])[::-1]
        _base = _y.mean()
        _excess = _v.sum() - len(_v) * _base
        _rows.append(
            {
                "gene": readout_genes.loc[_pair.response_id, "symbol"],
                "pair_fold_change": _pair.fold_change,
                "cells": len(_v),
                "gene_mean": _base,
                "fold_change_raw": _v.mean() / _base,
                f"fold_change_without_top_{_TOP}": _v[_TOP:].mean() / _base,
                f"top_{_TOP}_cells": np.round(_v[:_TOP], 1).tolist(),
                f"top_{_TOP}_share_of_excess": (_v[:_TOP] - _base).sum() / _excess
                if _pair.fold_change > 1 and _excess > 0
                else np.nan,
            }
        )
    _drivers = pd.DataFrame(_rows)
    _drivers["few_cell_driven"] = _drivers[f"top_{_TOP}_share_of_excess"] >= _SHARE

    mo.vstack(
        [
            mo.md(
                f"**{int(_drivers['few_cell_driven'].sum())} of {len(_drivers)}** calibration hits are driven by a few cells: "
                f"their top {_TOP} cells carry at least {_SHARE:.0%} of the group's expression above the gene's all-cell mean "
                "(depth-normalized UMIs; `fold_change_raw` has no covariates, `pair_fold_change` is the model's)."
            ),
            _drivers.round(2),
        ]
    )

    return


@app.cell
def md_power_check(mo):
    mo.md(r"""
    ## Power check

    The calibration asked whether the test invents effects; the power check asks
    whether it finds the ones it should. It tests two kinds of positive control,
    each expected to have a negative effect on its gene, and reports them apart:

    - the pairs the design names: promoters and validated enhancers against their
      genes;
    - the host-gene pairs: each element inside a gene's body against that gene.

    The settings are the calibration's, and will be discovery's. Pairs that fail QC
    are reported, not dropped: dropping them would hide the controls the screen had
    too few cells to test.
    """)


@app.cell
def power_check(
    N_JOBS,
    N_NONZERO_CNTRL,
    N_NONZERO_TRT,
    SEED,
    SIDE,
    covariate_matrix,
    gene_ids,
    grna_target_cells,
    host_gene_pairs,
    pd,
    positive_controls,
    pysceptre,
    response_matrix,
):
    # the design's positive controls, and the host-gene pairs
    _controls = pd.concat([positive_controls, host_gene_pairs], ignore_index=True)

    power_check = pysceptre.run_power_check(
        response_matrix,
        gene_ids,
        covariate_matrix,
        grna_target_cells,
        positive_control_pairs=_controls[["response_id", "grna_target"]],
        n_nonzero_trt_thresh=N_NONZERO_TRT,
        n_nonzero_cntrl_thresh=N_NONZERO_CNTRL,
        side=SIDE,
        moi="high",
        seed=SEED,
        n_jobs=N_JOBS,
    ).merge(
        _controls[["grna_target", "response_id", "gene_symbol", "pair_type", "genomic_element"]],
        on=["grna_target", "response_id"],
    )
    # p < 0.05 uncorrected, as in sceptre's power check; empty where the pair failed QC and was not tested
    power_check.insert(
        power_check.columns.get_loc("p_value") + 1,
        "significant",
        power_check["p_value"].lt(0.05).astype("boolean").where(power_check["pass_qc"]),
    )
    return (power_check,)


@app.cell(hide_code=True)
def power_check_report(mo, np, power_check):
    _tested = power_check[power_check["pass_qc"]]
    _knockdown = (_tested["significant"] & (_tested["fold_change"] < 1)).astype(bool)
    # the design's exon controls sit far from the TSS, where CRISPRi is not expected to work: reported apart
    _label = np.where(
        _tested["pair_type"].eq("host_gene"),
        "host-gene pairs",
        np.where(
            _tested["genomic_element"].isin(["promoter", "enhancer"]),
            "positive-control promoters and enhancers",
            "positive-control " + _tested["genomic_element"].astype(str) + "s",
        ),
    )

    _by = ["pair_type", "genomic_element"]
    _summary = (
        power_check.assign(failed_qc=~power_check["pass_qc"].astype(bool))
        .groupby(_by, observed=True, sort=False)
        .agg(failed_qc=("failed_qc", "sum"), tested=("pass_qc", "sum"))
        .join(
            _tested.assign(negative_effect=_knockdown.to_numpy())
            .groupby(_by, observed=True, sort=False)
            .agg(
                negative_effect=("negative_effect", "sum"),
                median_effect_pct=("pct_change_es", "median"),  # pysceptre's % change in the gene
                median_fold_change=("fold_change", "median"),
            )
        )
        .assign(detected_pct=lambda _t: (100 * _t["negative_effect"] / _t["tested"]).round(1))
        .round({"median_effect_pct": 1, "median_fold_change": 3})
        .loc[:, ["failed_qc", "tested", "negative_effect", "detected_pct", "median_effect_pct", "median_fold_change"]]
    )
    _line = (
        f"**{len(_tested):,}** of {len(power_check):,} pairs pass QC and are tested. "
        + "; ".join(
            f"{_group}: **{int(_k.sum()):,}** of {len(_k):,} ({_k.mean():.0%}) have a negative effect at p < 0.05"
            for _group, _k in _knockdown.groupby(_label, sort=False)
        )
        + ". No multiple-testing correction, as in sceptre: these measure power, they are not discoveries."
    )

    mo.vstack([mo.md(_line), _summary])

    return


@app.cell(hide_code=True)
def power_check_controls_by_expression(
    gene_ids,
    headline,
    house_style,
    matplotlib,
    np,
    pd,
    plt,
    power_check,
    response_matrix,
    stats,
):
    def plot_effect_by_expression(pairs, title, subtitle):
        """Effect size against the gene's day-2 expression (TAP-seq mean UMIs per cell), dots coloured by
        genomic element, with smoothed marginals. The y range is shared by every tested power-check pair."""
        tested = power_check[power_check["pass_qc"]]
        mean_umi = pd.Series(np.asarray(response_matrix.sum(axis=1)).ravel() / response_matrix.shape[1], index=gene_ids)
        colors = {"promoter": "#DB444B", "enhancer": "#EBB434", "exon": "#0C0C0C", "intron": "#758D99"}  # fixed per element
        ylim = (np.floor(tested["pct_change_es"].min() / 10) * 10, np.ceil(tested["pct_change_es"].max() / 10) * 10)
        xgrid = np.logspace(*np.log10(tested["response_id"].map(mean_umi).agg(["min", "max"])), 200)
        ygrid = np.linspace(*ylim, 200)

        fig = plt.figure(figsize=(7.5, 5.6))
        grid = fig.add_gridspec(2, 2, width_ratios=(4, 1), height_ratios=(1, 4), left=0.11, right=0.95,
                                bottom=0.11, top=0.8, wspace=0.04, hspace=0.04)
        ax = fig.add_subplot(grid[1, 0])
        top = fig.add_subplot(grid[0, 0], sharex=ax)
        right = fig.add_subplot(grid[1, 1], sharey=ax)
        ax.axhline(0, color="0.1", linewidth=0.8)
        for element, part in pairs.groupby("genomic_element", observed=True, sort=False):
            x, y, c = part["response_id"].map(mean_umi), part["pct_change_es"], colors.get(element, "0.6")
            ax.scatter(x, y, s=10, linewidth=0, color=c, label=f"{element} ({len(part):,})")
            # marginals: a smoothed density per element (each integrates to 1, so small elements stay visible)
            if len(part) > 2 and y.std() > 0:
                top.plot(xgrid, stats.gaussian_kde(np.log10(x))(np.log10(xgrid)), color=c, linewidth=1.4)
                right.plot(stats.gaussian_kde(y)(ygrid), ygrid, color=c, linewidth=1.4)
        ax.set_xscale("log")
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        house_style(ax)
        ax.set(ylim=ylim, xlabel="Gene expression at day 2, mean UMIs per cell (log scale)", ylabel="Effect Size (%)")
        ax.legend(frameon=False, loc="lower right", fontsize=8, markerscale=2)
        for m in (top, right):
            m.axis("off")
        headline(fig, title, subtitle)
        return fig


    _pc = power_check[power_check["pass_qc"] & power_check["pair_type"].eq("positive_control")]
    plot_effect_by_expression(
        _pc,
        f"Positive controls cut their gene by a median {-_pc['pct_change_es'].median():.0f}%",
        f"Day 2: the design's positive-control pairs that pass QC ({len(_pc):,}), pysceptre % change in the gene",
    )

    return (plot_effect_by_expression,)


@app.cell(hide_code=True)
def power_check_host_genes_by_expression(
    plot_effect_by_expression,
    power_check,
):
    _host = power_check[power_check["pass_qc"] & power_check["pair_type"].eq("host_gene")]
    plot_effect_by_expression(
        _host,
        f"Host-gene pairs move their gene by a median {_host['pct_change_es'].median():.0f}%",
        f"Day 2: elements inside a readout gene's body, pairs that pass QC ({len(_host):,}), pysceptre % change",
    )

    return


@app.cell
def md_discovery_run(mo):
    mo.md(r"""
    ## Discovery

    The discovery pairs that passed QC, tested with the calibration's settings.
    Positive controls and host-gene pairs are the power check's.

    pysceptre returns a p-value per pair and corrects none of them, so the
    correction is ours, in the next cell.
    """)


@app.cell
def discovery_run(
    N_JOBS,
    SEED,
    SIDE,
    covariate_matrix,
    discovery_pairs,
    gene_ids,
    grna_target_cells,
    pairs_qc,
    pysceptre,
    response_matrix,
):
    # discovery_pairs, keeping those that pass QC
    _passing = pairs_qc.loc[pairs_qc["pass_qc"], ["grna_target", "response_id"]]
    _tested = discovery_pairs[["response_id", "grna_target"]].merge(_passing, on=["grna_target", "response_id"])

    # the calibration's settings: the check vouches only for a run made with them
    discovery_results = pysceptre.run_discovery_analysis(
        response_matrix,
        gene_ids,
        covariate_matrix,
        grna_target_cells,
        _tested,
        side=SIDE,
        moi="high",
        seed=SEED,
        n_jobs=N_JOBS,
    )
    return (discovery_results,)


@app.cell
def md_discovery_table(mo):
    mo.md(r"""
    ### Hits

    Each tested pair with its annotations, and a q-value from Benjamini-Hochberg at
    `FDR` (0.2, the DC-TAP-seq paper's level) over the pairs with `in_fdr`: distal
    elements and enhancers on genes with at least `MIN_GENE_UMI` mean UMI per cell.
    The other pairs keep their p-value but get no q-value. A hit is a pair with q
    below `FDR`; its fold change says whether the effect is negative (below 1) or
    positive (above 1).
    """)


@app.cell
def discovery_table(discovery_results, np, pairs_qc, stats):
    # pysceptre's results with each pair's annotations and QC counts
    discovery_table = discovery_results.merge(
        pairs_qc.drop(columns="pass_qc"), on=["grna_target", "response_id"], how="left", validate="one_to_one"
    )
    assert discovery_table["pair_type"].eq("discovery").all()  # only discovery pairs, each once
    assert discovery_table["p_value"].notna().all()

    # q-values only for the pairs in the correction (in_fdr): see discovery_pairs
    _in_fdr = discovery_table["in_fdr"].fillna(False).to_numpy(dtype=bool)
    discovery_table["q_value"] = np.nan
    discovery_table.loc[_in_fdr, "q_value"] = stats.false_discovery_control(
        discovery_table.loc[_in_fdr, "p_value"], method="bh"
    )
    return (discovery_table,)


@app.cell
def discovery_table_report(FDR, discovery_table, mo):
    _in_fdr = discovery_table["in_fdr"].fillna(False).to_numpy(dtype=bool)
    _hits = discovery_table.loc[discovery_table["q_value"] < FDR]
    _down = int((_hits["fold_change"] < 1).sum())

    mo.md(
        f"**{len(discovery_table):,} pairs tested.** Of the {int(_in_fdr.sum()):,} in the correction, "
        f"**{len(_hits)}** pass Benjamini-Hochberg at {FDR}: **{_down}** negative effects, "
        f"{len(_hits) - _down} positive."
    )

    return


@app.cell
def discovery_effect_by_distance(
    FDR,
    MAX_DISTANCE,
    discovery_table,
    headline,
    house_style,
    np,
    plt,
    stats,
):
    # pairs in the correction: effect against distance to the TSS, hits by direction
    _pairs = discovery_table[discovery_table["in_fdr"].fillna(False).to_numpy(dtype=bool)]
    _hit = (_pairs["q_value"] < FDR).to_numpy()
    _groups = {
        "not significant": (~_hit, "#B7C6CF"),
        "negative, significant": (_hit & (_pairs["fold_change"] < 1).to_numpy(), "#DB444B"),
        "positive, significant": (_hit & (_pairs["fold_change"] > 1).to_numpy(), "#006BA2"),
    }
    _kb = _pairs["distance_to_tss"].abs().to_numpy() / 1000
    _effect = _pairs["pct_change_es"].to_numpy()
    _xgrid = np.linspace(0, MAX_DISTANCE / 1000, 300)
    _ygrid = np.linspace(np.floor(_effect.min() / 10) * 10, np.ceil(_effect.max() / 10) * 10, 300)

    _fig = plt.figure(figsize=(7.5, 5.6))
    _grid = _fig.add_gridspec(2, 2, width_ratios=(4, 1), height_ratios=(1, 4), left=0.11, right=0.95,
                              bottom=0.11, top=0.8, wspace=0.04, hspace=0.04)
    _ax = _fig.add_subplot(_grid[1, 0])
    _top = _fig.add_subplot(_grid[0, 0], sharex=_ax)
    _right = _fig.add_subplot(_grid[1, 1], sharey=_ax)
    _ax.axhline(0, color="0.1", linewidth=0.8)
    for _label, (_mask, _color) in _groups.items():
        _ax.scatter(_kb[_mask], _effect[_mask], s=8 if _label == "not significant" else 16, linewidth=0,
                    color=_color, label=f"{_label} ({int(_mask.sum()):,})", zorder=1 if _label == "not significant" else 2)
        # marginals: a smoothed density per group (each integrates to 1, so the few hits stay visible)
        if _mask.sum() > 2:
            _top.plot(_xgrid, stats.gaussian_kde(_kb[_mask])(_xgrid), color=_color, linewidth=1.4)
            _right.plot(stats.gaussian_kde(_effect[_mask])(_ygrid), _ygrid, color=_color, linewidth=1.4)
    house_style(_ax)
    _ax.set(xlim=(_xgrid[0], _xgrid[-1]), ylim=(_ygrid[0], _ygrid[-1]),
            xlabel="Distance from the element to the gene's TSS (absolute), kb", ylabel="Effect Size (%)")
    _ax.legend(frameon=False, loc="lower right", fontsize=8, markerscale=1.5)
    for _m in (_top, _right):
        _m.axis("off")
    headline(
        _fig,
        f"{int(_hit.sum())} of {len(_pairs):,} pairs are hits",
        f"Day 2 discovery pairs in the correction (Benjamini-Hochberg at {FDR}), pysceptre % change in the gene",
    )
    _fig

    return


@app.cell
def discovery_outside_fdr_by_distance(
    FDR,
    MAX_DISTANCE,
    discovery_table,
    headline,
    house_style,
    np,
    plt,
    stats,
):
    # pairs outside the correction (genic elements, and genes under MIN_GENE_UMI): they have no q-value, so
    # Benjamini-Hochberg runs over these pairs alone, at the same FDR. Exploratory: not part of the discovery calls.
    _pairs = discovery_table[~discovery_table["in_fdr"].fillna(False).to_numpy(dtype=bool)]
    _hit = stats.false_discovery_control(_pairs["p_value"], method="bh") < FDR
    _groups = {
        "not significant": (~_hit, "#B7C6CF"),
        "negative, significant": (_hit & (_pairs["fold_change"] < 1).to_numpy(), "#DB444B"),
        "positive, significant": (_hit & (_pairs["fold_change"] > 1).to_numpy(), "#006BA2"),
    }
    _kb = _pairs["distance_to_tss"].abs().to_numpy() / 1000
    _effect = _pairs["pct_change_es"].to_numpy()
    _xgrid = np.linspace(0, MAX_DISTANCE / 1000, 300)
    _ygrid = np.linspace(np.floor(_effect.min() / 10) * 10, np.ceil(_effect.max() / 10) * 10, 300)

    _fig = plt.figure(figsize=(7.5, 5.6))
    _grid = _fig.add_gridspec(2, 2, width_ratios=(4, 1), height_ratios=(1, 4), left=0.11, right=0.95,
                              bottom=0.11, top=0.8, wspace=0.04, hspace=0.04)
    _ax = _fig.add_subplot(_grid[1, 0])
    _top = _fig.add_subplot(_grid[0, 0], sharex=_ax)
    _right = _fig.add_subplot(_grid[1, 1], sharey=_ax)
    _ax.axhline(0, color="0.1", linewidth=0.8)
    for _label, (_mask, _color) in _groups.items():
        _ax.scatter(_kb[_mask], _effect[_mask], s=8 if _label == "not significant" else 16, linewidth=0,
                    color=_color, label=f"{_label} ({int(_mask.sum()):,})", zorder=1 if _label == "not significant" else 2)
        # marginals: a smoothed density per group (each integrates to 1, so the few hits stay visible)
        if _mask.sum() > 2:
            _top.plot(_xgrid, stats.gaussian_kde(_kb[_mask])(_xgrid), color=_color, linewidth=1.4)
            _right.plot(stats.gaussian_kde(_effect[_mask])(_ygrid), _ygrid, color=_color, linewidth=1.4)
    house_style(_ax)
    _ax.set(xlim=(_xgrid[0], _xgrid[-1]), ylim=(_ygrid[0], _ygrid[-1]),
            xlabel="Distance from the element to the gene's TSS (absolute), kb", ylabel="Effect Size (%)")
    _ax.legend(frameon=False, loc="lower right", fontsize=8, markerscale=1.5)
    for _m in (_top, _right):
        _m.axis("off")
    headline(
        _fig,
        f"{int(_hit.sum())} of {len(_pairs):,} pairs outside the correction pass on their own",
        f"Day 2 discovery pairs not in the FDR set, Benjamini-Hochberg over these pairs alone at {FDR} (exploratory)",
    )
    _fig

    return


@app.cell
def discovery_outside_fdr_qq(
    discovery_table,
    elements,
    headline,
    host_gene_overlaps,
    house_style,
    np,
    plt,
):
    # QQ plot of the pairs outside the correction, by where the element sits; above the diagonal means more
    # small p-values than chance
    _pairs = discovery_table[~discovery_table["in_fdr"].fillna(False).to_numpy(dtype=bool)]
    _categories = {
        "inside non-readout genes": "#DB444B",
        "inside readout genes": "#EBB434",
        "outside genes": "#006BA2",
    }
    # by position alone: overlapping a readout gene's body, else genic (in a non-readout gene), else outside genes
    _category = np.select(
        [
            _pairs["grna_target"].isin(host_gene_overlaps["grna_target"]),
            _pairs["grna_target"].map(elements["element_location"]).eq("genic"),
        ],
        ["inside readout genes", "inside non-readout genes"],
        "outside genes",
    )

    _fig, _ax = plt.subplots(figsize=(6.5, 5.6))
    _fig.subplots_adjust(left=0.12, right=0.95, bottom=0.11, top=0.8)
    _top = 0
    for _name, _color in _categories.items():
        _p = np.sort(_pairs.loc[_category == _name, "p_value"].to_numpy())
        if len(_p) == 0:
            continue
        _expected = -np.log10((np.arange(1, len(_p) + 1) - 0.5) / len(_p))
        _ax.plot(_expected, -np.log10(_p), color=_color, linewidth=1.6, label=f"{_name} ({len(_p):,} pairs)")
        _top = max(_top, _expected.max())
    _ax.plot([0, _top], [0, _top], color="0.1", linewidth=0.8, linestyle="--")
    house_style(_ax)
    _ax.set(xlabel="Expected −log10 p (uniform)", ylabel="Observed −log10 p")
    _ax.legend(frameon=False, loc="upper left", fontsize=8)
    headline(
        _fig,
        "Pairs outside the correction, by where the element sits",
        "Day 2 discovery pairs not in the FDR set: observed against expected p-values; dashed line is chance",
        left=0.12,
    )
    _fig

    return


@app.cell
def effect_by_pair_type(
    FDR,
    SEED,
    discovery_table,
    elements,
    headline,
    host_gene_overlaps,
    house_style,
    np,
    plt,
    power_check,
):
    # effect size of the significant pairs by pair type, one box per genomic element, each pair a jittered dot.
    # A QC, so the calls mix: power check p < 0.05; discovery in FDR q < FDR; discovery outside FDR p < 0.05.
    # The pairs outside FDR are split by whether the element sits inside a non-readout gene (genic, overlapping
    # no readout gene's body): should their exons and introns join the FDR set?
    _in_fdr = discovery_table["in_fdr"].fillna(False).to_numpy(dtype=bool)
    _orphan = (
        discovery_table["grna_target"].map(elements["element_location"]).eq("genic")
        & ~discovery_table["grna_target"].isin(host_gene_overlaps["grna_target"])
    ).to_numpy()
    _power_hits = power_check[power_check["pass_qc"] & power_check["significant"].fillna(False).astype(bool)]
    _p_hit = (discovery_table["p_value"] < 0.05).to_numpy()
    _in_readout = discovery_table["grna_target"].isin(host_gene_overlaps["grna_target"]).to_numpy()
    _pair_types = {
        "Positive controls\np < 0.05": _power_hits[_power_hits["pair_type"] == "positive_control"],
        "Host genes\np < 0.05": _power_hits[_power_hits["pair_type"] == "host_gene"],
        f"Discovery in FDR\nq < {FDR}": discovery_table[_in_fdr & (discovery_table["q_value"] < FDR).to_numpy()],
        "Not in FDR, inside\nnon-readout genes, p < 0.05": discovery_table[~_in_fdr & _orphan & _p_hit],
        "Not in FDR, inside\nreadout genes, p < 0.05": discovery_table[~_in_fdr & _in_readout & _p_hit],
        "Not in FDR, outside\ngenes, p < 0.05": discovery_table[~_in_fdr & ~_orphan & ~_in_readout & _p_hit],
    }
    _colors = {"promoter": "#DB444B", "enhancer": "#EBB434", "distal element": "#006BA2", "exon": "#0C0C0C", "intron": "#758D99"}
    _rng = np.random.default_rng(SEED)

    _fig, _ax = plt.subplots(figsize=(12, 5.8))
    _fig.subplots_adjust(left=0.08, right=0.97, bottom=0.17, top=0.8)
    _ax.axhline(0, color="0.1", linewidth=0.8)
    _x, _centers, _seen = 0, [], set()
    for _i, (_name, _pairs) in enumerate(_pair_types.items()):
        _start = _x
        for _element, _color in _colors.items():
            _values = _pairs.loc[_pairs["genomic_element"].astype(str) == _element, "pct_change_es"].dropna().to_numpy()
            if len(_values) == 0:
                continue
            _ax.scatter(_x + _rng.uniform(-0.3, 0.3, len(_values)), _values, s=3, linewidth=0, color=_color, zorder=1,
                        label=_element if _element not in _seen else None)
            _seen.add(_element)
            _ax.boxplot(_values, positions=[_x], widths=0.6, showfliers=False, zorder=2,
                        medianprops={"color": "0.1", "linewidth": 1.8}, boxprops={"color": "0.1"},
                        whiskerprops={"color": "0.1"}, capprops={"color": "0.1"})
            _x += 1
        _centers.append(((_start + _x - 1) / 2, f"{_name}\n{len(_pairs):,} pairs"))
        if _i % 2 == 0:  # shade every other pair type so the groups read apart
            _ax.axvspan(_start - 0.7, _x - 0.3, color="#E9EDF0", linewidth=0, zorder=0)
        _x += 1.4  # gap between pair types
    _ax.set_xticks([_c for _c, _ in _centers], [_l for _, _l in _centers])
    _ax.tick_params(axis="x", length=0, labelsize=8)
    _ax.set_xlim(-0.9, _x - 1.0)
    house_style(_ax)
    _ax.set_ylabel("Effect Size (%)")
    _ax.legend(frameon=False, loc="lower right", fontsize=8, markerscale=3, ncols=len(_seen))
    headline(
        _fig,
        "Effect sizes of the significant pairs, by pair type and genomic element",
        "Day 2, pysceptre % change in the gene; a QC, so FDR and nominal p-value calls are mixed",
        left=0.08,
    )
    _fig

    return


@app.cell
def distal_by_expression(
    MIN_GENE_UMI,
    discovery_table,
    headline,
    house_style,
    np,
    pd,
    plt,
):
    # distal-element discovery pairs by their gene's expression: pairs tested, and the share at p < 0.05 by direction.
    # p < 0.05 for every bin: the pairs on genes below MIN_GENE_UMI are outside the correction and have no q-value.
    _distal = discovery_table[discovery_table["genomic_element"].astype(str) == "distal element"]
    _edges = [0, 0.5, MIN_GENE_UMI, 2, 4, 8, 16, np.inf]
    _labels = ["< 0.5", f"0.5–{MIN_GENE_UMI}", f"{MIN_GENE_UMI}–2", "2–4", "4–8", "8–16", "≥ 16"]
    _bin = pd.cut(_distal["gene_mean_umi"], _edges, labels=_labels, right=False)
    _sig = _distal["p_value"] < 0.05
    _by_bin = pd.DataFrame(
        {
            "pairs": _distal.groupby(_bin, observed=False).size(),
            "negative_pct": 100 * (_sig & (_distal["fold_change"] < 1)).groupby(_bin, observed=False).mean(),
            "positive_pct": 100 * (_sig & (_distal["fold_change"] > 1)).groupby(_bin, observed=False).mean(),
        }
    )

    _fig, (_top, _bottom) = plt.subplots(2, 1, figsize=(7.5, 6), sharex=True, height_ratios=(1, 1.3))
    _fig.subplots_adjust(left=0.12, right=0.95, bottom=0.1, top=0.8, hspace=0.25)
    _x = np.arange(len(_labels))
    _top.bar(_x, _by_bin["pairs"], width=0.7, color="#758D99", linewidth=0)
    for _xi, _n in zip(_x, _by_bin["pairs"]):
        _top.annotate(f"{_n:,}", (_xi, _n), xytext=(0, 2), textcoords="offset points", ha="center", fontsize=8, color="0.1")
    _top.set(ylabel="Pairs tested", ylim=(0, 1.35 * _by_bin["pairs"].max()))
    _bottom.bar(_x, _by_bin["negative_pct"], width=0.7, color="#DB444B", linewidth=0, label="negative effect")
    _bottom.bar(_x, _by_bin["positive_pct"], width=0.7, bottom=_by_bin["negative_pct"], color="#006BA2", linewidth=0,
                label="positive effect")
    _bottom.axhline(5, color="0.1", linewidth=0.8, linestyle="--", label="5%: chance")
    _bottom.set_ylabel("Pairs at p < 0.05, %")
    for _ax in (_top, _bottom):
        house_style(_ax)
        _ax.axvline(1.5, color="0.1", linewidth=0.8, linestyle=":")  # the MIN_GENE_UMI boundary of the FDR set
    _top.annotate(f"in FDR from {MIN_GENE_UMI} UMI →", (1.5, 1), xycoords=("data", "axes fraction"), xytext=(4, -4),
                  textcoords="offset points", fontsize=8, color="0.1", va="top")
    _bottom.set_xticks(_x, _labels)
    _bottom.tick_params(axis="x", length=0)
    _bottom.set_xlabel("Gene expression at day 2, mean UMIs per cell")
    _bottom.legend(frameon=False, loc="upper left", fontsize=8)
    headline(
        _fig,
        "Distal elements: pairs tested and significant, by gene expression",
        "Day 2 discovery pairs of distal elements; significant = p < 0.05 in every bin",
        left=0.12,
    )
    _fig

    return


@app.cell
def fdr_pairs_by_expression(
    FDR,
    MIN_GENE_UMI,
    discovery_table,
    headline,
    house_style,
    np,
    pd,
    plt,
):
    # the pairs that enter the correction (distal elements and enhancers on genes with at least MIN_GENE_UMI), by their
    # gene's expression: pairs tested, and the share of hits (q < FDR) by direction
    _distal = discovery_table[discovery_table["in_fdr"].fillna(False).to_numpy(dtype=bool)]
    _edges = [MIN_GENE_UMI, 2, 4, 8, 16, np.inf]
    _labels = [f"{MIN_GENE_UMI}–2", "2–4", "4–8", "8–16", "≥ 16"]
    _bin = pd.cut(_distal["gene_mean_umi"], _edges, labels=_labels, right=False)
    _sig = _distal["q_value"] < FDR
    _by_bin = pd.DataFrame(
        {
            "pairs": _distal.groupby(_bin, observed=False).size(),
            "negative_pct": 100 * (_sig & (_distal["fold_change"] < 1)).groupby(_bin, observed=False).mean(),
            "positive_pct": 100 * (_sig & (_distal["fold_change"] > 1)).groupby(_bin, observed=False).mean(),
        }
    )

    _fig, (_top, _bottom) = plt.subplots(2, 1, figsize=(7.5, 6), sharex=True, height_ratios=(1, 1.3))
    _fig.subplots_adjust(left=0.12, right=0.95, bottom=0.1, top=0.8, hspace=0.25)
    _x = np.arange(len(_labels))
    _top.bar(_x, _by_bin["pairs"], width=0.7, color="#758D99", linewidth=0)
    for _xi, _n in zip(_x, _by_bin["pairs"]):
        _top.annotate(f"{_n:,}", (_xi, _n), xytext=(0, 2), textcoords="offset points", ha="center", fontsize=8, color="0.1")
    _top.set(ylabel="Pairs tested", ylim=(0, 1.35 * _by_bin["pairs"].max()))
    _bottom.bar(_x, _by_bin["negative_pct"], width=0.7, color="#DB444B", linewidth=0, label="negative effect")
    _bottom.bar(_x, _by_bin["positive_pct"], width=0.7, bottom=_by_bin["negative_pct"], color="#006BA2", linewidth=0,
                label="positive effect")
    _bottom.set_ylabel(f"Hits at q < {FDR}, %")
    for _ax in (_top, _bottom):
        house_style(_ax)
    _bottom.set_xticks(_x, _labels)
    _bottom.tick_params(axis="x", length=0)
    _bottom.set_xlabel("Gene expression at day 2, mean UMIs per cell")
    _bottom.legend(frameon=False, loc="upper left", fontsize=8)
    headline(
        _fig,
        "Pairs in the correction: tested and significant, by gene expression",
        f"Day 2 discovery pairs in the FDR set (distal elements and enhancers, genes ≥ {MIN_GENE_UMI} UMI); hits = Benjamini-Hochberg q < {FDR}",
        left=0.12,
    )
    _fig

    return


@app.cell(hide_code=True)
def fdr_pairs_by_accessibility(
    FDR,
    discovery_table,
    headline,
    house_style,
    mo,
    np,
    pd,
    plt,
):
    # the pairs that enter the correction, by their element's accessibility at day 2 (element_accessibility notebook:
    # ATAC CPM per element, the mean of the five day 2 replicates): pairs tested, and the share of hits (q < FDR) by direction
    _atac = pd.read_csv(
        mo.notebook_dir().parents[1] / "results" / "2026-12-09_element_accessibility" / "element_atac_cpm.tsv.gz",
        sep="\t",
        index_col="grna_target",
    )
    _atac_d2 = _atac[[_c for _c in _atac.columns if _c.startswith("d2_")]].mean(axis=1)
    _distal = discovery_table[discovery_table["in_fdr"].fillna(False).to_numpy(dtype=bool)]
    _cpm = _distal["grna_target"].map(_atac_d2)
    assert _cpm.notna().all(), "an element of the FDR set is missing from the ATAC table"
    _edges = [0, 0.25, 0.5, 1, 2, 4, np.inf]
    _labels = ["< 0.25", "0.25–0.5", "0.5–1", "1–2", "2–4", "≥ 4"]
    _bin = pd.cut(_cpm, _edges, labels=_labels, right=False)
    _sig = _distal["q_value"] < FDR
    _by_bin = pd.DataFrame(
        {
            "pairs": _distal.groupby(_bin, observed=False).size(),
            "elements": _distal.groupby(_bin, observed=False)["grna_target"].nunique(),
            "negative_pct": 100 * (_sig & (_distal["fold_change"] < 1)).groupby(_bin, observed=False).mean(),
            "positive_pct": 100 * (_sig & (_distal["fold_change"] > 1)).groupby(_bin, observed=False).mean(),
        }
    )

    _fig, (_top, _bottom) = plt.subplots(2, 1, figsize=(7.5, 6), sharex=True, height_ratios=(1, 1.3))
    _fig.subplots_adjust(left=0.12, right=0.95, bottom=0.1, top=0.8, hspace=0.25)
    _x = np.arange(len(_labels))
    _top.bar(_x, _by_bin["pairs"], width=0.7, color="#758D99", linewidth=0)
    for _xi, _n, _k in zip(_x, _by_bin["pairs"], _by_bin["elements"]):
        _top.annotate(f"{_n:,} pairs\n{_k} unique\nelements", (_xi, _n), xytext=(0, 2), textcoords="offset points", ha="center",
                      fontsize=8, color="0.1")
    _top.set(ylabel="Pairs tested", ylim=(0, 1.8 * _by_bin["pairs"].max()))
    _bottom.bar(_x, _by_bin["negative_pct"], width=0.7, color="#DB444B", linewidth=0, label="negative effect")
    _bottom.bar(_x, _by_bin["positive_pct"], width=0.7, bottom=_by_bin["negative_pct"], color="#006BA2", linewidth=0,
                label="positive effect")
    _bottom.set_ylabel(f"Hits at q < {FDR}, %")
    for _ax in (_top, _bottom):
        house_style(_ax)
    _bottom.set_xticks(_x, _labels)
    _bottom.tick_params(axis="x", length=0)
    _bottom.set_xlabel("Element accessibility at day 2, ATAC CPM (mean of five replicates)")
    _bottom.legend(frameon=False, loc="upper left", fontsize=8)
    headline(
        _fig,
        "Pairs in the correction, by element accessibility",
        f"Day 2 discovery pairs in the FDR set; hits = Benjamini-Hochberg q < {FDR}",
        left=0.12,
    )
    _fig


@app.cell(hide_code=True)
def fdr_links_by_accessibility(
    FDR,
    SEED,
    discovery_table,
    headline,
    house_style,
    mo,
    np,
    pd,
    plt,
):
    # per element of the FDR set: its significant links (pairs at q < FDR, either direction), by its accessibility at day 2
    _atac = pd.read_csv(
        mo.notebook_dir().parents[1] / "results" / "2026-12-09_element_accessibility" / "element_atac_cpm.tsv.gz",
        sep="\t",
        index_col="grna_target",
    )
    _atac_d2 = _atac[[_c for _c in _atac.columns if _c.startswith("d2_")]].mean(axis=1)
    _distal = discovery_table[discovery_table["in_fdr"].fillna(False).to_numpy(dtype=bool)]
    _per_element = (
        _distal.assign(link=_distal["q_value"] < FDR)
        .groupby("grna_target")
        .agg(links=("link", "sum"), pairs=("link", "size"))
        .assign(cpm=lambda d: d.index.map(_atac_d2))
    )
    assert _per_element["cpm"].notna().all(), "an element of the FDR set is missing from the ATAC table"
    _edges = [0, 0.25, 0.5, 1, 2, 4, np.inf]
    _labels = ["< 0.25", "0.25–0.5", "0.5–1", "1–2", "2–4", "≥ 4"]
    _per_element["bin"] = pd.cut(_per_element["cpm"], _edges, labels=_labels, right=False)
    _rng = np.random.default_rng(SEED)

    _fig, _ax = plt.subplots(figsize=(7.5, 5))
    _fig.subplots_adjust(left=0.12, right=0.95, bottom=0.14, top=0.78)
    for _i, _label in enumerate(_labels):
        _v = _per_element.loc[_per_element["bin"] == _label, "links"].to_numpy()
        _linked = _v[_v > 0]  # elements with no link are left out; the count above each bin keeps them
        # vertical jitter of ±0.15 only to separate dots; links are whole numbers (the y ticks)
        _ax.scatter(_i + _rng.uniform(-0.3, 0.3, len(_linked)), _linked + _rng.uniform(-0.15, 0.15, len(_linked)), s=18,
                    linewidth=0, color="#0C0C0C", alpha=0.7, zorder=3)
        _ax.annotate(f"{(_v > 0).sum()} of {len(_v)}\nwith a link", (_i, 1.0), xycoords=("data", "axes fraction"),
                     ha="center", va="bottom", fontsize=8, color="0.3")
    _ax.set_xticks(range(len(_labels)), _labels)
    _ax.tick_params(axis="x", length=0)
    _ax.set_xlabel("Element accessibility at day 2, ATAC CPM (mean of five replicates)")
    _ax.set_ylabel(f"Significant links per element (q < {FDR})")
    _ax.set_yticks(range(1, int(_per_element["links"].max()) + 1))  # links are whole numbers
    _ax.set_ylim(0.5, _per_element["links"].max() + 0.5)
    house_style(_ax)
    headline(
        _fig,
        "Significant links per element, by element accessibility",
        "Day 2, elements of the FDR set; each dot an element with at least one link",
        left=0.12,
    )
    _fig


@app.cell
def md_power(mo):
    mo.md(r"""
    ## Power: which pairs could the screen detect?

    A pair that is not a hit either has no effect or could not have been detected.
    Power separates the two: if this element had a negative effect of a given size
    on this gene, how likely is this screen to call it? pysceptre answers it per
    pair in closed form (its port of PerturbPlan's post-hoc power), from three
    things the screen already holds:

    - each gene's expression and dispersion, from the same negative-binomial fits
      the test uses;
    - the cells each of the element's guides was assigned to;
    - the nominal p-value that Benjamini-Hochberg at `FDR` actually applied here.

    Effects are negative, at 5, 10, 15, 25 and 50%; the DC-TAP-seq paper reports power
    for a 15% effect. A pair counts as powered at 80%. The across-guide spread of
    the fold change, `FOLD_CHANGE_SD`, is not measured here: 0.13 is the value
    PerturbPlan's example uses and pysceptre was validated with.
    """)


@app.cell
def gene_fits(N_JOBS, covariate_matrix, gene_ids, pysceptre, response_matrix):
    # each gene's negative-binomial fit, as discovery made it: the expression scale the power formula needs
    gene_fits = pysceptre.pipeline.discovery.fit_all_genes(
        response_matrix,
        gene_ids,
        covariate_matrix,
        batch_width=1,
        n_jobs=N_JOBS,
        # n_cells x covariates² floats, built once and shared: each job would otherwise build its own
        x_outer_flat_shared=pysceptre.glm.irls.x_outer_flat(covariate_matrix),
    )
    return (gene_fits,)


@app.cell
def gene_fits_report(gene_fits, mo):
    mo.md(f"{len(gene_fits)} genes fitted")


@app.cell
def pair_power(
    FDR,
    assignment,
    covariate_matrix,
    discovery_table,
    gene_fits,
    gene_ids,
    guides,
    np,
    pd,
    pysceptre,
    response_matrix,
):
    EFFECT_SIZES = [0.05, 0.10, 0.15, 0.25, 0.50]  # negative effects; 15% is the DC-TAP-seq paper's reference
    FOLD_CHANGE_SD = 0.13  # across-guide sd of the fold change: PerturbPlan's example value, not measured here
    MIN_POWER = 0.8

    # one row per guide and its element, and the cells each guide was assigned to
    _targeted = np.flatnonzero(guides["intended_target_chr"].notna().to_numpy())
    _g = guides.iloc[_targeted]
    _design = pd.DataFrame(
        {
            "grna_id": _g.index,
            "grna_target": _g["intended_target_chr"].astype(str)
            + ":"
            + _g["intended_target_start"].astype("int64").astype(str)
            + "-"
            + _g["intended_target_end"].astype("int64").astype(str),
        }
    )
    _calls = assignment.assigned.tocsr()
    _cells_per_grna = pysceptre.analytical_power.cells_per_grna_from_assignments(
        _design, {guides.index[_i]: _calls.indices[_calls.indptr[_i] : _calls.indptr[_i + 1]] for _i in _targeted}
    )
    _baseline = pysceptre.analytical_power.baseline_expression_stats_from_fits(
        covariate_matrix, gene_fits, gene_subset=gene_ids
    )

    # the nominal p-value Benjamini-Hochberg at FDR applied; the left tail at half of it, as pysceptre validated
    _tested = discovery_table.loc[discovery_table["in_fdr"].fillna(False).to_numpy(dtype=bool)]
    POWER_CUTOFF = pysceptre.analytical_power.bh_nominal_cutoff(_tested["p_value"].to_numpy(), FDR)

    pair_power = _tested[["grna_target", "response_id", "gene_symbol", "genomic_element", "distance_to_tss", "p_value", "q_value"]].copy()
    for _es in EFFECT_SIZES:
        pair_power[f"power_{round(100 * _es)}pct"] = pysceptre.analytical_power.compute_power(
            _tested[["grna_target", "response_id"]],
            _cells_per_grna,
            _baseline,
            fold_change_mean=1 - _es,
            fold_change_sd=FOLD_CHANGE_SD,
            cutoff=POWER_CUTOFF / 2,
            num_total_cells=response_matrix.shape[1],
            side="left",
        )["power"].to_numpy()
    return EFFECT_SIZES, MIN_POWER, POWER_CUTOFF, pair_power


@app.cell
def pair_power_report(
    EFFECT_SIZES,
    FDR,
    MIN_POWER,
    PAIR_CLASSES,
    POWER_CUTOFF,
    mo,
    pair_power,
    pd,
):
    _columns = [f"power_{round(100 * _es)}pct" for _es in EFFECT_SIZES]
    _class = pd.Categorical(pair_power["genomic_element"].astype(str).map(PAIR_CLASSES), categories=list(PAIR_CLASSES.values()))
    # only the classes in the correction have power: the others would be empty rows
    _powered = (pair_power[_columns] >= MIN_POWER).groupby(_class, observed=True).mean().mul(100).round(1)
    _powered.insert(0, "pairs", pd.Series(_class).value_counts().reindex(_powered.index).to_numpy())
    _hit = (pair_power["q_value"] < FDR).to_numpy()
    _well = (pair_power["power_15pct"] >= MIN_POWER).to_numpy()

    mo.vstack(
        [
            mo.md(
                f"Benjamini-Hochberg at {FDR} applied p < {POWER_CUTOFF:.2e}. "
                f"**{_well.mean():.0%}** of the {len(pair_power):,} pairs in the correction have "
                f"{MIN_POWER:.0%} power for a 15% negative effect; "
                f"{int((_hit & _well).sum())} of the {int(_hit.sum())} hits are among them."
            ),
            mo.md(f"Share of pairs with {MIN_POWER:.0%} power, by class and effect size (%):"),
            _powered.rename_axis("pair class"),
        ]
    )


@app.cell(hide_code=True)
def md_power_curves(mo):
    mo.md(r"""
    ### How many pairs could the screen detect?

    Power depends most on how much the gene is expressed, so the pairs in the correction are split
    into five groups by their gene's mean UMIs per cell, a fifth of the pairs each.
    Each line counts a group's pairs with 80% power at each effect size. At no
    effect, power is the test's false-positive rate, so no pair is powered.
    """)


@app.cell
def power_curves(
    EFFECT_SIZES,
    MIN_POWER,
    gene_ids,
    mo,
    np,
    pair_power,
    pd,
    plot_powered_by_effect,
    response_matrix,
):
    # genes in five groups of mean expression, cut so each group holds a fifth of the pairs
    _mean = pd.Series(np.asarray(response_matrix.mean(axis=1)).ravel(), index=list(gene_ids))
    _expression = pair_power["response_id"].map(_mean)
    _cuts = np.quantile(_expression, [0.2, 0.4, 0.6, 0.8])
    _names = [f"< {_cuts[0]:.2g}"] + [f"{_a:.2g}–{_b:.2g}" for _a, _b in zip(_cuts[:-1], _cuts[1:])] + [f"≥ {_cuts[-1]:.2g}"]
    _group = pd.cut(_expression, [-np.inf, *_cuts, np.inf], right=False, labels=_names)

    # rows: effect sizes; columns: expression groups; values: pairs with MIN_POWER
    _powered = pd.DataFrame(
        {
            _es: (pair_power[f"power_{round(100 * _es)}pct"] >= MIN_POWER).groupby(_group, observed=False).sum()
            for _es in EFFECT_SIZES
        }
    ).T
    _totals = pd.Series(_group).value_counts()
    _table = _powered.T.rename(columns=lambda _es: f"{_es:.0%}")
    _table.insert(0, "pairs", _totals.reindex(_table.index).to_numpy())

    mo.vstack(
        [
            plot_powered_by_effect(
                _powered,
                totals=_totals,
                reference=0.15,
                reference_label="the DC-TAP-seq paper's 15%",
                legend_title="Gene expression, mean UMIs per cell",
                title="Pairs of highly expressed genes are powered at smaller effects",
                subtitle=f"Day 2: pairs in the correction with {MIN_POWER:.0%} power, by size of negative effect",
            ),
            mo.md(f"Pairs with {MIN_POWER:.0%} power, by gene mean UMIs per cell and negative effect:"),
            _table.rename_axis("mean UMIs per cell"),
        ]
    )


@app.cell(hide_code=True)
def md_discovery_ihw(mo):
    mo.md(r"""
    ### IHW, weighted by distance to the TSS

    Independent hypothesis weighting learns a weight for each stratum of a covariate
    from the data, then applies a weighted Benjamini-Hochberg at the same FDR. The
    covariate must be independent of the p-value under the null. Power is not: on day 0 the
    safe-targeting calibration's p-values ran small for highly expressed genes.
    Distance to the TSS should be, since the test never sees where an element is.

    IHW runs with 5 strata, day 0's setting, so the days compare: pyIHW would
    choose 20 for day 0's pairs, but 5 gave weights that agree better across folds
    (see "Fewer strata" below).
    """)


@app.cell
def discovery_ihw(FDR, SEED, discovery_table):
    import pyihw

    IHW_STRATA = (5,)  # day 0's: pyIHW would choose 20 there; 5 steadied the weights (see md_ihw_bins)

    # the pairs in the correction, with the distance to the TSS as the covariate
    _pairs = discovery_table.loc[
        discovery_table["in_fdr"].fillna(False).to_numpy(dtype=bool),
        ["grna_target", "response_id", "gene_symbol", "genomic_element", "distance_to_tss", "fold_change", "p_value", "q_value"],
    ].reset_index(drop=True)
    _bh = _pairs["q_value"] < FDR

    ihw_fits, ihw_strata, _columns, _hits = {}, {}, {}, {}
    for _n in IHW_STRATA:
        _fit = pyihw.ihw(
            _pairs["p_value"].to_numpy(), _pairs["distance_to_tss"].abs().to_numpy(), FDR, nbins=_n, seed=SEED
        )
        _hits[_n] = _fit.adj_pvalues() < FDR
        _columns |= {
            f"ihw{_n}_stratum": _fit.groups_factor(),
            f"ihw{_n}_weight": _fit.weights(),
            f"ihw{_n}_q_value": _fit.adj_pvalues(),
        }
        ihw_strata[_n] = (
            _pairs.assign(
                distance_kb=_pairs["distance_to_tss"].abs() / 1000,
                stratum=_fit.groups_factor(),
                weight=_fit.weights(),
                bh_hit=_bh,
                ihw_hit=_hits[_n],
            )
            .groupby("stratum")
            .agg(
                from_kb=("distance_kb", "min"),
                to_kb=("distance_kb", "max"),
                pairs=("p_value", "size"),
                mean_weight=("weight", "mean"),
                bh_hits=("bh_hit", "sum"),
                ihw_hits=("ihw_hit", "sum"),
            )
            .round(2)
        )
        # its rows are the rows of the fit's weights(levels_only=True)
        assert list(ihw_strata[_n].index) == list(range(1, _n + 1))
        ihw_fits[_n] = _fit
    discovery_ihw = _pairs.assign(**_columns)
    return IHW_STRATA, discovery_ihw, ihw_fits, ihw_strata


@app.cell
def discovery_ihw_report(FDR, IHW_STRATA, discovery_ihw, mo):
    _bh = discovery_ihw["q_value"] < FDR
    _hits = {_n: (discovery_ihw[f"ihw{_n}_q_value"] < FDR).to_numpy() for _n in IHW_STRATA}
    mo.md(
        f"**{int(_bh.sum())}** hits at FDR {FDR} with Benjamini-Hochberg. With IHW: "
        + "; ".join(
            f"**{int(_h.sum())}** with {_n} strata ({int((_h & ~_bh).sum())} gained, {int((_bh & ~_h).sum())} lost)"
            for _n, _h in _hits.items()
        )
        + "."
    )

    return


@app.cell(hide_code=True)
def md_ihw_qc(mo):
    mo.md(r"""
    #### Checking the weighting

    IHW learns the weights in five folds, each from the pairs outside it, so folds that
    disagree mean a weight the data barely supports. Above a p-value of 0.5 nearly every
    pair is null, so each stratum's p-values should be flat there: a tilt would mean
    distance changes the null, and the FDR would no longer be controlled. Last, the hits
    per stratum under each correction.
    """)


@app.cell
def ihw5_weights_plot(ihw_fits, ihw_strata, plot_ihw_weights):
    _n = 5
    _labels = [f"{_kb:.0f}" for _kb in ihw_strata[_n]["to_kb"]]
    _weights = ihw_fits[_n].weights(levels_only=True)  # strata x folds, the strata in ihw_strata's order
    plot_ihw_weights(
        _weights,
        _labels,
        xlabel="Distance to the TSS, kb: each stratum's upper edge",
        title=f"Pairs within {_labels[0]} kb get {_weights[0].mean():.1f} times the weight",
        subtitle=f"Day 2: IHW's weight per stratum of distance to the TSS, {_n} strata; Benjamini-Hochberg's is 1",
    )


@app.cell
def ihw5_pvalues_plot(
    discovery_ihw,
    ihw_strata,
    np,
    plot_pvalues_by_stratum,
    stats,
):
    _n = 5
    _strata = discovery_ihw[f"ihw{_n}_stratum"]
    _pvalues = [discovery_ihw.loc[_strata == _s, "p_value"].to_numpy() for _s in ihw_strata[_n].index]
    # uniformity above 0.5, five bins per stratum, Bonferroni over the strata
    _tilted = sum(
        stats.chisquare(np.histogram(_p[_p > 0.5], np.linspace(0.5, 1, 6))[0]).pvalue < 0.05 / len(_pvalues)
        for _p in _pvalues
    )
    plot_pvalues_by_stratum(
        _pvalues,
        [f"≤ {_kb:.0f} kb" for _kb in ihw_strata[_n]["to_kb"]],
        title="Above 0.5 the p-values are flat in every stratum"
        if _tilted == 0
        else f"Above 0.5 the p-values are not flat in {_tilted} of {len(_pvalues)} strata",
        subtitle=f"Day 2: pairs per p-value bin, {_n} strata of distance to the TSS; dashed, the count if all were null",
    )


@app.cell
def ihw5_hits_plot(FDR, ihw_strata, plot_hits_by_stratum):
    _n = 5
    plot_hits_by_stratum(
        ihw_strata[_n][["bh_hits", "ihw_hits"]].set_axis(["Benjamini-Hochberg", "IHW"], axis=1),
        [f"{_kb:.0f}" for _kb in ihw_strata[_n]["to_kb"]],
        xlabel="Distance to the TSS, kb: each stratum's upper edge",
        title=f"IHW finds {ihw_strata[_n]['ihw_hits'].sum()} hits, against "
        f"{ihw_strata[_n]['bh_hits'].sum()} with Benjamini-Hochberg",
        subtitle=f"Day 2: hits at FDR {FDR} per stratum of distance to the TSS, {_n} strata",
        colours=("#0C0C0C", "#0072B2"),  # Benjamini-Hochberg black, IHW blue
    )


@app.cell(hide_code=True)
def md_ihw_lost(mo):
    mo.md(r"""
    #### The hits IHW drops

    IHW drops Benjamini-Hochberg hits where it lowers the weight. Whether those links are
    direct is the question of the long-range section below, and needs its trans pairs.
    """)


@app.cell
def ihw_lost_table(FDR, discovery_ihw, ihw_fits, mo, pd):
    _bh = discovery_ihw["q_value"] < FDR
    _dropped = pd.Series(False, index=discovery_ihw.index)
    _lines = []
    for _n in ihw_fits:
        _lost = _bh & ~(discovery_ihw[f"ihw{_n}_q_value"] < FDR)
        _dropped |= _lost
        _rows = discovery_ihw.loc[_lost]
        _down = _rows["fold_change"] < 1
        _zero = _rows[f"ihw{_n}_weight"] < 1e-6
        _lines.append(
            f"- {_n} strata: IHW drops **{len(_rows)}**, {int(_down.sum())} negative effects and {int((~_down).sum())} "
            f"positive, at a median {_rows['distance_to_tss'].abs().median() / 1000:.0f} kb from the TSS. "
            f"{int(_zero.sum())} have a weight under 10⁻⁶"
            + (f", the smallest p-value among them {_rows.loc[_zero, 'p_value'].min():.1e}." if _zero.any() else ".")
        )
    ihw_lost = discovery_ihw.loc[_dropped].sort_values("distance_to_tss", key=abs)
    mo.vstack(
        [
            mo.md(
                f"Of Benjamini-Hochberg's {int(_bh.sum())} hits:\n\n" + "\n".join(_lines) + "\n\nA weight under 10⁻⁶ "
                "means IHW gave the pair's stratum almost none of the error budget in its fold, so even a very small "
                "p-value does not pass."
            ),
            mo.ui.table(ihw_lost, selection=None),
        ]
    )


@app.cell(hide_code=True)
def md_ihw_bins(mo):
    mo.md(r"""
    #### Fewer strata

    On day 0, IHW was also run with 20, 10 and 3 strata, six seeds each. Five strata was the best of them: at
    20 up to 1,119 pairs got almost no weight and the hits swung from 41 to 52 with the seed; at 5, 572 pairs and 46
    to 52 hits. The correction above uses 5 on every day.
    """)

    return


@app.cell
def pair_class_names():
    PAIR_CLASSES = {
        "promoter": "promoter-gene",
        "exon": "exon-gene",
        "intron": "intron-gene",
        "distal element": "intergenic-gene",
        "enhancer": "enhancer-gene",
    }
    return (PAIR_CLASSES,)


@app.cell
def note_ihw(mo):
    mo.md(r"""
    /// note | Cutting pairs, then weighting them

    Two steps decide which pairs share the error budget. First a cut: a pair enters
    the correction only if its gene has at least `MIN_GENE_UMI` (1) mean UMI per cell
    (`discovery_pairs`), a threshold fixed in advance and the same on every day.
    Choosing the cut from the hits would undo the FDR control. Then independent
    hypothesis weighting (IHW; Ignatiadis et al., 2016), with pyIHW, gives the pairs
    left more or less of the budget by their distance to the TSS, in 5 strata, with
    no threshold to choose and the FDR still controlled.

    A cut keeps the FDR control only if it is independent of the p-value under the
    null, and expression is not quite: on day 0 the safe-targeting
    calibration's p-values ran small for highly expressed genes. This is also why
    power cannot be IHW's covariate. Keeping the expressed genes keeps those whose null
    p-values run small, so check the calibration among the genes above `MIN_GENE_UMI` before relying
    on the cut.
    ///
    """)


@app.cell(hide_code=True)
def md_long_range(mo):
    mo.md(r"""
    ## Long-range links: do they clear the trans level?

    An element cannot act directly on a gene on another chromosome, so its trans
    effects are indirect, through some gene it does regulate, or false calls. Their
    rate is what an element-gene pair reaches without direct regulation, and a cis
    link is credible only where cis links outnumber what that trans level alone
    would give. Near the TSS they do by far; at long range, where direct links are
    rare, they may not.

    Every element in the correction is tested against the panel's genes on other
    chromosomes, with discovery's own test, fits and seed. In each distance bin the
    plots set the significant cis links against the number the trans level alone
    would make significant among the bin's tested pairs, each pair at its gene's
    trans rate. pysceptre's `run_specificity_check` does this at one cutoff for all
    pairs, Benjamini-Hochberg's (`long_range_plot`). IHW gives each pair its own
    cutoff, so `corrections_trans` repeats the check pair by pair, confirms it
    reproduces pysceptre's for Benjamini-Hochberg, and `ihw5_long_range_plot` shows
    it for IHW with 5 strata.

    There are about twenty times as many trans pairs as cis pairs, so they run in
    batches. pysceptre fits the elements in chunks, and a trans test reproduces
    discovery only if each element is fit with the same chunk-mates. `trans_fit_chunks`
    rebuilds discovery's chunks from its pairs, and `fit_chunk_ids` gives each call
    a few whole chunks: a call tests only the elements in its chunks and refuses any
    other. Every batch returns exactly what one call over all the pairs returns, so
    the batches can run one after another, as here, or as separate jobs.

    Only negative effects are counted: the trans test does not resample a pair
    whose fold change is at least 1, so the positive hits have no trans level here.
    """)


@app.cell(hide_code=True)
def md_trans_pairs_qc(mo):
    mo.md(r"""
    ### Which trans pairs can be tested

    Every element in the correction against every gene of its cis pairs that lies on
    another chromosome, chrY left out. A trans pair gets the same pairwise QC as a
    cis pair: a pair too sparse to test in cis would still count toward the trans
    level, and lower it. The cuts start at the cis pairs'; `TRANS_N_NONZERO_TRT`
    and `TRANS_N_NONZERO_CNTRL` change them.
    """)


@app.cell
def trans_pairs_qc(
    N_NONZERO_CNTRL,
    N_NONZERO_TRT,
    discovery_pairs,
    elements,
    gene_ids,
    genes,
    grna_target_cells,
    np,
    pairs_qc,
    pd,
    pysceptre,
    response_matrix,
):
    TRANS_N_NONZERO_TRT, TRANS_N_NONZERO_CNTRL = N_NONZERO_TRT, N_NONZERO_CNTRL  # the cis pairs' cuts

    # the cis pairs in the correction that pass QC give the elements and genes
    _passing = pairs_qc.loc[pairs_qc["pass_qc"], ["grna_target", "response_id"]]
    _cis = discovery_pairs.loc[discovery_pairs["in_fdr"].to_numpy(dtype=bool), ["response_id", "grna_target"]].merge(
        _passing, on=["grna_target", "response_id"]
    )

    # every element in the correction against every cis gene on another chromosome, chrY left out
    trans_targets = pd.unique(_cis["grna_target"])
    trans_genes = pd.unique(_cis["response_id"])
    _target_chr = np.repeat(elements.loc[trans_targets, "chr"].astype(str).to_numpy(), len(trans_genes))
    _gene_chr = np.tile(genes.loc[trans_genes, "gene_chr"].astype(str).to_numpy(), len(trans_targets))
    _keep = (_target_chr != _gene_chr) & (_gene_chr != "chrY")
    _trans_pairs = pd.DataFrame(
        {
            "response_id": np.tile(np.asarray(trans_genes), len(trans_targets))[_keep],
            "grna_target": np.repeat(np.asarray(trans_targets), len(trans_genes))[_keep],
        }
    )

    # the cis pairs' QC function
    trans_pairs_qc = pysceptre.pipeline.power.annotate_pairwise_qc(
        _trans_pairs,
        response_matrix,
        gene_ids,
        grna_target_cells,
        response_matrix.shape[1],
        n_nonzero_trt_thresh=TRANS_N_NONZERO_TRT,
        n_nonzero_cntrl_thresh=TRANS_N_NONZERO_CNTRL,
    )
    return (
        TRANS_N_NONZERO_CNTRL,
        TRANS_N_NONZERO_TRT,
        trans_genes,
        trans_pairs_qc,
        trans_targets,
    )


@app.cell
def trans_pairs_qc_report(
    TRANS_N_NONZERO_CNTRL,
    TRANS_N_NONZERO_TRT,
    mo,
    trans_genes,
    trans_pairs_qc,
    trans_targets,
):
    mo.md(
        f"**{int(trans_pairs_qc['pass_qc'].sum()):,} of {len(trans_pairs_qc):,} trans pairs pass** "
        f"({len(trans_targets):,} elements by {len(trans_genes)} genes) at {TRANS_N_NONZERO_TRT} treated and "
        f"{TRANS_N_NONZERO_CNTRL:,} control cells."
    )


@app.cell
def trans_pairs_qc_scatter(
    TRANS_N_NONZERO_CNTRL,
    TRANS_N_NONZERO_TRT,
    mo,
    plot_pairwise_qc,
    trans_pairs_qc,
):
    _fail = int((~trans_pairs_qc["pass_qc"]).sum())
    _on_control = int((trans_pairs_qc["n_nonzero_cntrl"] < TRANS_N_NONZERO_CNTRL).sum())
    mo.vstack(
        [
            plot_pairwise_qc(
                trans_pairs_qc,
                TRANS_N_NONZERO_TRT,
                TRANS_N_NONZERO_CNTRL,
                title=f"{_fail:,} trans pairs fail, "
                + (f"{_on_control:,} of them on the control cut" if _on_control else "all on the treated cut"),
                subtitle="Day 2: trans pairs, cells with a nonzero count of the pair's gene; log scales",
            ),
            mo.md(
                "One dot per trans pair. Treated: cells carrying any guide of the pair's element. Control: all the "
                "other cells. Each axis counts only the cells with a nonzero count of the pair's gene. "
                f"Dashed lines: the cuts, {TRANS_N_NONZERO_TRT} treated and {TRANS_N_NONZERO_CNTRL:,} control cells; "
                "a pair below either line fails."
            ),
        ]
    )

    return


@app.cell
def trans_results(
    N_JOBS,
    SEED,
    SIDE,
    covariate_matrix,
    discovery_pairs,
    gene_fits,
    gene_ids,
    grna_target_cells,
    mo,
    np,
    pairs_qc,
    pd,
    pysceptre,
    response_matrix,
    trans_pairs_qc,
):
    # a submodule pysceptre does not import itself
    from pysceptre.pipeline.trans import trans_fit_chunks as _trans_fit_chunks

    TRANS_CHUNKS_PER_CALL = 4  # discovery's fit chunks per trans call: fewer holds less at once

    # discovery_run's pairs, in its order: the trans test fits each target with the same chunk-mates
    _passing = pairs_qc.loc[pairs_qc["pass_qc"], ["grna_target", "response_id"]]
    _reference = discovery_pairs[["response_id", "grna_target"]].merge(_passing, on=["grna_target", "response_id"])

    # the trans pairs that pass their QC
    trans_pairs_tested = trans_pairs_qc.loc[trans_pairs_qc["pass_qc"], ["response_id", "grna_target"]].copy()

    # discovery's target fit chunks, rebuilt from its pairs and its settings (run_discovery_analysis's defaults)
    _chunks = _trans_fit_chunks(
        grna_target_cells, _reference, response_matrix.shape[1], target_chunk_size=200, chunk_memory_gb=1.0
    )
    trans_layout = (len(_chunks[0]), len(_chunks))  # (width, count): every call refuses any other layout
    _chunk_of = {_t: _i for _i, _chunk in enumerate(_chunks) for _t in _chunk}
    trans_pairs_tested["chunk"] = trans_pairs_tested["grna_target"].map(_chunk_of)
    _ids = np.sort(trans_pairs_tested["chunk"].unique())
    trans_calls = [_ids[_i : _i + TRANS_CHUNKS_PER_CALL] for _i in range(0, len(_ids), TRANS_CHUNKS_PER_CALL)]

    _parts = []
    for _call in mo.status.progress_bar(trans_calls, title="Trans pairs, a few fit chunks per call", show_eta=True):
        _parts.append(
            pysceptre.run_trans_analysis(
                response_matrix,
                gene_ids,
                covariate_matrix,
                grna_target_cells,
                trans_pairs_tested.loc[trans_pairs_tested["chunk"].isin(_call), ["response_id", "grna_target"]],
                reference_pairs=_reference,
                seed=SEED,
                side=SIDE,
                expected_fit_chunks=trans_layout,
                fit_chunk_ids=_call.tolist(),
                gene_fits=gene_fits,
                n_jobs=N_JOBS,
            )
        )
    trans_results = pd.concat(_parts, ignore_index=True)
    return (
        TRANS_CHUNKS_PER_CALL,
        trans_calls,
        trans_layout,
        trans_pairs_tested,
        trans_results,
    )


@app.cell
def trans_results_report(
    TRANS_CHUNKS_PER_CALL,
    mo,
    trans_calls,
    trans_layout,
    trans_pairs_tested,
    trans_results,
):
    _screen = trans_results["screen"].value_counts()
    mo.md(
        f"**{len(trans_results):,}** trans pairs ({trans_pairs_tested['grna_target'].nunique():,} elements by "
        f"{trans_pairs_tested['response_id'].nunique()} genes) in "
        f"{len(trans_calls)} calls of up to {TRANS_CHUNKS_PER_CALL} of discovery's {trans_layout[1]} fit chunks "
        f"({trans_layout[0]} elements each): {_screen.get('none', 0):,} resampled, "
        f"{_screen.get('fold_change', 0):,} skipped for a fold change of at least 1, "
        f"{_screen.get('early_stop', 0):,} stopped once p was known to be at least 0.05."
    )


@app.cell
def long_range(
    FDR,
    SEED,
    discovery_table,
    elements,
    gene_ids,
    genes,
    np,
    pysceptre,
    trans_results,
):
    LONG_RANGE_BINS = [0, 10_000, 100_000, 500_000, np.inf]  # the class tables' bins, the long range split in two

    _in_fdr = discovery_table.loc[discovery_table["in_fdr"].fillna(False).to_numpy(dtype=bool)]
    long_range_cutoff = pysceptre.analytical_power.bh_nominal_cutoff(_in_fdr["p_value"].to_numpy(), FDR)
    _elements = (
        elements.assign(centre=(elements["start"] + elements["end"]) / 2)
        .rename(columns={"chr": "chrom"})
        .rename_axis("grna_target")
        .reset_index()[["grna_target", "chrom", "centre"]]
    )
    _genes = genes.rename(columns={"gene_chr": "chrom", "gene_tss": "tss"}).rename_axis("response_id").reset_index()[
        ["response_id", "chrom", "tss"]
    ]

    long_range = pysceptre.run_specificity_check(
        _in_fdr[["grna_target", "response_id", "p_value", "fold_change"]],
        trans_results,
        _elements,
        _genes,
        long_range_cutoff,
        measured_genes=list(gene_ids),
        distance_bins=LONG_RANGE_BINS,
        seed=SEED,
    )
    # the check's links are discovery's negative-effect hits, or the two disagree on the cutoff
    _negative = int(((_in_fdr["q_value"] < FDR) & (_in_fdr["fold_change"] < 1)).sum())
    assert int(long_range.links["link"].sum()) == _negative, (int(long_range.links["link"].sum()), _negative)
    return LONG_RANGE_BINS, long_range


@app.cell
def long_range_plot(
    LONG_RANGE_BINS,
    links_vs_trans,
    long_range,
    mo,
    np,
    plot_links_vs_trans,
):
    _counts = links_vs_trans(long_range.by_distance)
    # the bins within 100 kb against those beyond it
    _upper = np.asarray(LONG_RANGE_BINS[1:], dtype=float)
    _near, _far = _counts[_upper <= 100_000], _counts[_upper > 100_000]


    def _share(d):
        _n = d["significant cis"].sum()
        return f"{d['cis above the trans level'].sum() / _n:.0%}" if _n else "none"


    _trans = long_range.background
    mo.vstack(
        [
            plot_links_vs_trans(
                _counts,
                title=f"{_share(_near)} of links within 100 kb clear the trans level, {_share(_far)} beyond",
                subtitle="Day 2, Benjamini-Hochberg: pairs significant with a negative effect, by distance to the TSS",
            ),
            mo.md(
                "Two bars per distance bin. Left, the significant cis pairs: in blue those above the trans "
                "level, in vermillion the number the trans level alone would make significant among the bin's "
                "tested pairs. Right, that trans-level number by itself: the bin's tested pairs times the "
                "trans rate of their genes. That number is an expected value, an average over repeats of "
                "the screen, so it can be a fraction: 0.5 means about even odds of one such pair. "
                "In the trans analysis itself "
                f"**{int(_trans['background'].sum()):,}** of {len(_trans):,} pairs are significant "
                f"({_trans['background'].mean():.4%})."
            ),
            _counts,
        ]
    )

    return


@app.cell
def corrections_trans(
    FDR,
    IHW_STRATA,
    LONG_RANGE_BINS,
    SEED,
    above_background_at_cutoffs,
    discovery_ihw,
    ihw_fits,
    long_range,
    np,
    pd,
    pysceptre,
):
    _keys = ["grna_target", "response_id"]
    _links = long_range.links
    # each cis pair's IHW weights and calls, joined by its element and gene
    _pairs = _links[_keys].merge(
        discovery_ihw[_keys + ["fold_change"] + [f"ihw{_n}_{_c}" for _n in IHW_STRATA for _c in ("weight", "q_value")]],
        on=_keys,
        how="left",
        validate="one_to_one",
    )
    assert _pairs.notna().all().all(), "a cis pair is missing from discovery_ihw"

    # each pair's nominal cutoff: one for Benjamini-Hochberg, its weight times one threshold for IHW
    _cutoffs = {
        "Benjamini-Hochberg": np.full(
            len(_links), pysceptre.analytical_power.bh_nominal_cutoff(discovery_ihw["p_value"].to_numpy(), FDR)
        )
    }
    for _n, _fit in ihw_fits.items():
        _table = _fit.to_dataframe()
        _threshold = _table.loc[_table["adj_pvalue"] < FDR, "weighted_pvalue"].max()  # on p / weight
        # 1 + 1e-12: weight * (p / weight) can round just below p, dropping the pair that sets the threshold
        _cutoffs[f"IHW, {_n} strata"] = _pairs[f"ihw{_n}_weight"].to_numpy() * _threshold * (1 + 1e-12)
    _down = _links["log_2_fold_change"].to_numpy() < 0
    _link = {_k: (_links["p_value"].to_numpy() <= _c) & _down for _k, _c in _cutoffs.items()}
    # a correction's links are its negative-effect hits
    assert (_link["Benjamini-Hochberg"] == _links["link"].to_numpy()).all()
    for _n in IHW_STRATA:
        _hits = ((_pairs[f"ihw{_n}_q_value"] < FDR) & (_pairs["fold_change"] < 1)).to_numpy()
        assert (_link[f"IHW, {_n} strata"] == _hits).all(), _n
    # a trans test stopped early counts as no call, exact only while its p-value floor is above every cutoff
    _background = long_range.background
    _early = ((_background["screen"] == "early_stop") & (_background["log_2_fold_change"] < 0)).to_numpy()
    assert (_background.loc[_early, "p_value_floor"] > max(_c.max() for _c in _cutoffs.values())).all()

    # one seed for all: the same bootstrap draws, and for Benjamini-Hochberg pysceptre's own
    corrections_by_distance = {
        _k: above_background_at_cutoffs(
            _links, _background, _cutoffs[_k], _link[_k], distance_bins=LONG_RANGE_BINS, seed=SEED
        )
        for _k in _cutoffs
    }
    pd.testing.assert_frame_equal(
        corrections_by_distance["Benjamini-Hochberg"], long_range.by_distance, check_dtype=False, rtol=1e-9
    )

    return (corrections_by_distance,)


@app.cell
def ihw5_long_range_plot(
    LONG_RANGE_BINS,
    corrections_by_distance,
    links_vs_trans,
    np,
    plot_links_vs_trans,
):
    _n = 5
    _counts = links_vs_trans(corrections_by_distance[f"IHW, {_n} strata"])
    # the bins within 100 kb against those beyond it
    _upper = np.asarray(LONG_RANGE_BINS[1:], dtype=float)
    _near, _far = _counts[_upper <= 100_000], _counts[_upper > 100_000]


    def _share(d):
        _k = d["significant cis"].sum()
        return f"{d['cis above the trans level'].sum() / _k:.0%}" if _k else "none"


    plot_links_vs_trans(
        _counts,
        title=f"{_share(_near)} of links within 100 kb clear the trans level, {_share(_far)} beyond",
        subtitle=f"Day 2, IHW with {_n} strata: pairs significant with a negative effect, by distance to the TSS",
    )

    return


@app.cell(hide_code=True)
def ihw5_long_range_links(
    FDR,
    LONG_RANGE_BINS,
    corrections_by_distance,
    dctap_pairs,
    discovery_ihw,
    ihw_fits,
    links_vs_trans,
    long_range,
    mo,
    np,
    pd,
):
    _LO, _HI = 100_000, 500_000  # the distance bin to list
    _keys = ["grna_target", "response_id"]
    # each pair's IHW cutoff: its weight times the threshold on p / weight (as in corrections_trans)
    _table = ihw_fits[5].to_dataframe()
    _threshold = _table.loc[_table["adj_pvalue"] < FDR, "weighted_pvalue"].max() * (1 + 1e-12)
    _links = (
        long_range.links.merge(
            discovery_ihw[_keys + ["gene_symbol", "ihw5_weight", "ihw5_q_value", "fold_change"]], on=_keys
        )
        .merge(dctap_pairs, on=_keys, how="left")
        .assign(cutoff=lambda d: d["ihw5_weight"] * _threshold)
    )
    _links = _links[
        (_links["ihw5_q_value"] < FDR) & (_links["fold_change"] < 1) & _links["distance"].abs().between(_LO, _HI, inclusive="right")
    ]


    def _trans_calls(by, key, cutoff):
        # how often this gene, or element, is called in the trans tests at the link's own cutoff
        _b = long_range.background[long_range.background[by] == key]
        return f"{int(((_b['p_value'] <= cutoff) & (_b['log_2_fold_change'] < 0)).sum())} of {len(_b)}"


    _out = pd.DataFrame(
        {
            "gene": _links["gene_symbol"],
            "element": _links["grna_target"],
            "distance (kb)": (_links["distance"].abs() / 1000).round().astype(int),
            "effect (%)": ((_links["fold_change"] - 1) * 100).round(1),
            "IHW q": _links["ihw5_q_value"].round(3),
            "gene's trans calls": [_trans_calls("response_id", _g, _c) for _g, _c in zip(_links["response_id"], _links["cutoff"])],
            "element's trans calls": [_trans_calls("grna_target", _e, _c) for _e, _c in zip(_links["grna_target"], _links["cutoff"])],
            # the same element at a loose threshold, where a weak trans activity shows before it reaches the cutoff
            "element's trans tests at p < 0.05": [_trans_calls("grna_target", _e, 0.05) for _e in _links["grna_target"]],
            "p_direct": _links["p_direct"].round(2),
            "p_direct_pair": _links["p_direct_pair"].round(2),
        }
    ).sort_values("p_direct_pair").reset_index(drop=True)

    # the chance level: the median element's share of trans tests at p < 0.05 with a negative effect
    _chance = (
        long_range.background.assign(_hit=lambda d: (d["p_value"] < 0.05) & (d["log_2_fold_change"] < 0))
        .groupby("grna_target")["_hit"].mean().median()
    )
    _bin = links_vs_trans(corrections_by_distance["IHW, 5 strata"]).iloc[
        list(np.asarray(LONG_RANGE_BINS[1:], dtype=float)).index(float(_HI))
    ]
    mo.vstack(
        [
            mo.md(
                f"**{len(_out)} IHW links at {_LO // 1000} to {_HI // 1000} kb, {_bin['significant trans, expected']:.1f} "
                f"expected from the trans level.** The expected count is spread over all {_bin['tested pairs']:,} "
                "pairs of the bin, so it names no link; the ranking comes from each link's own gene and element, "
                "how often they are called in the trans tests at the link's IHW cutoff. `p_direct_pair` uses the same "
                "evidence at DC-TAP's single Benjamini-Hochberg cutoff. No element reaches its cutoff in trans; at "
                f"p < 0.05 the median element has {_chance:.1%} of its trans tests with a negative effect, so only well "
                "above that is an element active in trans. About half of the trans tests stopped early and count as not "
                "significant, so the p < 0.05 counts may run slightly low."
            ),
            _out,
        ]
    )


@app.cell(hide_code=True)
def md_direct_indirect(mo):
    mo.md(r"""
    ### Direct and indirect effects, as in DC-TAP

    The DC-TAP paper gives each link a probability of being a direct effect, from its distance to the
    TSS alone (the lab's `CRISPR_indirect_effects` workflow):

    1. **Indirect rate**, one number: the share of trans tests (elements against genes on other
       chromosomes) significant with a negative effect, each called at the cis cutoff, the largest
       p-value Benjamini-Hochberg calls significant.
    2. **Cis rate**: the same share among cis pairs, in 50 kb bins of distance to the TSS.
    3. **Direct rate** of a bin: its cis rate minus the indirect rate, floored at 0. A power law,
       log(direct rate) against log(mean distance), is fitted to the bins above 0.
    4. A link at distance *d* is direct with probability direct(*d*) / (direct(*d*) + indirect).

    As in DC-TAP, the rates come from distal elements, here those neither a promoter nor a labelled
    enhancer, and the probability is then read for every link. It is DC-TAP's model for negative
    effects; positive-effect hits are left out. Three differences: DC-TAP averaged the direct rates of
    six screens before fitting, and this is one screen; DC-TAP tested 100 random trans genes per
    element, and here every trans test pysceptre ran counts; DC-TAP kept the genes of its TSS file,
    which is not applied here.

    The probability depends on distance alone, and so do IHW's weights, so the links IHW drops sit at
    low probability by construction. What the cell shows is how low.

    Every link is listed with its probability. It is a model estimate from distance alone, the same
    for all pairs at a given distance, and DC-TAP reads it for negative-effect links only. The next
    cell makes the indirect side pair-specific.
    """)


@app.cell
def direct_indirect(
    FDR,
    IHW_STRATA,
    dctap,
    discovery_ihw,
    discovery_table,
    long_range,
    np,
    pd,
    pysceptre,
):
    # DC-TAP's direct/indirect model (hipsc_ec.dctap, from EngreitzLab/CRISPR_indirect_effects), on Benjamini-Hochberg's calls
    _keys = ["grna_target", "response_id"]
    _links = long_range.links

    # the rates come from distal elements: neither a promoter nor a labelled enhancer
    dctap_distal = dctap.distal_elements(discovery_table, _links)

    # DC-TAP's cutoff: the largest p-value Benjamini-Hochberg calls significant, in either direction
    _p = discovery_ihw["p_value"].to_numpy()
    _cutoff = _p[(discovery_ihw["q_value"] < FDR).to_numpy()].max()
    assert (dctap.called(_links, _cutoff) == _links["link"].to_numpy()).all()
    dctap_bh_cutoff = pysceptre.analytical_power.bh_nominal_cutoff(_p, FDR)
    dctap_trans_calls = {_c: int(dctap.called(long_range.background, _c).sum()) for _c in (_cutoff, dctap_bh_cutoff)}
    dctap_trans = long_range.background[long_range.background["grna_target"].isin(dctap_distal)]

    # cis rates in 50 kb bins, and the power law through the bins whose direct rate is above 0
    dctap_bins, dctap_fit = dctap.fit_direct_rate(_links, dctap_trans, dctap_distal, _cutoff)
    _grid = np.arange(1_000, 1_000_001, 1_000)
    dctap_curve = pd.DataFrame({"distance": _grid, "p_direct": dctap.p_direct(_grid, dctap_fit)})

    # every Benjamini-Hochberg link, any element, with its probability and what each IHW does with it
    _hits = _links.loc[_links["link"], _keys + ["distance"]].merge(
        discovery_ihw[_keys + ["gene_symbol", "genomic_element"] + [f"ihw{_n}_q_value" for _n in IHW_STRATA]],
        on=_keys,
        how="left",
        validate="one_to_one",
    )
    DCTAP_IHW = ["kept by IHW", "dropped by IHW"]
    _dropped = (_hits[f"ihw{IHW_STRATA[0]}_q_value"] >= FDR).to_numpy()
    dctap_links = _hits.assign(
        distance_kb=_hits["distance"].abs() / 1e3,
        p_direct=dctap.p_direct(_hits["distance"], dctap_fit),
        ihw=np.where(_dropped, DCTAP_IHW[1], DCTAP_IHW[0]),
    )

    return (
        dctap_bh_cutoff,
        dctap_bins,
        dctap_curve,
        dctap_distal,
        dctap_fit,
        dctap_links,
        dctap_trans,
        dctap_trans_calls,
    )


@app.cell
def direct_indirect_report(
    dctap,
    dctap_bh_cutoff,
    dctap_bins,
    dctap_curve,
    dctap_distal,
    dctap_fit,
    dctap_links,
    dctap_trans,
    dctap_trans_calls,
    mo,
):
    _indirect, _cutoff = dctap_fit["indirect_rate"], dctap_fit["cutoff"]
    _fitted = dctap_bins["direct_rate"] > 0
    _above90 = dctap_curve.loc[dctap_curve["p_direct"] >= 0.9, "distance"]
    _above50 = dctap_curve.loc[dctap_curve["p_direct"] >= 0.5, "distance"]
    mo.md(
        f"Indirect rate **{_indirect:.3%}**: {int(dctap.called(dctap_trans, _cutoff).sum())} of {len(dctap_trans):,} trans tests of "
        f"{len(dctap_distal):,} distal elements, called at p ≤ {_cutoff:.2e}"
        + (
            ""
            if dctap_trans_calls[_cutoff] == dctap_trans_calls[dctap_bh_cutoff]
            else f" (pysceptre's cutoff, {dctap_bh_cutoff:.2e}, calls {dctap_trans_calls[dctap_bh_cutoff]} trans tests to DC-TAP's {dctap_trans_calls[_cutoff]})"
        )
        + f". {int(_fitted.sum())} of {len(dctap_bins)} bins have a direct rate above 0 and enter the fit: "
        f"direct rate = {dctap_fit['a']:.3g} × distance^{dctap_fit['b']:.2f}. "
        f"A link is at least 90% likely direct up to "
        f"{(f'{_above90.max() / 1e3:g} kb' if len(_above90) else 'no distance')}, and at least 50% up to "
        f"{(f'{_above50.max() / 1e3:g} kb' if len(_above50) else 'no distance')}. "
        f"Of the {len(dctap_links)} links, {int((dctap_links['p_direct'] < 0.5).sum())} are below 0.5."
    )

    return


@app.cell(hide_code=True)
def md_direct_indirect_pair(mo):
    mo.md(r"""
    ### A pair-specific indirect rate

    DC-TAP's indirect rate is one number for the screen. But some genes respond to many elements on
    other chromosomes, a proliferation gene to anything that slows growth, and a hit on such a gene is
    more likely indirect at any distance. So here the indirect rate of a pair is the screen's rate
    times two factors, one for its gene and one for its element: how often that gene, or that element,
    is called in the trans tests, at DC-TAP's cutoff and with a negative effect, over the screen's
    rate. Each is shrunk towards the screen's rate by a beta-binomial prior fitted by maximum
    likelihood across genes, or across elements, so a single lucky call moves little. A gene or element
    with no trans test keeps factor 1. The direct rate is DC-TAP's power law in distance, unchanged:

    `p_direct_pair` = direct(*d*) / (direct(*d*) + indirect rate × gene factor × element factor)

    On day 0, each gene had about 870 trans tests, enough for its own rate; each element about 120, at a
    rate near 0.2%, so the element factor stayed close to 1. The trans calls themselves come from the same
    negative-binomial test, and a gene whose null p-values run small is called more often in trans too,
    so the gene factor also carries miscalibration, not only biology. The saved table carries
    `p_direct`, `indirect_rate_pair` and `p_direct_pair` for every tested pair.
    """)


@app.cell(hide_code=True)
def direct_indirect_pair(dctap, dctap_fit, discovery_table, long_range):
    # DC-TAP's model with a pair-specific indirect rate: the screen's rate, scaled by how often this gene, and
    # this element, are called in the trans tests, each shrunk to the screen's level by a beta-binomial prior
    _called = dctap.called(long_range.background, dctap_fit["cutoff"])
    dctap_gene_rates, dctap_gene_prior = dctap.shrunk_rates(long_range.background, _called, "response_id")
    dctap_element_rates, dctap_element_prior = dctap.shrunk_rates(long_range.background, _called, "grna_target")

    # every tested pair: DC-TAP's probability, and the pair-specific one
    dctap_pairs = dctap.pair_probabilities(discovery_table, dctap_fit, dctap_gene_rates, dctap_element_rates)

    return (
        dctap_element_prior,
        dctap_element_rates,
        dctap_gene_prior,
        dctap_gene_rates,
        dctap_pairs,
    )


@app.cell
def direct_indirect_pair_report(
    dctap_element_prior,
    dctap_element_rates,
    dctap_gene_prior,
    dctap_gene_rates,
    dctap_links,
    dctap_pairs,
    discovery_table,
    mo,
):
    _keys = ["grna_target", "response_id"]
    _hits = (
        dctap_pairs.merge(dctap_links[_keys + ["gene_symbol", "distance_kb"]], on=_keys)
        .sort_values("p_direct_pair")
    )
    _low = _hits[_hits["p_direct_pair"] < 0.5]
    mo.md(
        f"Genes: a beta prior with mean {dctap_gene_prior['prior_mean']:.2%} and size {dctap_gene_prior['prior_size']:,.0f}, "
        f"against about {dctap_gene_rates['tests'].median():,.0f} trans tests per gene, so a gene's own calls count: "
        f"its factor runs from {dctap_gene_rates['factor'].min():.2f} to {dctap_gene_rates['factor'].max():.1f}. "
        f"Elements: size {dctap_element_prior['prior_size']:,.0f} against about {dctap_element_rates['tests'].median():,.0f} "
        f"tests each, so an element's factor stays between {dctap_element_rates['factor'].min():.2f} and "
        f"{dctap_element_rates['factor'].max():.2f}. {int(discovery_table['response_id'].map(dctap_gene_rates['factor']).isna().groupby(discovery_table['response_id']).first().sum())} "
        f"of {discovery_table['response_id'].nunique()} genes have no trans test and keep factor 1. "
        f"**{len(_low)} of {len(_hits)} links** are below 0.5 with the pair's rate, "
        f"{int((_hits['p_direct'] < 0.5).sum())} with the screen's"
        + (
            ": " + ", ".join(f"{_g} at {_d:.0f} kb ({_p:.2f})" for _g, _d, _p in zip(_low["gene_symbol"], _low["distance_kb"], _low["p_direct_pair"]))
            if len(_low)
            else ""
        )
        + "."
    )

    return


@app.cell(hide_code=True)
def top2a_links(
    FDR,
    dctap_fit,
    dctap_gene_rates,
    dctap_pairs,
    discovery_ihw,
    long_range,
    mo,
    pd,
):
    _GENE = "TOP2A"
    _keys = ["grna_target", "response_id"]
    _bg = long_range.background
    _cutoff = dctap_fit["cutoff"]
    # the gene's significant links in the correction: Benjamini-Hochberg or IHW
    _hits = discovery_ihw[
        (discovery_ihw["gene_symbol"] == _GENE) & ((discovery_ihw["q_value"] < FDR) | (discovery_ihw["ihw5_q_value"] < FDR))
    ].merge(dctap_pairs, on=_keys, how="left")
    mo.stop(_hits.empty, mo.md(f"No significant {_GENE} link on this day."))


    def _element_trans(element, cutoff):
        # an element's trans tests with a negative effect at p <= cutoff
        _b = _bg[_bg["grna_target"] == element]
        return f"{int(((_b['p_value'] <= cutoff) & (_b['log_2_fold_change'] < 0)).sum())} of {len(_b)}"


    _out = pd.DataFrame(
        {
            "element": _hits["grna_target"],
            "type": _hits["genomic_element"],
            "distance (kb)": (_hits["distance_to_tss"].abs() / 1000).round().astype(int),
            "effect (%)": ((_hits["fold_change"] - 1) * 100).round(1),
            "p": _hits["p_value"].map("{:.1e}".format),
            "BH q": _hits["q_value"].round(3),
            "IHW q": _hits["ihw5_q_value"].round(3),
            "element's trans calls": [_element_trans(_e, _cutoff) for _e in _hits["grna_target"]],
            "element's trans tests at p < 0.05": [_element_trans(_e, 0.05) for _e in _hits["grna_target"]],
            "p_direct": _hits["p_direct"].round(2),
            "p_direct_pair": _hits["p_direct_pair"].round(2),
        }
    ).sort_values("distance (kb)").reset_index(drop=True)

    _gene = dctap_gene_rates.loc[_hits["response_id"].iloc[0]]
    mo.vstack(
        [
            mo.md(
                f"**{len(_out)} significant {_GENE} links**, all with a negative effect. {_GENE} itself is called in "
                f"{int(_gene['calls'])} of {int(_gene['tests'])} trans tests at DC-TAP's cutoff, "
                f"{_gene['factor']:.1f} times the screen's rate, so every {_GENE} link gets a high indirect rate "
                "and a low `p_direct_pair`. Trans calls are at DC-TAP's cutoff (p ≤ "
                f"{_cutoff:.4f}); the p < 0.05 column shows a weak trans activity of the element below it."
            ),
            _out,
        ]
    )


@app.cell(hide_code=True)
def md_body_vs_promoter(mo):
    mo.md(r"""
    ## Gene-body elements and their promoter's trans effects

    Elements in the exons and introns of a readout gene often do not lower that gene in cis. This section asks
    whether they share the trans effects of the same gene's promoter.

    For each readout gene with a promoter element that knocks it down and exon or intron elements, every promoter
    and every gene-body element is tested against all the readout genes but its own, with the trans test of the
    long-range section. A promoter's **hits** are the genes it lowers at p < `BP_P`, outside the 1 Mb discovery
    window (`MAX_DISTANCE`), where CRISPRi could act on a gene directly. A hit is **replicated** by another element
    when that element lowers the same gene at p < `BP_P`, also outside its own window.

    The replication rate is shown for four groups of elements: the gene's other promoter elements; its gene-body
    elements that lower it in cis (p < 0.05); its gene-body elements that do not; and gene-body elements of other
    genes, scored on the same hits, as the reference.

    Only exon and intron elements count, at least `BP_MIN_TSS_DISTANCE` from any readout TSS. The trans test stops
    early once a p-value is known to be at least its `p_exact_below`, set here to `BP_P`, so every p-value below
    `BP_P` is exact.
    """)


@app.cell(hide_code=True)
def body_vs_promoter_elements(
    MAX_DISTANCE,
    discovery_pairs,
    elements,
    mo,
    np,
    pairs_qc,
    pd,
    power_check,
    readout_genes,
):
    BP_MIN_TSS_DISTANCE = 2_000  # bases: a gene-body element nearer any readout TSS could silence that promoter
    BP_P = 0.1  # p-value of a promoter's trans hit and of its replication; the trans tests are exact below it

    _tested = power_check[power_check["pass_qc"].astype(bool)]
    _passing = pairs_qc.loc[pairs_qc["pass_qc"], ["grna_target", "response_id"]]
    # the trans test fits only elements in discovery's fit chunks
    _reference = set(discovery_pairs[["response_id", "grna_target"]].merge(_passing, on=["grna_target", "response_id"])["grna_target"])
    _cols = ["grna_target", "response_id", "gene_symbol", "genomic_element", "fold_change", "pct_change_es", "p_value"]
    _promoters = _tested.loc[(_tested["pair_type"] == "positive_control") & (_tested["genomic_element"] == "promoter"), _cols]
    _body = _tested.loc[(_tested["pair_type"] == "host_gene") & _tested["genomic_element"].isin(["exon", "intron"]), _cols]

    # each gene-body element's distance to the nearest readout TSS on its chromosome
    _tss = readout_genes.groupby("gene_chr")["gene_tss"].apply(np.asarray)
    _centre = (elements["start"] + elements["end"]) / 2
    _chr = elements["chr"].astype(str)
    _body = _body.assign(
        nearest_tss=[np.abs(_tss[_c] - _x).min() for _c, _x in zip(_chr[_body["grna_target"]], _centre[_body["grna_target"]])]
    )

    # promoters that knock their gene down; gene-body elements away from any TSS
    _promoters = _promoters[(_promoters["p_value"] < 0.05) & (_promoters["fold_change"] < 1) & _promoters["grna_target"].isin(_reference)]
    _body = _body[(_body["nearest_tss"] > BP_MIN_TSS_DISTANCE) & _body["grna_target"].isin(_reference)]
    _genes = set(_promoters["response_id"]) & set(_body["response_id"])
    bp_promoters = _promoters[_promoters["response_id"].isin(_genes)].reset_index(drop=True)
    bp_body = (
        _body[_body["response_id"].isin(_genes)]
        .assign(cis_knockdown=lambda d: (d["p_value"] < 0.05) & (d["fold_change"] < 1))
        .reset_index(drop=True)
    )

    # the pairs to test: every promoter and every gene-body element against every readout gene but its own
    _readout = np.asarray(readout_genes.index)
    _pairs = pd.concat(
        [
            pd.DataFrame({"grna_target": np.repeat(_el, len(_readout)), "response_id": np.tile(_readout, len(_el)), "role": _role})
            for _role, _el in [("promoter", bp_promoters["grna_target"].unique()), ("gene body", bp_body["grna_target"].unique())]
        ],
        ignore_index=True,
    )
    _own = pd.concat([bp_promoters, bp_body])[["grna_target", "response_id"]]
    _pairs = _pairs[~pd.MultiIndex.from_frame(_pairs[["grna_target", "response_id"]]).isin(pd.MultiIndex.from_frame(_own))]
    # a gene within MAX_DISTANCE of the element: there CRISPRi can act on it directly, so it is not downstream
    _same_chr = _chr[_pairs["grna_target"]].to_numpy() == readout_genes["gene_chr"][_pairs["response_id"]].to_numpy()
    _distance = np.abs(_centre[_pairs["grna_target"]].to_numpy() - readout_genes["gene_tss"][_pairs["response_id"]].to_numpy())
    bp_pairs = _pairs.assign(cis_window=_same_chr & (_distance <= MAX_DISTANCE)).reset_index(drop=True)

    _n = bp_pairs.groupby("role").size()
    mo.md(
        f"**{len(_genes)} readout genes** have a promoter element that knocks them down and exon or intron elements: "
        f"{bp_promoters['grna_target'].nunique()} promoter elements, {bp_body['grna_target'].nunique()} gene-body elements "
        f"({int(bp_body['cis_knockdown'].sum())} of them lower their own gene at p < 0.05). Against the "
        f"{len(_readout)} readout genes, own gene left out: **{_n.get('promoter', 0):,} promoter pairs and "
        f"{_n.get('gene body', 0):,} gene-body pairs** before the pairwise QC, "
        f"{int(bp_pairs['cis_window'].sum()):,} of them within {MAX_DISTANCE // 1_000_000} Mb of the element."
    )
    return BP_P, bp_body, bp_pairs, bp_promoters


@app.cell(hide_code=True)
def body_vs_promoter_promoter_trans(BP_P, bp_pairs, run_trans_pairs):
    # the promoter elements' pairs, exact below BP_P
    _pairs = bp_pairs.loc[bp_pairs["role"] == "promoter", ["grna_target", "response_id"]].drop_duplicates()
    bp_promoter_trans = run_trans_pairs(_pairs, "Promoter elements against the readout genes", p_exact_below=BP_P)
    return (bp_promoter_trans,)


@app.cell(hide_code=True)
def body_vs_promoter_body_trans(BP_P, bp_pairs, pd, run_trans_pairs):
    # every gene-body element's pairs, exact below BP_P; a pair the promoter run tests (an element that is both) is not repeated
    _pairs = bp_pairs.loc[bp_pairs["role"] == "gene body", ["grna_target", "response_id"]].drop_duplicates()
    _promoter_pairs = bp_pairs.loc[bp_pairs["role"] == "promoter", ["grna_target", "response_id"]]
    _pairs = _pairs[~pd.MultiIndex.from_frame(_pairs).isin(pd.MultiIndex.from_frame(_promoter_pairs))]
    bp_body_trans = run_trans_pairs(_pairs, "Gene-body elements against the readout genes", p_exact_below=BP_P)
    return (bp_body_trans,)


@app.cell(hide_code=True)
def body_vs_promoter_replication(
    BP_P,
    bp_body,
    bp_body_trans,
    bp_pairs,
    bp_promoter_trans,
    bp_promoters,
    mo,
    np,
    pd,
):
    _keys = ["grna_target", "response_id"]
    _tests = pd.concat([bp_promoter_trans, bp_body_trans], ignore_index=True).drop_duplicates(_keys)
    # a test stopped early is no call, exact only while its p-value floor is at least BP_P
    _early = _tests["screen"].eq("early_stop")
    assert (_tests.loc[_early, "p_value_floor"] >= BP_P).all(), "a test stopped early below BP_P"
    _tests["called"] = (_tests["p_value"] < BP_P) & (_tests["fold_change"] < 1)
    # downstream only: every test outside its element's 1 Mb window
    _tests = _tests.merge(bp_pairs[_keys + ["cis_window"]].drop_duplicates(_keys), on=_keys, validate="one_to_one")
    _tests = _tests[~_tests["cis_window"]]

    # a promoter's hits: the genes it lowers at p < BP_P
    bp_hits = (
        _tests[_tests["called"]]
        .merge(bp_promoters[["grna_target", "response_id", "gene_symbol"]].rename(columns={"response_id": "gene"}), on="grna_target")
        .rename(columns={"grna_target": "hit_element", "response_id": "trans_gene"})[["hit_element", "gene", "gene_symbol", "trans_gene"]]
    )
    # every other element's test on each hit gene: replicated when it lowers that gene at p < BP_P
    _candidates = pd.concat(
        [
            bp_promoters[["grna_target", "response_id"]].assign(kind="promoter"),
            bp_body[["grna_target", "response_id"]].assign(
                kind=np.where(bp_body["cis_knockdown"], "gene body, cis knockdown", "gene body, no cis knockdown")
            ),
        ]
    ).rename(columns={"grna_target": "element", "response_id": "element_gene"})
    _results = _tests.rename(columns={"grna_target": "element", "response_id": "trans_gene", "called": "replicated"})[
        ["element", "trans_gene", "replicated"]
    ]
    _x = bp_hits.merge(_results, on="trans_gene").merge(_candidates, on="element")
    _x = _x[_x["element"] != _x["hit_element"]]
    _same = _x["element_gene"] == _x["gene"]
    _x["group"] = np.select(
        [_same & (_x["kind"] == "promoter"), _same, _x["kind"] != "promoter"],
        ["other promoter elements, same gene", _x["kind"] + ", same gene", "gene body, other genes"],
        "promoter, other genes",
    )
    bp_replication = _x[_x["group"] != "promoter, other genes"]

    BP_GROUPS = [
        "other promoter elements, same gene",
        "gene body, cis knockdown, same gene",
        "gene body, no cis knockdown, same gene",
        "gene body, other genes",
    ]
    bp_summary = (
        bp_replication.groupby("group")
        .agg(scored=("replicated", "size"), replicated=("replicated", "sum"), genes=("gene", "nunique"))
        .reindex(BP_GROUPS)
        .fillna(0)
        .astype(int)
        .assign(rate=lambda d: d["replicated"] / d["scored"].where(d["scored"] > 0))
    )
    mo.md(
        f"**{len(bp_hits):,} promoter hits** (p < {BP_P}, negative effect, outside the 1 Mb window) from "
        f"{bp_hits['gene'].nunique()} genes, among {int((_tests['grna_target'].isin(bp_promoters['grna_target'])).sum()):,} "
        f"promoter tests outside the window; {len(_tests):,} tests in all pass QC and sit outside their element's window."
    )
    return (bp_summary,)


@app.cell(hide_code=True)
def body_vs_promoter_plot(BP_P, bp_summary, headline, np, plt):
    _s = bp_summary
    _colors = ["#DB444B", "#EBB434", "#0C0C0C", "#758D99"]
    _labels = ["Other promoter elements\nof the same gene", "Gene-body elements that\nlower their gene in cis",
               "Gene-body elements that\ndo not lower their gene", "Gene-body elements\nof other genes"]
    _fig, _ax = plt.subplots(figsize=(9.5, 4.8))
    _fig.subplots_adjust(left=0.26, right=0.97, bottom=0.12, top=0.78)
    _y = np.arange(len(_s))[::-1]
    _ax.barh(_y, 100 * _s["rate"].fillna(0), color=_colors, height=0.6)
    for _yi, (_, _r) in zip(_y, _s.iterrows()):
        _ax.text(100 * (0 if np.isnan(_r["rate"]) else _r["rate"]) + 0.5, _yi, f"{int(_r['replicated']):,} of {int(_r['scored']):,}"
                 + (f" ({int(_r['genes'])} genes)" if _r["scored"] else " (none tested)"), va="center", fontsize=9)
    _ax.set_yticks(_y, _labels)
    _ax.set_xlabel(f"Promoter trans hits replicated (%), p < {BP_P} with a negative effect")
    _ax.grid(axis="x", linewidth=0.5, color="#B7C6CF")
    _ax.spines[["top", "right"]].set_visible(False)
    _ax.set_xlim(0, max(10, 100 * _s["rate"].max(skipna=True) * 1.6 if _s["rate"].notna().any() else 10))
    headline(
        _fig,
        "Replication of promoter trans hits, by element group",
        f"Day 2. Hits and replication at p < {BP_P}, negative effect, outside each element's 1 Mb window",
        left=0.02,
    )
    _fig


@app.cell(hide_code=True)
def body_vs_promoter_p_slider(BP_P, mo):
    # the p-value for a trans hit in the Jaccard plots; at most BP_P, the range where the trans tests are exact
    bp_p_slider = mo.ui.slider(
        steps=[_p for _p in [0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1] if _p <= BP_P],
        value=BP_P,
        label="p-value for a trans hit",
        show_value=True,
    )
    bp_p_slider
    return (bp_p_slider,)


@app.cell(hide_code=True)
def body_vs_promoter_jaccard(
    bp_body,
    bp_body_trans,
    bp_p_slider,
    bp_pairs,
    bp_promoter_trans,
    bp_promoters,
    headline,
    house_style,
    np,
    pd,
    plt,
    readout_genes,
):
    _p_hit = bp_p_slider.value  # the slider above; every p-value below BP_P is exact
    _keys = ["grna_target", "response_id"]
    # every test outside its element's 1 Mb window, called at p < _p_hit with a negative effect
    _t = pd.concat([bp_promoter_trans, bp_body_trans], ignore_index=True).drop_duplicates(_keys)
    _t = _t.merge(bp_pairs[_keys + ["cis_window"]].drop_duplicates(_keys), on=_keys, validate="one_to_one")
    _t = _t[~_t["cis_window"]].assign(called=lambda d: (d["p_value"] < _p_hit) & (d["fold_change"] < 1))
    _roles = pd.concat(
        [
            bp_promoters[["grna_target", "response_id"]].assign(role="promoter"),
            bp_body[["grna_target", "response_id"]].assign(role="gene body"),
        ]
    ).rename(columns={"response_id": "gene"})
    _x = _t.merge(_roles, on="grna_target")
    # per gene and role: the trans genes tested, and those lowered, pooled over the gene's elements
    _tested = _x.groupby(["gene", "role"])["response_id"].agg(set).to_dict()
    _lowered = _x[_x["called"]].groupby(["gene", "role"])["response_id"].agg(set).to_dict()


    def _jaccard(gene, body_gene):
        # over the trans genes tested for both the promoters of gene and the gene body of body_gene
        _both = _tested.get((gene, "promoter"), set()) & _tested.get((body_gene, "gene body"), set())
        _p = _lowered.get((gene, "promoter"), set()) & _both
        _b = _lowered.get((body_gene, "gene body"), set()) & _both
        return len(_p & _b) / len(_p | _b) if _p | _b else np.nan


    _genes = sorted(set(bp_promoters["response_id"]))
    bp_jaccard = pd.DataFrame(
        {
            "gene": _genes,
            "symbol": [readout_genes.loc[_g, "symbol"] for _g in _genes],
            "promoter_lowered": [len(_lowered.get((_g, "promoter"), set())) for _g in _genes],
            "body_lowered": [len(_lowered.get((_g, "gene body"), set())) for _g in _genes],
            "body_elements": [bp_body.loc[bp_body["response_id"] == _g, "grna_target"].nunique() for _g in _genes],
            "jaccard": [_jaccard(_g, _g) for _g in _genes],
            # reference: the gene's promoter set against the gene-body sets of the other genes, mean
            "jaccard_other_genes": [np.nanmean([_jaccard(_g, _o) for _o in _genes if _o != _g]) for _g in _genes],
        }
    )

    _fig, _ax = plt.subplots(figsize=(9, 6))
    _fig.subplots_adjust(left=0.1, right=0.97, bottom=0.12, top=0.8)
    _ax.scatter(bp_jaccard["promoter_lowered"], bp_jaccard["jaccard_other_genes"], s=14, color="#758D99", alpha=0.7,
                linewidth=0, label="Gene body of other genes (mean)")
    _ax.scatter(bp_jaccard["promoter_lowered"], bp_jaccard["jaccard"], s=12 + 6 * bp_jaccard["body_elements"],
                color="#006BA2", alpha=0.75, linewidth=0, label="Gene body of the same gene")
    # name the genes with the highest Jaccard and those whose promoters lower the most genes
    for _, _r in pd.concat([bp_jaccard.nlargest(5, "jaccard"), bp_jaccard.nlargest(5, "promoter_lowered")]).drop_duplicates("gene").iterrows():
        _ax.annotate(_r["symbol"], (_r["promoter_lowered"], _r["jaccard"]), xytext=(4, 3), textcoords="offset points", fontsize=8)
    _ax.set_xlabel(f"Trans genes lowered by the promoter elements (p < {_p_hit})")
    _ax.set_ylabel("Jaccard, promoter and gene-body trans hits")
    _ax.legend(frameon=False, fontsize=8.5, loc="upper left")
    _ax.set_xlim(0, 1.1 * bp_jaccard["promoter_lowered"].max())
    house_style(_ax)
    headline(
        _fig,
        "Overlap of promoter and gene-body trans hits, per gene",
        f"Day 2. Each dot a gene, sized by its gene-body elements; hits at p < {_p_hit}, negative effect, outside 1 Mb",
        left=0.1,
    )
    _fig
    return (bp_jaccard,)


@app.cell(hide_code=True)
def body_vs_promoter_jaccard_excess(
    BP_P,
    bp_body,
    bp_jaccard,
    bp_p_slider,
    headline,
    house_style,
    pd,
    plt,
):
    # each gene's Jaccard minus its reference: above 0, its gene body shares more of its promoter's trans hits
    # than other genes' gene bodies do
    _d = bp_jaccard.assign(excess=bp_jaccard["jaccard"] - bp_jaccard["jaccard_other_genes"])
    _above = int((_d["excess"] > 0).sum())
    # a gene with at least one gene-body element that lowers it in cis (p < 0.05)
    _d["body_knockdown"] = _d["gene"].isin(bp_body.loc[bp_body["cis_knockdown"], "response_id"])

    _fig, _ax = plt.subplots(figsize=(9, 6))
    _fig.subplots_adjust(left=0.1, right=0.97, bottom=0.12, top=0.8)
    _ax.axhline(0, color="0.1", linewidth=0.8)
    for _kd, _color, _label in [(False, "#006BA2", "no gene-body element lowers the gene"), (True, "#DB444B", "a gene-body element lowers the gene")]:
        _s = _d[_d["body_knockdown"] == _kd]
        _ax.scatter(_s["promoter_lowered"], _s["excess"], s=12 + 6 * _s["body_elements"], color=_color, alpha=0.75,
                    linewidth=0, label=f"{_label} ({len(_s)})")
    _ax.legend(frameon=False, fontsize=8.5, loc="upper right")
    for _, _r in pd.concat([_d.nlargest(5, "excess"), _d.nsmallest(3, "excess")]).iterrows():
        _ax.annotate(_r["symbol"], (_r["promoter_lowered"], _r["excess"]), xytext=(4, 3), textcoords="offset points", fontsize=8)
    _ax.set_xlim(0, 1.1 * _d["promoter_lowered"].max())
    _ax.set_xlabel(f"Trans genes lowered by the promoter elements (p < {BP_P})")
    _ax.set_ylabel("Jaccard, same gene minus other genes")
    house_style(_ax)
    headline(
        _fig,
        f"{_above} of {len(_d)} genes overlap more with their own gene body",
        f"Day 2, hits at p < {bp_p_slider.value}. Jaccard minus its mean over other genes' gene bodies; size: gene-body elements",
        left=0.1,
    )
    _fig


@app.cell(hide_code=True)
def body_vs_promoter_jaccard_permutation(
    BP_P,
    SEED,
    bp_body,
    bp_body_trans,
    bp_pairs,
    bp_promoter_trans,
    bp_promoters,
    mo,
    np,
    pd,
):
    BP_PERMUTATIONS = 2_000  # shuffles of which gene body is paired with which promoter
    BP_THRESHOLDS = [_p for _p in [0.001, 0.005, 0.01, 0.02, 0.05, 0.1] if _p <= BP_P]  # exact only up to BP_P

    _keys = ["grna_target", "response_id"]
    # every test outside its element's 1 Mb window, with the element's gene and role (as in body_vs_promoter_jaccard)
    _t = pd.concat([bp_promoter_trans, bp_body_trans], ignore_index=True).drop_duplicates(_keys)
    _t = _t.merge(bp_pairs[_keys + ["cis_window"]].drop_duplicates(_keys), on=_keys, validate="one_to_one")
    _t = _t[~_t["cis_window"]]
    _roles = pd.concat(
        [
            bp_promoters[["grna_target", "response_id"]].assign(role="promoter"),
            bp_body[["grna_target", "response_id"]].assign(role="gene body"),
        ]
    ).rename(columns={"response_id": "gene"})
    _x = _t.merge(_roles, on="grna_target")
    _tested = _x.groupby(["gene", "role"])["response_id"].agg(set).to_dict()
    _genes = sorted(set(bp_promoters["response_id"]))
    _n = len(_genes)


    def _jaccard_matrix(p):
        # row: a gene's promoter hits; column: a gene's gene-body hits; over the trans genes tested for both
        _lowered = _x[(_x["p_value"] < p) & (_x["fold_change"] < 1)].groupby(["gene", "role"])["response_id"].agg(set).to_dict()
        _m = np.full((_n, _n), np.nan)
        for _i, _g in enumerate(_genes):
            _tp, _lp = _tested.get((_g, "promoter"), set()), _lowered.get((_g, "promoter"), set())
            for _j, _b in enumerate(_genes):
                _both = _tp & _tested.get((_b, "gene body"), set())
                _pr, _bd = _lp & _both, _lowered.get((_b, "gene body"), set()) & _both
                if _pr | _bd:
                    _m[_i, _j] = len(_pr & _bd) / len(_pr | _bd)
        return _m


    # the same shuffles at every threshold: each gene gets another gene's gene body, never its own
    _rng = np.random.default_rng(SEED)
    _shuffles = []
    while len(_shuffles) < BP_PERMUTATIONS:
        _pi = _rng.permutation(_n)
        if not (_pi == np.arange(_n)).any():
            _shuffles.append(_pi)

    _rows = []
    for _p in BP_THRESHOLDS:
        _m = _jaccard_matrix(_p)
        _own = np.nanmean(np.diag(_m))
        _off = _m.copy()
        np.fill_diagonal(_off, np.nan)
        _null = np.array([np.nanmean(_m[np.arange(_n), _pi]) for _pi in _shuffles])
        _rows.append(
            {
                "hit p-value": _p,
                "genes with a Jaccard": int(np.isfinite(np.diag(_m)).sum()),
                "mean Jaccard, own gene body": round(_own, 4),
                "mean Jaccard, other genes": round(np.nanmean(_off), 4),
                "ratio": round(_own / np.nanmean(_off), 2),
                "permutation p": round((1 + (_null >= _own).sum()) / (1 + len(_null)), 3),
            }
        )
    bp_jaccard_permutation = pd.DataFrame(_rows)

    mo.vstack(
        [
            mo.md(
                "Mean Jaccard of each gene's promoter trans hits with its own gene-body trans hits, against the other "
                f"genes' gene bodies, at each hit p-value. Permutation p: the share of {BP_PERMUTATIONS:,} shuffles of "
                "which gene body goes with which promoter whose mean Jaccard is at least the observed one."
            ),
            bp_jaccard_permutation,
        ]
    )


@app.cell(hide_code=True)
def md_save_results(mo):
    mo.md(r"""
    ## Save

    Every tested discovery pair, those outside the correction included, with its
    Benjamini-Hochberg q-value and `bh_hit` (q below `FDR`), the IHW q-values, power
    for each negative effect size, and the probability that an effect is direct:
    `p_direct`, DC-TAP's from distance alone, and `p_direct_pair`, with the pair's own
    indirect rate `indirect_rate_pair` (see "Direct and indirect effects"). Pairs
    outside the correction (promoter, exon and intron pairs, and genes below
    `MIN_GENE_UMI`) have no q-value and no power.
    """)


@app.cell
def save_results(
    FDR,
    dctap_element_rates,
    dctap_gene_rates,
    dctap_pairs,
    discovery_ihw,
    discovery_table,
    mo,
    pair_power,
):
    _keys = ["grna_target", "response_id"]
    _power = pair_power[_keys + [_c for _c in pair_power.columns if _c.startswith("power_")]]
    _ihw = discovery_ihw[_keys + [_c for _c in discovery_ihw.columns if _c.endswith(("_q_value", "_weight"))]]
    # how often each pair's gene, and element, is called in the trans tests at DC-TAP's cutoff (p_direct_pair's evidence)
    _gene_trans = dctap_gene_rates[["tests", "calls"]].add_prefix("gene_trans_").rename_axis("response_id").reset_index()
    _element_trans = dctap_element_rates[["tests", "calls"]].add_prefix("element_trans_").rename_axis("grna_target").reset_index()
    _out = (
        discovery_table.merge(_power, on=_keys, how="left", validate="one_to_one")
        .merge(_ihw, on=_keys, how="left", validate="one_to_one")
        .merge(dctap_pairs, on=_keys, how="left", validate="one_to_one")
        .merge(_gene_trans, on="response_id", how="left", validate="many_to_one")
        .merge(_element_trans, on="grna_target", how="left", validate="many_to_one")
    )
    _trans_cols = [_c for _c in _out.columns if "_trans_" in _c]
    _out[_trans_cols] = _out[_trans_cols].astype("Int64")  # no trans test: missing, not 0
    _out["bh_hit"] = (_out["q_value"] < FDR).where(_out["q_value"].notna()).astype("boolean")
    assert len(_out) == len(discovery_table) and _out[["p_direct", "p_direct_pair"]].notna().all().all()
    assert _out["power_15pct"].notna().sum() == discovery_table["in_fdr"].fillna(False).sum()

    _path = mo.notebook_dir().parents[1] / "results" / "2026-12-04_pysceptre" / "day2_discovery_with_power.tsv"
    _out.to_csv(_path, sep="\t", index=False)
    mo.md(f"Wrote {len(_out):,} pairs to `{_path}`")


@app.cell
def save_trans(bp_body_trans, bp_pairs, bp_promoter_trans, genes, mo, pd, trans_results):
    # every trans test the notebook runs, in one table: the elements in the correction against the cis genes on other
    # chromosomes ("trans"), and the body-vs-promoter elements against every readout gene but their own ("promoter",
    # "gene body"); a screened pair has p_value NaN (see screen and p_value_floor)
    _keys = ["grna_target", "response_id"]
    _window = bp_pairs[_keys + ["cis_window"]].drop_duplicates(_keys)
    _out = pd.concat(
        [
            trans_results.assign(test="trans", cis_window=False),
            bp_promoter_trans.assign(test="promoter").merge(_window, on=_keys, how="left", validate="one_to_one"),
            bp_body_trans.assign(test="gene body").merge(_window, on=_keys, how="left", validate="one_to_one"),
        ],
        ignore_index=True,
    )
    _out.insert(1, "gene_symbol", _out["response_id"].map(genes["symbol"]))
    assert _out["gene_symbol"].notna().all() and _out["cis_window"].notna().all()

    _path = mo.notebook_dir().parents[1] / "results" / "2026-12-04_pysceptre" / "day2_trans_results.tsv.gz"
    _out.to_csv(_path, sep="\t", index=False)
    mo.md(f"Wrote {len(_out):,} trans pairs to `{_path}`: " + ", ".join(f"{_n:,} {_t}" for _t, _n in _out["test"].value_counts().items()))


@app.cell(hide_code=True)
def ihw_links_bedpe(FDR, discovery_ihw, genes, mo, np, pd):
    # IHW significant links (ihw5 q < FDR) as BEDPE for IGV: element to gene TSS, red for negative effects, blue for positive
    _hits = discovery_ihw[discovery_ihw["ihw5_q_value"] < FDR]
    _element = _hits["grna_target"].str.extract(r"^(?P<chrom1>[^:]+):(?P<start1>\d+)-(?P<end1>\d+)$")
    assert _element.notna().all().all(), "a grna_target is not chrom:start-end"
    _tss = genes.loc[_hits["response_id"], ["gene_chr", "gene_tss"]].to_numpy()
    _bedpe = pd.DataFrame(
        {
            "chrom1": _element["chrom1"].to_numpy(),
            "start1": _element["start1"].astype("int64").to_numpy(),
            "end1": _element["end1"].astype("int64").to_numpy(),
            "chrom2": _tss[:, 0],
            "start2": _tss[:, 1].astype("int64"),
            "end2": _tss[:, 1].astype("int64") + 1,
            "name": _hits["gene_symbol"].to_numpy(),
            "score": -np.log10(_hits["ihw5_q_value"].to_numpy()).round(2),
            "strand1": ".",
            "strand2": ".",
            "color": np.where(_hits["fold_change"].to_numpy() < 1, "219,68,75", "0,107,162"),  # #DB444B, #006BA2
        }
    ).sort_values(["chrom1", "start1", "start2"])
    assert (_bedpe["chrom1"] == _bedpe["chrom2"]).all(), "a link joins two chromosomes"

    _path = mo.notebook_dir().parents[1] / "results" / "2026-12-04_pysceptre" / "day2_ihw_links.bedpe"
    _bedpe.to_csv(_path, sep="\t", index=False, header=False)
    mo.md(
        f"Wrote {len(_bedpe):,} IHW links (q < {FDR}; {(_hits['fold_change'] < 1).sum()} negative in red, "
        f"{(_hits['fold_change'] > 1).sum()} positive in blue) to `{_path}`; score = −log10 IHW q"
    )


@app.cell(hide_code=True)
def md_helpers(mo):
    mo.md(r"""
    ## Helpers

    The functions the steps above call. marimo runs cells in the order their
    variables require, not in page order, so they can live down here.
    """)


@app.cell(hide_code=True)
def run_trans_pairs_fn(
    N_JOBS,
    SEED,
    SIDE,
    TRANS_CHUNKS_PER_CALL,
    TRANS_N_NONZERO_CNTRL,
    TRANS_N_NONZERO_TRT,
    covariate_matrix,
    discovery_pairs,
    gene_fits,
    gene_ids,
    grna_target_cells,
    mo,
    np,
    pairs_qc,
    pd,
    pysceptre,
    response_matrix,
    trans_layout,
):
    from pysceptre.pipeline.trans import trans_fit_chunks as _fit_chunks


    def run_trans_pairs(pairs, title, p_exact_below=0.05):
        """Test element-gene pairs with discovery's trans test, as trans_results does: the trans pairwise QC, then
        the passing pairs in discovery's own fit chunks, TRANS_CHUNKS_PER_CALL chunks per call. A p-value below
        `p_exact_below` is exact; a test known to be above it stops early."""
        _passing = pairs_qc.loc[pairs_qc["pass_qc"], ["grna_target", "response_id"]]
        _reference = discovery_pairs[["response_id", "grna_target"]].merge(_passing, on=["grna_target", "response_id"])
        _qc = pysceptre.pipeline.power.annotate_pairwise_qc(
            pairs[["response_id", "grna_target"]],
            response_matrix,
            gene_ids,
            grna_target_cells,
            response_matrix.shape[1],
            n_nonzero_trt_thresh=TRANS_N_NONZERO_TRT,
            n_nonzero_cntrl_thresh=TRANS_N_NONZERO_CNTRL,
        )
        _tested = _qc.loc[_qc["pass_qc"], ["response_id", "grna_target"]].copy()
        _chunks = _fit_chunks(grna_target_cells, _reference, response_matrix.shape[1], target_chunk_size=200, chunk_memory_gb=1.0)
        assert (len(_chunks[0]), len(_chunks)) == trans_layout, "discovery's fit chunks did not rebuild"
        _chunk_of = {_t: _i for _i, _chunk in enumerate(_chunks) for _t in _chunk}
        _tested["chunk"] = _tested["grna_target"].map(_chunk_of)
        assert _tested["chunk"].notna().all(), "an element outside discovery's fit chunks"
        _ids = np.sort(_tested["chunk"].unique())
        _calls = [_ids[_i : _i + TRANS_CHUNKS_PER_CALL] for _i in range(0, len(_ids), TRANS_CHUNKS_PER_CALL)]
        _parts = [
            pysceptre.run_trans_analysis(
                response_matrix,
                gene_ids,
                covariate_matrix,
                grna_target_cells,
                _tested.loc[_tested["chunk"].isin(_call), ["response_id", "grna_target"]],
                reference_pairs=_reference,
                seed=SEED,
                side=SIDE,
                expected_fit_chunks=trans_layout,
                fit_chunk_ids=_call.tolist(),
                gene_fits=gene_fits,
                p_exact_below=p_exact_below,
                n_jobs=N_JOBS,
            )
            for _call in mo.status.progress_bar(_calls, title=title, show_eta=True)
        ]
        return pd.concat(_parts, ignore_index=True)

    return (run_trans_pairs,)


@app.cell
def cells_per_plot_fn():
    from hipsc_ec.guide_qc import plot_cells_per

    return (plot_cells_per,)


@app.cell
def pairs_fn():
    from hipsc_ec.guide_qc import pair_table

    return (pair_table,)


@app.cell
def guide_qc_fns():
    from hipsc_ec.guide_qc import calls_by_threshold, plot_by_group, plot_calls_by_threshold, plot_depth, plot_one_channel, plot_replicates
    from hipsc_ec.style import headline, house_style

    return headline, house_style


@app.cell
def pairwise_qc_plot_fn():
    from hipsc_ec.guide_qc import plot_pairwise_qc

    return (plot_pairwise_qc,)


@app.cell
def calibration_fns():
    from hipsc_ec.guide_qc import guide_cells

    return (guide_cells,)


@app.cell
def power_plot_fn():
    from hipsc_ec.sceptre import plot_powered_by_effect

    return (plot_powered_by_effect,)


@app.cell(hide_code=True)
def ihw_plot_fn():
    from hipsc_ec.sceptre import plot_hits_by_stratum, plot_ihw_weights, plot_pvalues_by_stratum

    return plot_hits_by_stratum, plot_ihw_weights, plot_pvalues_by_stratum


@app.cell(hide_code=True)
def long_range_plot_fn():
    from hipsc_ec.sceptre import links_vs_trans, plot_links_vs_trans


    return links_vs_trans, plot_links_vs_trans


@app.cell(hide_code=True)
def trans_level_fn():
    from hipsc_ec.sceptre import above_background_at_cutoffs


    return (above_background_at_cutoffs,)


@app.cell(hide_code=True)
def dctap_fns():
    from hipsc_ec import dctap


    return (dctap,)


if __name__ == "__main__":
    app.run()
