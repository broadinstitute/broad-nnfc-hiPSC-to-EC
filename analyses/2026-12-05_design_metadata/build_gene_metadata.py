import marimo

__generated_with = "0.26.1"
app = marimo.App(width="medium")


@app.cell(hide_code=True)
def title(mo):
    mo.md(r"""
    # Gene metadata from the original files

    Builds `metadata_genes_final.tsv`, one row per TAP-seq primer pair, from the original files in
    `metadata/legacy/` and GENCODE v43, and the figure of target genes by gene label:

    1. find the v43 gene of each primer pair from the transcripts that carry both its primers;
    2. add the legacy annotations: each gene's label, and the locus it was read out for.

    Terms follow `GLOSSARY.md` (target gene, gene label, index gene, readout locus gene).
    Run: `pixi run marimo edit build_gene_metadata.py`, or `pixi run python build_gene_metadata.py`.
    Outputs go to `results/2026-12-05_design_metadata/genes/`.
    """)


@app.cell
def import_marimo():
    import marimo as mo

    return (mo,)


@app.cell
def imports():
    import gzip
    import re

    import ahocorasick
    import econstyle as es

    import pandas as pd

    from common import GENES_OUT, GTF_V43, LEGACY, TRANSCRIPTS_V43, check_inputs

    return (
        GENES_OUT,
        GTF_V43,
        LEGACY,
        TRANSCRIPTS_V43,
        ahocorasick,
        check_inputs,
        es,
        gzip,
        pd,
        re,
    )


@app.cell
def inputs(LEGACY, check_inputs, pd):
    check_inputs()  # stops if an original or a reference file changed (legacy.md5, references.md5)
    raw = pd.read_csv(LEGACY / "genes" / "metadata_genes_raw.csv", dtype=str)  # 8 batch-4 tubes: well "NA" -> empty
    lab = pd.read_csv(LEGACY / "genes" / "all_genes_for_primer_design_w_tpm_legacy.tsv", sep="\t", dtype=str, keep_default_na=False)
    loci = pd.read_csv(LEGACY / "ec_screen_16_loci_2mb_info_raw.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert raw["inner_primer"].is_unique, "an inner primer names one primer pair"
    return lab, loci, raw


@app.cell
def gene_counts(lab, mo, raw):
    # the legacy annotations' types are the gene labels; two are renamed to the glossary's words
    gene_labels = lab[["gene_name"]].assign(
        gene_label=lab["type"].str.lower().replace({"locus_gene": "readout_locus_gene", "p2_housekeeping": "housekeeping"}),
        has_primer_pair=lab["gene_name"].isin(set(raw["intended_target_gene_symbol"])),
    )
    assert lab["gene_name"].is_unique
    no_primers = sorted(gene_labels.loc[~gene_labels["has_primer_pair"], "gene_name"])
    label_counts = gene_labels.loc[gene_labels["has_primer_pair"], "gene_label"].value_counts()

    _pairs_per_gene = raw["intended_target_gene_symbol"].value_counts()
    _two = sorted(_pairs_per_gene[_pairs_per_gene > 1].index)
    mo.md(f"""
    ## The panel

    **{len(raw)} primer pairs** read out **{raw["intended_target_gene_symbol"].nunique()} target genes**:
    {len(_two)} genes have two pairs ({", ".join(_two)}). The legacy annotations name {len(lab)} genes;
    {", ".join(no_primers)} has no primer pair. Each target gene has exactly one gene label:
    {", ".join(f"{n} {r.replace('_', ' ')}" for r, n in label_counts.items())}.
    """)
    return gene_labels, label_counts, no_primers


@app.cell
def label_figure(GENES_OUT, es, label_counts, mo, re):
    _counts = label_counts.sort_values(ascending=False)
    with es.style("paper", journal="generic"):
        label_fig, _ax = es.figure("1col", height_mm=45)
        _ax.barh([re.sub(r"^d(\d)", r"Day \1", r).replace("_", " ").capitalize() for r in _counts.index], _counts.to_numpy(), height=es.marks()["bar_fill"])
        _ax.invert_yaxis()
        for _y, _n in enumerate(_counts.to_numpy()):
            _ax.text(_n + 3, _y, f"{_n}", va="center")
        _ax.set_xlabel("Target genes")
        _ax.grid(axis="y", visible=False)  # gridlines only along the value axis
        _ax.grid(axis="x", visible=True)
        _ax.xaxis.set_ticks_position("top")  # horizontal bars: value axis on top
        _ax.xaxis.set_label_position("top")
        label_caption = es.chrome(
            label_fig, "Most target genes are read out for a locus", "Target genes by gene label",
            source="metadata/legacy/genes/all_genes_for_primer_design_w_tpm_legacy.tsv",
        )
        (GENES_OUT / "figures").mkdir(parents=True, exist_ok=True)
        es.save(label_fig, GENES_OUT / "figures" / "gene_labels", formats=("pdf", "svg", "png"),
                source_data=_counts.rename_axis("gene_label").reset_index(name="target_genes"),
                alt="Bar chart of the panel's target genes by gene label.")
    mo.image(GENES_OUT / "figures" / "gene_labels.png", width=700)


@app.cell(hide_code=True)
def tap_md(mo):
    mo.md(r"""
    ## TAP-seq primers

    The screen is read out by TAP-seq (targeted Perturb-seq; Schraivogel et al., *Nat. Methods* 2020):
    instead of the whole transcriptome, each cell's 3' cDNA is amplified only at the target genes, by
    gene-specific PCR. Each target gene has a **primer pair**, two primers used one after the other:

    - the **outer primer**, for the first PCR, further from the transcript's 3' end;
    - the **inner primer**, for a second, nested PCR inside the first product, closer to the 3' end. It
      carries the sequencing adapter (`inner_primer_adapter`).

    Both primers are written as the transcript's own sequence, so a transcript that contains both is one
    the pair amplifies. That is how the next step finds each primer pair's gene.
    """)


@app.cell(hide_code=True)
def search_md(mo):
    mo.md(r"""
    ## 1. Primer pairs to v43 genes

    One pass over the v43 transcripts finds every inner primer at once (an Aho-Corasick automaton);
    a primer pair hits a gene when one of its transcripts carries both primers.
    """)


@app.cell
def search(TRANSCRIPTS_V43, ahocorasick, gzip, pd, raw):
    _outer_of = dict(zip(raw["inner_primer"], raw["outer_primer"]))
    _automaton = ahocorasick.Automaton()
    for _inner in _outer_of:
        _automaton.add_word(_inner, _inner)
    _automaton.make_automaton()

    def _transcripts(path):
        header, seq = None, []
        with gzip.open(path, "rt") as f:
            for line in f:
                if line.startswith(">"):
                    if header:
                        yield header, "".join(seq)
                    header, seq = line[1:].rstrip(), []
                else:
                    seq.append(line.rstrip())
        yield header, "".join(seq)

    _rows = []
    for _header, _seq in _transcripts(TRANSCRIPTS_V43):
        _f = _header.split("|")  # transcript_id|gene_id|OTTHUMG|OTTHUMT|transcript_name|gene_name|length|biotype|
        for _inner in {m for _, m in _automaton.iter(_seq)}:
            if _outer_of[_inner] in _seq:
                _rows.append({"inner_primer": _inner, "gene_id": _f[1].split(".")[0],
                              "gene_symbol": _f[5], "transcript_type": _f[7], "transcript_id": _f[0]})
    hits = pd.DataFrame(_rows)
    hit_genes = hits.drop_duplicates(["inner_primer", "gene_id"])
    return (hit_genes,)


@app.cell
def gene_types(GTF_V43, gzip):
    # GENCODE gene type of every v43 gene, from the GTF's gene lines (~3 s)
    gene_type_of = {}
    with gzip.open(GTF_V43, "rt") as _f:
        for _line in _f:
            if "\tgene\t" in _line:
                _attrs = _line.split("\t")[8]
                _id = _attrs.split('gene_id "', 1)[1].split('"', 1)[0].split(".")[0]
                gene_type_of[_id] = _attrs.split('gene_type "', 1)[1].split('"', 1)[0]
    return (gene_type_of,)


@app.cell(hide_code=True)
def rule_md(mo):
    mo.md(r"""
    The rule, per primer pair, with its legacy symbol (as written in `metadata_genes_raw.csv`):

    1. a hit gene carries the legacy symbol: that gene, even if others are hit too;
    2. otherwise exactly one gene is hit: a rename;
    3. otherwise stop. The build also stops unless the renames are exactly the four known ones.
    """)


@app.cell
def mapping(hit_genes, pd, raw):
    EXPECTED_RENAMES = {"KIAA1211": "CRACD", "C5ORF22": "C5orf22", "H2AFV": "H2AZ2", "KIAA0100": "BLTP2"}

    _rows = []
    for _p in raw.itertuples():
        _g = hit_genes[hit_genes["inner_primer"] == _p.inner_primer]
        _same = _g[_g["gene_symbol"] == _p.intended_target_gene_symbol]
        if len(_same) == 1:
            _gene = _same.iloc[0]
        elif len(_same) == 0 and len(_g) == 1:
            _gene = _g.iloc[0]
        else:
            raise SystemExit(f"{_p.well} {_p.intended_target_gene_symbol}: {len(_g)} genes hit, "
                             f"{len(_same)} with the legacy symbol")
        _others = _g[_g["gene_id"] != _gene["gene_id"]]
        _rows.append({
            "inner_primer": _p.inner_primer,
            "legacy_symbol": _p.intended_target_gene_symbol,
            "intended_target_gene_id": _gene["gene_id"],
            "intended_target_gene_symbol": _gene["gene_symbol"],
            "also_hits_gene_ids": ";".join(sorted(_others["gene_id"])),
        })
    mapped = pd.DataFrame(_rows)

    _renamed = mapped[mapped["legacy_symbol"] != mapped["intended_target_gene_symbol"]]
    renames = dict(zip(_renamed["legacy_symbol"], _renamed["intended_target_gene_symbol"]))
    if renames != EXPECTED_RENAMES:
        raise SystemExit(f"renames changed: {renames}")
    return mapped, renames


@app.cell
def show_mapping(gene_type_of, mapped, mo):
    _renamed = mapped[mapped["legacy_symbol"] != mapped["intended_target_gene_symbol"]]
    _shared = mapped[mapped["also_hits_gene_ids"] != ""]
    _unintended = _shared.assign(unintended_gene_id=_shared["also_hits_gene_ids"].str.split(";")).explode("unintended_gene_id")
    _unintended["unintended_gene_type"] = _unintended["unintended_gene_id"].map(gene_type_of)
    mo.vstack([
        mo.md(f"**{len(mapped)} primer pairs**, {mapped['intended_target_gene_id'].nunique()} genes. "
              f"Renames: {', '.join(f'{r.legacy_symbol} → {r.intended_target_gene_symbol} ({r.intended_target_gene_id})' for r in _renamed.itertuples())}. "
              f"**{len(_shared)} pairs also hit another gene** (a readthrough or a novel gene "
              "overlapping the target), so some of their reads may come from it:"),
        _unintended[["legacy_symbol", "intended_target_gene_symbol", "intended_target_gene_id",
                 "unintended_gene_id", "unintended_gene_type"]],
    ])


@app.cell(hide_code=True)
def lab_md(mo):
    mo.md(r"""
    ## 2. The legacy annotations

    - **Gene label**: the `type` of the gene in the legacy annotations, exactly one per gene.
    - **Index gene** and **readout locus gene**: from the design's loci file (`central_gene`,
      `gene_names`), whatever the gene's position. `index_gene` names the locus by its index gene, in v43.
    """)


@app.cell
def annotate(gene_labels, loci, mapped, renames):
    _label = dict(zip(gene_labels["gene_name"], gene_labels["gene_label"]))

    _index_of = {}  # legacy symbol -> index gene (v43) of the locus the design lists it in
    for _l in loci.itertuples():
        for _g in _l.gene_names.split(";"):
            assert _g not in _index_of, f"{_g} is in two loci"
            _index_of[_g] = renames.get(_l.central_gene, _l.central_gene)

    genes = mapped.copy()
    genes["gene_label"] = genes["legacy_symbol"].map(_label)
    assert genes["gene_label"].notna().all(), "every primer pair's gene has a gene label"
    genes["is_index_gene"] = genes["legacy_symbol"].isin(set(loci["central_gene"]))
    genes["index_gene"] = genes["legacy_symbol"].map(_index_of).fillna("")
    # a readout locus gene is exactly a gene the design lists in a locus (GLOSSARY.md)
    assert ((genes["gene_label"] == "readout_locus_gene") == (genes["index_gene"] != "")).all()
    return (genes,)


@app.cell
def write(GENES_OUT, genes, mo, no_primers, raw):
    COLUMNS = ["intended_target_gene_id", "intended_target_gene_symbol", "legacy_symbol", "gene_label",
               "is_index_gene", "index_gene", "also_hits_gene_ids", "outer_primer", "inner_primer",
               "inner_primer_adapter", "well", "batch"]
    target_genes = raw.drop(columns="intended_target_gene_symbol").merge(genes, on="inner_primer", validate="1:1")[COLUMNS].fillna("")
    GENES_OUT.mkdir(parents=True, exist_ok=True)
    target_genes.to_csv(GENES_OUT / "metadata_genes_final.tsv", sep="\t", index=False)
    mo.vstack([
        mo.md(f"Wrote `{(GENES_OUT / 'metadata_genes_final.tsv').name}`: {len(target_genes)} primer pairs. "
              f"Gene labels: {target_genes['gene_label'].value_counts().to_dict()}. "
              f"Index genes: {int(target_genes['is_index_gene'].sum())}. "
              f"In the legacy annotations without a primer pair: {', '.join(no_primers) or 'none'}."),
        target_genes,
    ])


if __name__ == "__main__":
    app.run()
