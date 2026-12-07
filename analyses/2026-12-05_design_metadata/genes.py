import marimo

__generated_with = "0.26.1"
app = marimo.App(width="medium")


@app.cell(hide_code=True)
def title(mo):
    mo.md(r"""
    # Target genes from the original files

    Builds `target_genes.tsv`, one row per TAP-seq primer pair, from the original files in
    `metadata/legacy/` and GENCODE v43:

    1. find the v43 gene of each primer pair from the transcripts that carry both its primers;
    2. add the lab's annotations: each gene's readout role, and the locus it was read out for;
    3. compare with the frozen `metadata_genes_final.csv`.

    Terms follow `GLOSSARY.md` (target gene, readout role, index gene, readout locus gene).
    Run: `pixi run marimo edit genes.py`, or `pixi run python genes.py` to just write the table.
    """)
    return


@app.cell
def import_marimo():
    import marimo as mo

    return (mo,)


@app.cell
def imports():
    import gzip

    import ahocorasick

    import pandas as pd

    from common import LEGACY, OUT, TRANSCRIPTS_V43, check_inputs

    return LEGACY, OUT, TRANSCRIPTS_V43, ahocorasick, check_inputs, gzip, pd


@app.cell
def inputs(LEGACY, check_inputs, pd):
    check_inputs()  # stops if an original or a reference file changed (legacy.md5, references.md5)
    raw = pd.read_csv(LEGACY / "genes" / "metadata_genes_raw.csv", dtype=str)  # 8 batch-4 tubes: well "NA" -> empty
    lab = pd.read_csv(LEGACY / "genes" / "all_genes_for_primer_design_w_tpm_legacy.tsv", sep="\t", dtype=str, keep_default_na=False)
    loci = pd.read_csv(LEGACY / "ec_screen_16_loci_2mb_info_raw.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert raw["inner_primer"].is_unique, "an inner primer names one primer pair"
    return lab, loci, raw


@app.cell(hide_code=True)
def search_md(mo):
    mo.md(r"""
    ## 1. Primer pairs to v43 genes

    One pass over the v43 transcripts finds every inner primer at once (an Aho-Corasick automaton);
    a primer pair hits a gene when one of its transcripts carries both primers.
    """)
    return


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


@app.cell(hide_code=True)
def rule_md(mo):
    mo.md(r"""
    The rule, per primer pair, with its legacy symbol (as written in `metadata_genes_raw.csv`):

    1. a hit gene carries the legacy symbol: that gene, even if others are hit too;
    2. otherwise exactly one gene is hit: a rename;
    3. otherwise stop. The build also stops unless the renames are exactly the four known ones.
    """)
    return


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
            "also_hits": ";".join(f"{s} ({t})" for s, t in sorted(zip(_others["gene_symbol"], _others["transcript_type"]))),
        })
    mapped = pd.DataFrame(_rows)

    _renamed = mapped[mapped["legacy_symbol"] != mapped["intended_target_gene_symbol"]]
    renames = dict(zip(_renamed["legacy_symbol"], _renamed["intended_target_gene_symbol"]))
    if renames != EXPECTED_RENAMES:
        raise SystemExit(f"renames changed: {renames}")
    return mapped, renames


@app.cell
def show_mapping(mapped, mo, renames):
    _shared = mapped[mapped["also_hits"] != ""]
    mo.vstack([
        mo.md(f"**{len(mapped)} primer pairs**, {mapped['intended_target_gene_id'].nunique()} genes. "
              f"Renames: {', '.join(f'{k} → {v}' for k, v in renames.items())}. "
              f"**{len(_shared)} pairs also hit another gene** (a readthrough or a novel gene "
              "overlapping the target), so some of their reads may come from it:"),
        _shared[["legacy_symbol", "intended_target_gene_symbol", "also_hits"]],
    ])
    return


@app.cell(hide_code=True)
def lab_md(mo):
    mo.md(r"""
    ## 2. The lab's annotations

    - **Readout role**: the `type` of the gene in the lab's list, exactly one per gene.
    - **Index gene** and **readout locus gene**: from the design's loci file (`central_gene`,
      `gene_names`), whatever the gene's position. `index_gene` names the locus by its index gene, in v43.
    """)
    return


@app.cell
def annotate(lab, loci, mapped, renames):
    ROLES = {"locus_gene": "readout_locus_gene", "positive_control": "positive_control",
             "p2_housekeeping": "housekeeping", "D0_marker": "d0_marker", "D2_marker": "d2_marker",
             "D4_marker": "d4_marker"}
    assert set(lab["type"]) == set(ROLES), f"new readout roles: {set(lab['type']) - set(ROLES)}"
    assert lab["gene_name"].is_unique
    _role = dict(zip(lab["gene_name"], lab["type"].map(ROLES)))

    _index_of = {}  # legacy symbol -> index gene (v43) of the locus the design lists it in
    for _l in loci.itertuples():
        for _g in _l.gene_names.split(";"):
            assert _g not in _index_of, f"{_g} is in two loci"
            _index_of[_g] = renames.get(_l.central_gene, _l.central_gene)

    genes = mapped.copy()
    genes["readout_role"] = genes["legacy_symbol"].map(_role)
    assert genes["readout_role"].notna().all(), "every primer pair's gene has a readout role"
    genes["is_index_gene"] = genes["legacy_symbol"].isin(set(loci["central_gene"]))
    genes["index_gene"] = genes["legacy_symbol"].map(_index_of).fillna("")
    # a readout locus gene is exactly a gene the design lists in a locus (GLOSSARY.md)
    assert ((genes["readout_role"] == "readout_locus_gene") == (genes["index_gene"] != "")).all()
    no_primers = sorted(set(lab["gene_name"]) - set(genes["legacy_symbol"]))
    return genes, no_primers


@app.cell
def write(OUT, genes, mo, no_primers, raw):
    COLUMNS = ["intended_target_gene_id", "intended_target_gene_symbol", "legacy_symbol", "readout_role",
               "is_index_gene", "index_gene", "also_hits_gene_ids", "outer_primer", "inner_primer",
               "inner_primer_adapter", "well", "batch"]
    target_genes = raw.drop(columns="intended_target_gene_symbol").merge(genes, on="inner_primer", validate="1:1")[COLUMNS].fillna("")
    target_genes.to_csv(OUT / "target_genes.tsv", sep="\t", index=False)
    mo.vstack([
        mo.md(f"Wrote `{(OUT / 'target_genes.tsv').name}`: {len(target_genes)} primer pairs. "
              f"Readout roles: {target_genes['readout_role'].value_counts().to_dict()}. "
              f"Index genes: {int(target_genes['is_index_gene'].sum())}. "
              f"In the lab's list without a primer pair: {', '.join(no_primers) or 'none'}."),
        target_genes,
    ])
    return (target_genes,)


@app.cell(hide_code=True)
def compare_md(mo):
    mo.md(r"""
    ## 3. Against the frozen genes file

    `metadata_genes_final.csv` (GENCODE v44, versioned IDs) is matched on the inner primer; each of its
    columns is compared with what replaces it here. A difference is shown, not stopped on.
    """)
    return


@app.cell
def compare(OUT, mo, pd, target_genes):
    old = pd.read_csv(OUT / "metadata_genes_final.csv", dtype=str, keep_default_na=False)
    _m = old.merge(target_genes, on="inner_primer", suffixes=("_old", ""), validate="1:1")
    _role = _m["readout_role"]
    _checks = {
        "gene ID (unversioned)": _m["intended_target_gene_id_old"].str.split(".").str[0] == _m["intended_target_gene_id"],
        "gene symbol": _m["intended_target_gene_symbol_old"] == _m["intended_target_gene_symbol"],
        "is_central_gene = is_index_gene": (_m["is_central_gene"] == "True") == _m["is_index_gene"],
        "locus_central_gene = index_gene": _m["locus_central_gene"] == _m["index_gene"],
        "is_d0_marker": (_m["is_d0_marker"] == "True") == (_role == "d0_marker"),
        "is_d2_marker": (_m["is_d2_marker"] == "True") == (_role == "d2_marker"),
        "is_d4_marker": (_m["is_d4_marker"] == "True") == (_role == "d4_marker"),
        "is_housekeeping_gene": (_m["is_housekeeping_gene"] == "True") == (_role == "housekeeping"),
        "is_in_positive_control_pair = positive_control role":
            (_m["is_in_positive_control_pair"] == "True") == (_role == "positive_control"),
        **{c: _m[f"{c}_old"] == _m[c] for c in ["outer_primer", "inner_primer_adapter", "well", "batch"]},
    }
    summary = pd.DataFrame({"check": list(_checks), "differ": [int((~v).sum()) for v in _checks.values()]})
    _ok = pd.concat(list(_checks.values()), axis=1).all(axis=1)
    differences = _m.loc[~_ok, ["well", "legacy_symbol", "intended_target_gene_symbol_old",
                                 "intended_target_gene_symbol", "locus_central_gene", "index_gene", "readout_role"]]
    mo.vstack([mo.md(f"**{len(_m)} of {len(old)} primer pairs matched.**"), summary,
               mo.md(f"Primer pairs with a difference: {len(differences)}"), differences])
    return differences, summary


if __name__ == "__main__":
    app.run()
