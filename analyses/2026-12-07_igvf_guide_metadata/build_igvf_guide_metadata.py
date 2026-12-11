import marimo

__generated_with = "0.26.1"
app = marimo.App(width="medium")


@app.cell(hide_code=True)
def title(mo):
    mo.md(r"""
    # IGVF guide metadata

    Annotates the guides and the elements and writes the IGVF per-guide table, all with cau's own
    functions, in memory. It reads the outputs of `2026-12-07_guide_element_mapping` (the alignment,
    the one-row-per-guide mapping and `elements.tsv`) and of `2026-12-05_design_metadata` (the
    positive control pairs and the target genes). Terms follow `GLOSSARY.md`.

    Run after `build_guide_element_mapping.py`: `pixi run edit build_igvf_guide_metadata.py`.
    Everything goes to `results/2026-12-07_igvf_guide_metadata/guide_metadata/`, which
    `metadata/guide_metadata` links to.
    """)


@app.cell
def import_marimo():
    import marimo as mo

    return (mo,)


@app.cell
def imports():
    import hashlib
    from pathlib import Path

    import pandas as pd
    from crispr_analysis_utils import element_mapping as em
    from crispr_analysis_utils import guide_annotation as ga
    from crispr_analysis_utils import igvf_export as ie
    from crispr_analysis_utils.guide_annotation import summary as ga_summary

    return Path, em, ga, ga_summary, hashlib, ie, pd


@app.cell
def paths(Path, hashlib):
    HERE = Path(__file__).resolve().parent
    REPO = HERE.parents[1]
    OUT = REPO / "results" / "2026-12-07_igvf_guide_metadata"
    FINAL = OUT / "guide_metadata"
    MAPPING = REPO / "results" / "2026-12-07_guide_element_mapping"
    DESIGN = REPO / "results" / "2026-12-05_design_metadata"
    STORE = Path.home() / "Annotations/HG38/GENCODE/gencode.v43.annotation.parquet"
    # one TSS per protein-coding gene, for the guide annotation and the IGVF table alike (user's choice, 2026-12-07)
    TSS = Path.home() / "Annotations/HG38/GENCODE/gencode.v43.protein_coding.TSS1bp.bed6"

    def md5(path):
        h = hashlib.md5()
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        return h.hexdigest()

    def check_inputs():
        """Stop unless every reference file matches inputs.md5 (`~/` paths are under home)."""
        bad = []
        for line in (HERE / "inputs.md5").read_text().splitlines():
            expected, name = line.split("  ", 1)
            path = Path(name).expanduser() if name.startswith("~") else REPO / name
            if not path.exists():
                bad.append(f"missing: {path}")
            elif md5(path) != expected:
                bad.append(f"changed: {path}")
        if bad:
            raise SystemExit("input check failed:\n  " + "\n  ".join(bad))

    return DESIGN, FINAL, MAPPING, OUT, STORE, TSS, check_inputs, md5


@app.cell(hide_code=True)
def inputs_md(mo):
    mo.md(r"""
    ## 1. Inputs

    The GENCODE store and the TSS file must match `inputs.md5`. The mapping must hold every guide of the
    alignment once, every element it names must be in `elements.tsv` (or be a tier name for a guide on
    no element), and every positive control pair must name an element.
    """)


@app.cell
def inputs(DESIGN, MAPPING, check_inputs, mo, pd):
    check_inputs()

    # an alias is a name: 0001 stays 0001, and only a blank cell is missing (as cau reads it)
    alignment = pd.read_csv(MAPPING / "alignments" / "guide_genome_annotation.tsv", sep="\t",
                            dtype={"alias": str, "chr": str}, keep_default_na=False, na_values=[""],
                            low_memory=False)
    mapping = pd.read_csv(MAPPING / "guides" / "guide_element_mapping.tsv", sep="\t",
                          dtype={"chr": str, "has_pam": str}, keep_default_na=False, na_values=[""])
    elements = pd.read_csv(MAPPING / "guides" / "elements.tsv", sep="\t", dtype={"chrom": str},
                           keep_default_na=False)
    pairs = pd.read_csv(DESIGN / "elements" / "positive_control_pairs_raw.tsv", sep="\t", dtype=str)
    target_genes = pd.read_csv(DESIGN / "genes" / "metadata_genes_final.tsv", sep="\t", dtype=str)

    if mapping.guide_id.duplicated().any() or set(mapping.guide_id) != set(alignment.alias):
        raise SystemExit("the mapping and the alignment do not hold the same guides, once each")
    if elements.element_id.duplicated().any():
        raise SystemExit("two elements share an id")
    _unknown = set(mapping.element_id) - set(elements.element_id) - {"safe_targeting", "non_targeting"}
    if _unknown:
        raise SystemExit(f"the mapping names elements not in elements.tsv: {sorted(_unknown)[:5]}")
    if not set(pairs.element_id) <= set(elements.element_id):
        raise SystemExit("a positive control pair names no element")

    mo.md(f"""
    **{len(mapping):,} guides**, **{len(elements):,} elements** by role
    {elements.design_role.value_counts().to_dict()}, **{len(pairs)} positive control pairs**,
    **{target_genes.intended_target_gene_id.nunique()} target genes**.
    """)
    return alignment, elements, mapping, pairs, target_genes


@app.cell(hide_code=True)
def annotation_md(mo):
    mo.md(r"""
    ## 2. Guide annotation

    cau's `annotate_sites` on **the one site per guide the mapping chose**, so the annotation describes
    the same site as the IGVF table, and the 19 guides placed by near-match are annotated too. TSSs are
    the protein-coding TSS file, as for the IGVF table; promoter window 1 kb and distance from the
    midpoint are v3's. A
    guide gets one row per gene it falls in, so the table has more rows than guides; one with no site
    (non-targeting) has none.
    """)


@app.cell
def annotation(STORE, TSS, alignment, ga, mapping, mo):
    store = ga.load_store(STORE)
    # the file's 8th column is the gene type, which cau would read as a transcript id
    tss = ga.read_promoters(TSS).assign(enst="")

    _placed = mapping.dropna(subset=["chr"])
    sites = _placed.assign(start=_placed.start.astype("int64"), end=_placed.end.astype("int64")).reset_index(drop=True)
    if not (sites.end - sites.start).eq(20).all():
        raise SystemExit("a site is not a 20 bp protospacer")
    # cau's cut site, 3 bp 5' of the PAM; the near-match sites have none in the alignment, so it is computed
    sites["target_site"] = sites.start + sites.strand.map({"+": 17, "-": 3})
    _theirs = (alignment.dropna(subset=["chr"]).rename(columns={"guide_id": "sequence_id", "alias": "guide_id"})
               .astype({"start": "int64", "target_site": "int64"}))
    _check = sites.merge(_theirs, on=["guide_id", "chr", "start"], suffixes=("", "_cau"))
    if not (_check.target_site == _check.target_site_cau).all():
        raise SystemExit("the cut site differs from cau's own")

    guide_annotation = ga.annotate_sites(
        sites[["guide_id", "spacer", "chr", "start", "end", "strand", "target_site"]], store,
        tss, promoter_window=1000, distance_from="midpoint")

    mo.md(f"""
    **{guide_annotation.guide_id.nunique():,} guides** annotated on {len(sites):,} sites
    ({(sites.site_evidence == "near_match").sum()} near-matches), {len(guide_annotation):,} rows;
    the cut site agrees with cau's on all {len(_check):,} sites the alignment holds.
    By location {guide_annotation.location.value_counts().to_dict()}.
    """)
    return guide_annotation, store, tss


@app.cell(hide_code=True)
def positive_md(mo):
    mo.md(r"""
    ## 3. Positive controls

    An element is a **positive control** when it is a validated enhancer or a TSS-targeting element,
    however it came to be one (the review's new TSS windows of CTNND1, ZNF609, VKORC1 and PYCARD
    included), or when it is any other element overlapping the TSS of a target gene (the TSS file's).

    Its genes, which become `putative_target_genes`: the positive control pairs, the intended gene of
    every TSS-targeting element, and the target gene whose TSS another element overlaps. These are
    passed to cau as measured, so it never falls back to the nearest TSS for them.
    """)


@app.cell
def positive(TSS, elements, em, ie, mo, pairs, pd, target_genes, tss):
    _target_tss = tss[tss.ensg.isin(set(target_genes.intended_target_gene_id))]
    _no_tss = set(target_genes.intended_target_gene_id) - set(_target_tss.ensg)
    if _no_tss:
        raise SystemExit(f"target genes with no TSS in {TSS.name}: {sorted(_no_tss)}")

    regions = elements.rename(columns={"chrom": "Chromosome", "start": "Start", "end": "End"}).assign(
        # cau knows a validated enhancer by its own category name
        element_category=elements.design_role.replace({"validated_enhancer": ie.VALIDATED}))[
        ["Chromosome", "Start", "End", "element_id", "element_category"]]

    # TSS points go through cau's overlap as one-base sites, named by their gene
    _points = _target_tss.rename(columns={"Chromosome": "chr", "Start": "start", "End": "end", "Strand": "strand"})
    _hits = em.map_to_elements(_points.assign(guide_id=_points.ensg)[list(em.SITE_COLUMNS)], regions)
    _hits = _hits.loc[_hits.element_id.fillna("").ne("")]

    _by_design = elements.design_role.isin(["tss_targeting", "validated_enhancer"])
    _at_tss = _hits.loc[~_hits.element_id.isin(elements.element_id[_by_design]), ["element_id", "guide_id"]]
    positive_elements = set(elements.element_id[_by_design]) | set(_at_tss.element_id)

    _tss_targeting = elements.loc[elements.design_role == "tss_targeting"]
    if (_tss_targeting.intended_gene_id == "").any():
        raise SystemExit("a TSS-targeting element has no intended gene")
    element_genes = pd.concat([
        pairs[["element_id", "intended_target_gene_id"]],
        _tss_targeting[["element_id", "intended_gene_id"]].rename(columns={"intended_gene_id": "intended_target_gene_id"}),
        _at_tss.rename(columns={"guide_id": "intended_target_gene_id"}),
    ], ignore_index=True).drop_duplicates()
    _no_gene = positive_elements - set(element_genes.element_id)
    if _no_gene:
        raise SystemExit(f"positive control elements with no gene: {sorted(_no_gene)[:5]}")
    known = element_genes.groupby("element_id", sort=False).intended_target_gene_id.apply(list).to_dict()

    mo.md(f"""
    **{len(positive_elements):,} positive control elements**:
    {elements.loc[elements.element_id.isin(positive_elements), "design_role"].value_counts().to_dict()};
    {_at_tss.element_id.nunique()} of them only because they overlap a target gene's TSS
    ({", ".join(sorted(set(_at_tss.guide_id.map(dict(zip(target_genes.intended_target_gene_id, target_genes.intended_target_gene_symbol)))))) or "none"}).
    {sum(len(g) > 1 for g in known.values())} elements name more than one gene.
    """)
    return known, positive_elements, regions


@app.cell(hide_code=True)
def elements_md(mo):
    mo.md(r"""
    ## 4. Element annotation

    cau's `classify_elements` on every element: what it overlaps in the genome (`genomic_element`,
    `element_location`), what it names as its target, and its genes. Promoter means within 2 kb of a TSS
    of the TSS file, the IGVF format's own threshold. `genomic_element` comes from the genome alone, so
    a TSS-targeting element at a gene's other TSS can be an exon; whether it is a positive control is
    the column beside it.

    The one exception is cau's own: it calls every validated enhancer an `enhancer`, wherever it lies.
    A validated enhancer within 2 kb of its own target gene's TSS is that gene's promoter, so it goes to
    cau untagged and is classified like any other element. One at another gene's TSS stays an
    `enhancer`, so that it is never taken for its target's promoter (user's choice, 2026-12-11).
    """)


@app.cell
def element_annotation_cell(elements, ie, known, mo, pd, positive_elements, regions, store, tss):
    _validated = regions[regions.element_category == ie.VALIDATED]
    _genome = ie.classify_elements(_validated.assign(element_category=""), store, tss,
                                   promoter_window=ie.PROMOTER_WINDOW, genes=known)
    _near = (_validated.assign(ensg=_validated.element_id.map(known)).explode("ensg")
             .merge(tss[["Chromosome", "Start", "ensg"]], on=["Chromosome", "ensg"], suffixes=("", "_tss")))
    _own_tss = set(_near.element_id[(_near.Start_tss > _near.Start - ie.PROMOTER_WINDOW)
                                    & (_near.Start_tss < _near.End + ie.PROMOTER_WINDOW)])
    _at_promoter = set(_genome.element_id[_genome.genomic_element == ie.PROMOTER])
    _own_promoter = _at_promoter & _own_tss

    classified = ie.classify_elements(
        regions.assign(element_category=regions.element_category.mask(regions.element_id.isin(_own_promoter), "")),
        store, tss, promoter_window=ie.PROMOTER_WINDOW, genes=known)
    if not classified.genomic_element[classified.element_id.isin(_own_promoter)].eq(ie.PROMOTER).all():
        raise SystemExit("a validated enhancer at its own gene's TSS is not a promoter")

    element_annotation = (
        elements[["chrom", "start", "end", "element_id", "design_role"]]
        .merge(classified.drop(columns=["Chromosome", "Start", "End", "element_category"]),
               on="element_id", how="left", validate="one_to_one")
        .assign(positive_control=lambda d: d.element_id.isin(positive_elements))
    )
    if len(element_annotation) != len(elements) or element_annotation.genomic_element.isna().any():
        raise SystemExit("an element was not classified")

    mo.md(f"""
    Of {len(_validated)} validated enhancers, **{len(_own_promoter)}** sit at their own gene's TSS and are
    promoters; at another gene's TSS, so still enhancers: {", ".join(sorted(_at_promoter - _own_tss)) or "none"}.

    **{len(element_annotation):,} elements** by class and role:

    {pd.crosstab(element_annotation.design_role, element_annotation.genomic_element).to_markdown()}
    """)
    return classified, element_annotation


@app.cell(hide_code=True)
def igvf_md(mo):
    mo.md(r"""
    ## 5. The IGVF table

    cau's `build_table`, one row per guide, from the mapping. Three things are said to it first:

    - it keys guides by sequence, so the mapping's guide names are swapped for the alignment's ids;
    - a guide on one of the safe-targeting elements the review made is safe-targeting, not targeting;
    - a guide on a positive control element is described by that element, even where the mapping
      kept a peak it overlaps more.

    `type` is then `positive control` for every targeting guide on a positive control element; cau is
    told no category of its own, so the rule above is the only one. The 19 guides placed by
    near-match have no site in the alignment, so their `pam` is `NNN`.
    """)


@app.cell
def igvf(alignment, classified, elements, ie, mapping, mo, positive_elements):
    _sequence_id = alignment.drop_duplicates("alias").set_index("alias").guide_id

    _on = mapping.element_id.where(mapping.element_id.isin(elements.element_id), "")  # tier names are no element
    # element_ids gathers every site of a guide, so only a positive control element holding the row's own
    # site may describe it (Enhancers_37650's PAM-less second site is on ZNF441's TSS, its own on a peak)
    _bounds = elements.set_index("element_id")[["chrom", "start", "end"]]

    def _holds(e, c, s, t):
        return _bounds.at[e, "chrom"] == c and _bounds.at[e, "start"] < t and s < _bounds.at[e, "end"]

    _positive = [sorted(e for e in set(ids.split(";")) & positive_elements if _holds(e, c, s, t))
                 for ids, c, s, t in zip(mapping.element_ids.fillna(""), mapping.chr, mapping.start, mapping.end)]
    igvf_element = [e if e in positive_elements or not p else p[0] for e, p in zip(_on, _positive)]
    _swapped = [g for g, e, o in zip(mapping.guide_id, igvf_element, _on) if e != o]

    _safe = set(elements.element_id[elements.design_role == "safe_targeting"])
    _for_cau = mapping.assign(
        guide_id=mapping.guide_id.map(_sequence_id),
        element_id=igvf_element,
        target_class=mapping.target_class.mask([e in _safe for e in igvf_element], "safe_targeting"),
    )
    guide_metadata = ie.build_table(alignment, _for_cau, classified, positive_categories=())

    _is_positive = guide_metadata.guide_id.map(dict(zip(mapping.guide_id, [e in positive_elements for e in igvf_element])))
    guide_metadata["type"] = guide_metadata.type.mask(_is_positive & guide_metadata.type.eq(ie.TARGETING), ie.POSITIVE)

    _near = set(mapping.guide_id[mapping.site_evidence == "near_match"])
    guide_metadata["pam"] = guide_metadata.pam.mask(guide_metadata.guide_id.isin(_near), "NNN")

    if len(guide_metadata) != len(mapping) or guide_metadata.guide_id.duplicated().any():
        raise SystemExit("the IGVF table does not hold every guide once")
    _moved = len(_swapped)

    mo.md(f"""
    **{len(guide_metadata):,} guides** by type {guide_metadata.type.value_counts().to_dict()},
    targeting {guide_metadata.targeting.value_counts().to_dict()}.
    {_moved} guides described by a positive control element instead of the peak the mapping kept.
    Mapped guides with no PAM: {(guide_metadata.pam.isna() & guide_metadata.guide_chr.notna()).sum()}.
    """)
    return (guide_metadata,)


@app.cell
def write(FINAL, OUT, element_annotation, ga_summary, guide_annotation, guide_metadata, ie, md5, mo):
    FINAL.mkdir(parents=True, exist_ok=True)
    _files = {
        "guide_gene_annotation.tsv": lambda p: ga_summary.write_annotation_tsv(p, guide_annotation),
        "guide_gene_annotation_columns.yaml": ga_summary.write_columns_yaml,
        "element_annotation.tsv": lambda p: element_annotation.to_csv(p, sep="\t", index=False),
        "guide_metadata.tsv": lambda p: ie.write_table(p, guide_metadata),
        "guide_metadata_columns.yaml": ie.write_columns_yaml,
    }
    for _name, _write in _files.items():
        _write(FINAL / _name)

    mo.md("\n".join(f"- `{(FINAL / n).relative_to(OUT.parents[1])}`, md5 `{md5(FINAL / n)}`" for n in _files))


if __name__ == "__main__":
    app.run()
