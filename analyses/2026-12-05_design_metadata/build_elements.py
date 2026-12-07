import marimo

__generated_with = "0.26.1"
app = marimo.App(width="medium")


@app.cell(hide_code=True)
def title(mo):
    mo.md(r"""
    # Design elements from the original files

    Builds, from the original files in `metadata/legacy/` and GENCODE v43:

    1. the design's loci files, with the gene renames `build_gene_metadata.py` found;
    2. `design_elements_raw.tsv`: the peaks of each day, the validated enhancers and the TSS-targeting windows;
    3. `positive_control_pairs_raw.tsv`: element–gene pairs with a known effect.

    Design elements record the design's intent only: no merging, no dedupe and nothing that depends on
    where guides map (`docs/adr/0001`). Run after `build_gene_metadata.py`, whose genes file it reads:
    `pixi run marimo edit build_elements.py`, or `pixi run python build_elements.py` (~1 min).
    Outputs go to `results/2026-12-05_design_metadata/` (loci) and its `elements/` folder.
    """)


@app.cell
def import_marimo():
    import marimo as mo

    return (mo,)


@app.cell
def imports():
    import gzip
    import re
    from collections import defaultdict

    import pandas as pd

    from common import ELEMENTS_OUT, GENES_OUT, GTF_V43, LEGACY, OUT, check_inputs, label, lift_hg19_to_hg38

    return (
        ELEMENTS_OUT,
        GENES_OUT,
        GTF_V43,
        LEGACY,
        OUT,
        check_inputs,
        defaultdict,
        gzip,
        label,
        lift_hg19_to_hg38,
        pd,
        re,
    )


@app.cell
def constants(re):
    DAYS = {"d0_ipsc": "day0", "d2_meso": "day2", "d4_ec": "day4"}
    REGION = re.compile(r"^(chr[\w]+):(\d+)-(\d+)$")
    TSS_SUFFIX = re.compile(r"_TSS(_\d+)?$")
    # symbols in the original files that GENCODE v43 names differently
    ALIASES = {"C5ORF22": "C5orf22", "WAPAL": "WAPL", "C4ORF51": "C4orf51", "KIAA1211": "CRACD",
               "H2AFV": "H2AZ2", "KIAA0100": "BLTP2", "CCDC151": "ODAD3", "VWA9": "INTS14"}
    # promoter targets the guide library names but no original file gives coordinates for
    TSS_FROM_GENCODE = ["C2CD6", "C4orf51", "C5orf22", "INTS14", "TIMM29"]

    def region(text):
        """'chr:s-e' as written in the design (start counted from 1) -> BED (chrom, start, end)."""
        chrom, s, e = REGION.match(text).groups()
        return chrom, int(s) - 1, int(e)

    return ALIASES, DAYS, REGION, TSS_FROM_GENCODE, TSS_SUFFIX, region


@app.cell
def inputs(GENES_OUT, LEGACY, REGION, TSS_SUFFIX, check_inputs, pd):
    check_inputs()  # stops if an original or a reference file changed (legacy.md5, references.md5)
    genes = pd.read_csv(GENES_OUT / "metadata_genes_final.tsv", sep="\t", dtype=str, keep_default_na=False)
    target_ids = set(genes.intended_target_gene_id)
    _renamed = genes[genes.legacy_symbol != genes.intended_target_gene_symbol]
    renames = dict(zip(_renamed.legacy_symbol, _renamed.intended_target_gene_symbol))

    _lib = pd.read_csv(LEGACY / "guides" / "240918_EC_TAPseq_CRISPR.full.tsv", sep="\t", usecols=["guideSet", "subpool"], dtype=str)
    _sets = set(_lib["guideSet"].dropna())
    library_regions = {s for s in _sets if REGION.match(s)}
    library_tss_genes = {TSS_SUFFIX.sub("", s) for s in _sets if TSS_SUFFIX.search(s)}
    return library_regions, library_tss_genes, renames, target_ids


@app.cell
def gencode_v43(ALIASES, GTF_V43, defaultdict, gzip, pd, re):
    # one row per v43 gene: its TSS is the MANE Select one, else the 5'-most basic transcript's (~30 s)
    _genes, _tx = {}, defaultdict(list)
    _attr = lambda a, key: (m.group(1) if (m := re.search(f'{key} "([^"]+)"', a)) else None)
    with gzip.open(GTF_V43, "rt") as _f:
        for _line in _f:
            if _line.startswith("#"):
                continue
            _c = _line.split("\t", 8)
            if _c[2] not in ("gene", "transcript"):
                continue
            _gene_id = _attr(_c[8], "gene_id")
            if _gene_id.endswith("_PAR_Y"):
                continue
            _start, _end, _strand = int(_c[3]) - 1, int(_c[4]), _c[6]
            _tss = _start if _strand == "+" else _end - 1
            if _c[2] == "gene":
                _genes[_gene_id.split(".")[0]] = {"gene_id": _gene_id.split(".")[0], "gene_symbol": _attr(_c[8], "gene_name"),
                                                  "gene_type": _attr(_c[8], "gene_type"), "chrom": _c[0], "strand": _strand}
            else:
                _tags = set(re.findall(r'tag "([^"]+)"', _c[8]))
                _tx[_gene_id.split(".")[0]].append((_tss, "MANE_Select" in _tags, "basic" in _tags))
    for _gid, _g in _genes.items():
        _mane = [t for t, is_mane, _ in _tx[_gid] if is_mane]
        _basic = [t for t, _, is_basic in _tx[_gid] if is_basic]
        _g["mane_tss"] = _mane[0] if len(_mane) == 1 else None
        _g["basic_tss"] = (min(_basic) if _g["strand"] == "+" else max(_basic)) if _basic else None
        _g["tss"] = _g["mane_tss"] if _g["mane_tss"] is not None else _g["basic_tss"]
    gencode = pd.DataFrame(_genes.values())

    _by_symbol = gencode.groupby("gene_symbol")["gene_id"].agg(list)

    def resolve(symbol):
        """A symbol from the original files -> its one v43 gene id (check 7)."""
        hits = _by_symbol.get(ALIASES.get(symbol, symbol), [])
        if len(hits) != 1:
            raise SystemExit(f"check 7 failed: {symbol} names {len(hits)} genes in GENCODE v43")
        return hits[0]

    return gencode, resolve


@app.cell(hide_code=True)
def loci_md(mo):
    mo.md(r"""
    ## 1. The loci

    The design's 16 loci of 2 Mb, as in the original files, with columns renamed and the genes that
    v43 names differently renamed.
    """)


@app.cell
def loci(LEGACY, mo, pd, renames):
    def _split_join(value, mapping):
        return ";".join(mapping.get(g, g) for g in value.split(";")) if pd.notna(value) else value

    loci_info = pd.read_csv(LEGACY / "ec_screen_16_loci_2mb_info_raw.tsv", sep="\t")
    loci_bed = pd.read_csv(LEGACY / "ec_screen_16_loci_2mb_locus_raw.bed", sep="\t", header=None,
                           names=["chrom", "start", "end", "gene_symbol"])
    loci_info["central_gene"] = loci_info["central_gene"].replace(renames)
    for _col in ["gene_names", "genes_above_tpm_ids", "ubiq_genes"]:
        # gene lists are ";"-separated
        loci_info[_col] = loci_info[_col].apply(_split_join, mapping=renames)
    loci_bed["gene_symbol"] = loci_bed["gene_symbol"].replace(renames)
    loci_info = loci_info.rename(columns={
        "locus": "central_gene_id", "central_gene": "central_gene_symbol", "gene_names": "locus_gene_symbols",
        "genes_above_tpm_ids": "gene_above_tpm_symbols", "n_ubiq_genes": "n_ubiquitinous_genes",
        "ubiq_genes": "ubiquitinous_gene_symbols"})
    mo.vstack([mo.md(f"**{len(loci_info)} loci**. Renames applied: {renames}."), loci_info])
    return loci_bed, loci_info


@app.cell(hide_code=True)
def peaks_md(mo):
    mo.md(r"""
    ## 2. Peaks

    The 300 bp peaks of each day, in hg38. The guide tool took the peaks in hg19, so lifted back to
    hg38 a library guide set is its peak shifted by 1 bp (**check 3**): the build stops unless 3,788
    peak intervals are in the library, 122 are not, and 24 library regions are no peak.
    """)


@app.cell
def peaks(
    DAYS,
    LEGACY,
    label,
    library_regions,
    lift_hg19_to_hg38,
    mo,
    pd,
    region,
):
    _rows = []
    for _stem, _day in DAYS.items():
        _bed = pd.read_csv(LEGACY / "elements" / f"{_stem}.300bp.regions.hg38.bed", sep="\t", header=None, usecols=[0, 1, 2],
                           names=["chrom", "start", "end"])
        _rows.append(_bed.assign(day=_day, source_file=f"{_stem}.300bp.regions.hg38.bed"))
    peak_elements = pd.concat(_rows, ignore_index=True)
    peak_elements["element_id"] = [f"{label(c, s, e)}_{d}" for c, s, e, d in
                                   zip(peak_elements.chrom, peak_elements.start, peak_elements.end, peak_elements.day)]
    peak_elements["design_role"], peak_elements["coordinates_from"] = "peak", "hg38"

    _sets = pd.DataFrame([region(s) for s in sorted(library_regions)], columns=["chrom", "start", "end"])
    _sets["name"] = sorted(library_regions)
    _lifted, _ = lift_hg19_to_hg38(_sets)
    _back = {(c, s + 1, e) for c, s, e in zip(_lifted.chrom, _lifted.start, _lifted.end)}
    _intervals = set(zip(peak_elements.chrom, peak_elements.start, peak_elements.end))
    peak_elements["in_guide_library"] = [k in _back for k in zip(peak_elements.chrom, peak_elements.start, peak_elements.end)]
    _matched = _intervals & _back
    _expected = {"peak intervals in the library": (len(_matched), 3788), "peak intervals not in it": (len(_intervals - _matched), 122),
                 "library regions that are no peak": (len(_back - _intervals), 24)}
    for _what, (_got, _want) in _expected.items():
        if _got != _want:
            raise SystemExit(f"check 3 failed: {_what}: {_got}, expected {_want}")
    unmatched_sets = set(_lifted.loc[[(c, s + 1, e) not in _intervals for c, s, e in zip(_lifted.chrom, _lifted.start, _lifted.end)], "name"])
    mo.md(f"**{len(peak_elements)} peaks**: {peak_elements.day.value_counts().sort_index().to_dict()}; "
          f"{int(peak_elements.in_guide_library.sum())} in the guide library.")
    return peak_elements, unmatched_sets


@app.cell(hide_code=True)
def validated_md(mo):
    mo.md(r"""
    ## 3. Validated enhancers

    The 26 enhancers from earlier studies, given in hg19 and hg38. **Check 5**: liftOver of the hg19
    column gives the hg38 column for every row.
    """)


@app.cell
def validated_enhancers(
    LEGACY,
    label,
    library_regions,
    lift_hg19_to_hg38,
    mo,
    pd,
    region,
):
    validated = pd.read_csv(LEGACY / "elements" / "validate_pairs_from_previous_studies.tsv", sep="\t")
    _v38 = pd.DataFrame([region(r) for r in validated.HG38], columns=["chrom", "start", "end"])
    _v19 = pd.DataFrame([region(r) for r in validated.HG19], columns=["chrom", "start", "end"]).assign(name=validated.HG38.values)
    _lifted, _lost = lift_hg19_to_hg38(_v19)
    _lifted_labels = {label(c, s, e) for c, s, e in zip(_lifted.chrom, _lifted.start, _lifted.end)}
    if len(_lost) or _lifted_labels != set(validated.HG38) or len(validated) != 26:
        raise SystemExit("check 5 failed: liftOver of the HG19 column does not give the HG38 column for all 26 rows")
    validated_elements = _v38.assign(element_id=validated.HG38.values, design_role="validated_enhancer", coordinates_from="hg19_liftover",
                                     in_guide_library=validated.HG19.isin(library_regions).values,
                                     source_file="validate_pairs_from_previous_studies.tsv").drop_duplicates("element_id")
    mo.md(f"**{len(validated)} rows**, {len(validated_elements)} distinct enhancers; "
          f"{int(validated_elements.in_guide_library.sum())} in the guide library.")
    return validated, validated_elements


@app.cell(hide_code=True)
def tss_md(mo):
    mo.md(r"""
    ## 4. TSS-targeting elements

    500 bp promoter windows, from five sources: the filtered promoter file; HAND1, KDR, CDH5 and PRKD1
    from their own file; SOX2, HEY2 and DLL4 and Evvie's TSS points, lifted from hg19; and, for the
    promoter targets no file gives, a window around the v43 TSS.
    """)


@app.cell
def tss_targeting(
    ALIASES,
    LEGACY,
    TSS_FROM_GENCODE,
    TSS_SUFFIX,
    gencode,
    label,
    library_tss_genes,
    lift_hg19_to_hg38,
    mo,
    pd,
    resolve,
):
    def _tss_window(tss, strand):
        """500 bp with the TSS 250 bp from the window's 5' edge, the convention of 240914_promoters_hg38_filtered.bed."""
        return (tss - 250, tss + 250) if strand == "+" else (tss - 249, tss + 251)

    _bed6 = ["chrom", "start", "end", "name", "score", "strand"]
    _parts = []
    _p = pd.read_csv(LEGACY / "elements" / "240914_promoters_hg38_filtered.bed", sep="\t", header=None, names=_bed6)
    _parts.append(_p.assign(gene=_p.name.str.replace(TSS_SUFFIX, "", regex=True), coordinates_from="hg38",
                            source_file="240914_promoters_hg38_filtered.bed"))

    _gw = pd.read_csv(LEGACY / "elements" / "hand_kdr_cdh5_prkd1_promoters.bed", sep="\t", header=None, names=_bed6)
    _four = _gw[_gw.name.isin(["HAND1", "KDR", "CDH5", "PRKD1"])]
    if len(_four) != 4:
        raise SystemExit(f"expected one window each for HAND1, KDR, CDH5, PRKD1, found {len(_four)}")
    _parts.append(_four.assign(gene=_four.name, coordinates_from="hg38", source_file="hand_kdr_cdh5_prkd1_promoters.bed"))

    _old = pd.read_csv(LEGACY / "elements" / "sox2_hey2_dll4_promoter_regions_from_old_file.bed", sep="\t", header=None,
                       names=["chrom", "start", "end", "name"])
    _old = _old[_old.name.str.endswith("_TSS")]
    _lifted, _lost = lift_hg19_to_hg38(_old)
    if len(_lost):
        raise SystemExit(f"liftOver lost {list(_lost.name)}")
    _parts.append(_lifted.assign(gene=_lifted.name.str.replace(TSS_SUFFIX, "", regex=True), coordinates_from="hg19_liftover",
                                 source_file="sox2_hey2_dll4_promoter_regions_from_old_file.bed"))

    _design = pd.read_csv(LEGACY / "elements" / "positive_control_pairs_sceptre_results_evvie_design.tsv", sep="\t")
    _points = _design[_design.gRNA_type == "TSS"][["grna_target", "old_name"]].drop_duplicates()
    _pos = _points.grna_target.str.extract(r"^(chr\w+):(\d+)$")
    _hg19 = pd.DataFrame({"chrom": _pos[0], "start": _pos[1].astype(int) - 251, "end": _pos[1].astype(int) + 250,
                          "name": _points.grna_target.values})
    _lifted, _lost = lift_hg19_to_hg38(_hg19)
    if len(_lost):
        raise SystemExit(f"liftOver lost {list(_lost.name)}")
    _gene_of = dict(zip(_points.grna_target, _points.old_name.str.replace(TSS_SUFFIX, "", regex=True)))
    _parts.append(_lifted.assign(gene=_lifted.name.map(_gene_of), evvie_point=_lifted.name, coordinates_from="hg19_liftover",
                                 source_file="positive_control_pairs_sceptre_results_evvie_design.tsv"))

    _rows = []
    for _symbol in TSS_FROM_GENCODE:
        _g = gencode.set_index("gene_id").loc[resolve(_symbol)]
        _s, _e = _tss_window(_g.tss, _g.strand)
        _rows.append({"chrom": _g.chrom, "start": _s, "end": _e, "gene": _symbol, "coordinates_from": "gencode_v43_tss",
                      "source_file": "GENCODE v43 (MANE TSS, else 5'-most basic)"})
    _parts.append(pd.DataFrame(_rows))

    tss_elements = pd.concat(_parts, ignore_index=True)
    tss_elements["intended_gene_id"] = tss_elements.gene.map(resolve)
    tss_elements["intended_gene_symbol"] = tss_elements.gene
    tss_elements["element_id"] = [f"{label(c, s, e)}_{g}" for c, s, e, g in
                                  zip(tss_elements.chrom, tss_elements.start, tss_elements.end, tss_elements.gene)]
    tss_elements["design_role"] = "tss_targeting"
    tss_elements["in_guide_library"] = tss_elements.gene.isin({ALIASES.get(g, g) for g in library_tss_genes} | library_tss_genes)
    mo.md(f"**{len(tss_elements)} TSS-targeting elements** for {tss_elements.intended_gene_id.nunique()} genes: "
          f"{tss_elements.source_file.value_counts().to_dict()}.")
    return (tss_elements,)


@app.cell(hide_code=True)
def assemble_md(mo):
    mo.md(r"""
    ## 5. All design elements

    The build stops unless every promoter target in the guide library has a TSS-targeting element,
    every library region is a peak or a validated enhancer, element ids are unique, and every target
    gene is in v43 (**check 7**).
    """)


@app.cell
def assemble(
    ALIASES,
    gencode,
    library_tss_genes,
    mo,
    pd,
    peak_elements,
    target_ids,
    tss_elements,
    unmatched_sets,
    validated,
    validated_elements,
):
    _norm = lambda s: ALIASES.get(s, s)
    _untargeted = {g for g in library_tss_genes if g not in {"safe_targeting", "negative_control"}}
    _untargeted = sorted(g for g in _untargeted if _norm(g) not in {_norm(x) for x in tss_elements.gene})
    if _untargeted:
        raise SystemExit(f"promoter targets in the guide library with no TSS-targeting element: {_untargeted}")
    if not unmatched_sets <= set(validated.HG19):
        raise SystemExit(f"check 3 failed: library regions that are neither a peak nor a validated enhancer: {sorted(unmatched_sets - set(validated.HG19))}")
    _missing = target_ids - set(gencode.gene_id)
    if _missing:
        raise SystemExit(f"check 7 failed: target genes missing from GENCODE v43: {sorted(_missing)}")

    ELEMENT_COLUMNS = ["chrom", "start", "end", "element_id", "design_role", "day", "intended_gene_id", "intended_gene_symbol",
                       "coordinates_from", "in_guide_library", "source_file"]
    design = pd.concat([peak_elements, validated_elements, tss_elements], ignore_index=True).reindex(columns=ELEMENT_COLUMNS)
    if design.element_id.duplicated().any():
        raise SystemExit(f"duplicate element ids: {sorted(design.element_id[design.element_id.duplicated()])}")
    mo.md(f"**{len(design)} design elements**: {design.design_role.value_counts().to_dict()}.")
    return ELEMENT_COLUMNS, design


@app.cell(hide_code=True)
def pairs_md(mo):
    mo.md(r"""
    ## 6. Positive control pairs

    Element–gene pairs expected to show an effect: the validated enhancers with their genes, Evvie's
    pairs from the WTC11 DC-TAP screen, and each TSS-targeting element with its own gene when that gene
    is read out. **Check 6**: every pair's element is a design element and its gene a target gene.
    """)


@app.cell
def pairs(
    LEGACY,
    design,
    mo,
    pd,
    resolve,
    target_ids,
    tss_elements,
    validated,
):
    _pairs = list(zip(validated.HG38, validated.Response_ID, validated.Source))
    _evvie = pd.read_csv(LEGACY / "elements" / "positive_control_pairs_sceptre_results_evvie.tsv", sep="\t")
    _by_point = dict(zip(tss_elements.evvie_point.dropna(), tss_elements.loc[tss_elements.evvie_point.notna(), "element_id"]))
    _hg19_to_hg38 = dict(zip(validated.HG19, validated.HG38))
    for _target, _sym in zip(_evvie.grna_target, _evvie.response_id):
        _element = _by_point.get(_target) or _hg19_to_hg38.get(_target)
        if _element is None:
            raise SystemExit(f"check 6 failed: Evvie's {_target} ({_sym}) matches no design element")
        _pairs.append((_element, _sym, "WTC11_random_DCTAP_screen"))
    for _el, _sym, _gid in zip(tss_elements.element_id, tss_elements.intended_gene_symbol, tss_elements.intended_gene_id):
        if _gid in target_ids:
            _pairs.append((_el, _sym, "tss_targeting"))
    _df = pd.DataFrame(_pairs, columns=["element_id", "intended_target_gene_symbol", "source"])
    _df["intended_target_gene_id"] = _df.intended_target_gene_symbol.map(resolve)
    _df = (_df.groupby(["element_id", "intended_target_gene_id", "intended_target_gene_symbol"], as_index=False)
              .agg(source=("source", lambda s: ";".join(sorted(set(s))))))
    _missing_el = set(_df.element_id) - set(design.element_id)
    _not_read_out = set(_df.loc[~_df.intended_target_gene_id.isin(target_ids), "intended_target_gene_symbol"])
    if _missing_el or _not_read_out:
        raise SystemExit(f"check 6 failed: elements not in the design {sorted(_missing_el)}; genes not read out {sorted(_not_read_out)}")
    positive_control_pairs = _df[["element_id", "intended_target_gene_id", "intended_target_gene_symbol", "source"]]
    mo.vstack([mo.md(f"**{len(positive_control_pairs)} positive control pairs**: "
                     f"{positive_control_pairs.source.value_counts().to_dict()}."), positive_control_pairs])
    return (positive_control_pairs,)


@app.cell
def write(
    ELEMENTS_OUT,
    ELEMENT_COLUMNS,
    OUT,
    design,
    loci_bed,
    loci_info,
    mo,
    positive_control_pairs,
):
    elements = design.copy()
    elements.insert(ELEMENT_COLUMNS.index("element_id") + 1, "is_in_positive_control_pair",
                    elements.element_id.isin(positive_control_pairs.element_id))
    elements = elements.sort_values(["chrom", "start", "end", "element_id"]).reset_index(drop=True)
    for _c in ["start", "end"]:
        elements[_c] = elements[_c].astype(int)

    loci_info.to_csv(OUT / "ec_screen_16_loci_2mb_info.tsv", sep="\t", index=False)
    loci_bed.to_csv(OUT / "ec_screen_16_loci_2mb_locus.bed", sep="\t", index=False, header=False)
    ELEMENTS_OUT.mkdir(parents=True, exist_ok=True)
    elements.to_csv(ELEMENTS_OUT / "design_elements_raw.tsv", sep="\t", index=False)
    positive_control_pairs.to_csv(ELEMENTS_OUT / "positive_control_pairs_raw.tsv", sep="\t", index=False)
    mo.vstack([
        mo.md(f"Wrote the loci files, `design_elements_raw.tsv` ({len(elements)} elements: "
              f"{elements.design_role.value_counts().to_dict()}; {int(elements.in_guide_library.sum())} in the guide library) "
              f"and `positive_control_pairs_raw.tsv` ({len(positive_control_pairs)} pairs)."),
        elements,
    ])


if __name__ == "__main__":
    app.run()
