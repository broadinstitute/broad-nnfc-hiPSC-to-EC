import marimo

__generated_with = "0.26.1"
app = marimo.App(width="medium")


@app.cell(hide_code=True)
def title(mo):
    mo.md(r"""
    # Guide-to-element mapping

    Maps every guide in the library onto the design and turns design elements into elements: the one
    step where the design meets where the guides map (`docs/adr/0001`). It reads the ordered oligos
    (`metadata/sequencing/hiPSC-EC_feature-reference.csv`), the guide sets of the original library file
    and the outputs of `2026-12-05_design_metadata`.

    Every guide gets a **guide label** (the kind of guide set the lab put it in) and a **guide tier**
    (where it maps); a guide whose two disagree is reviewed case by case (`GLOSSARY.md`).
    Run after `build_elements.py`: `pixi run edit build_guide_element_mapping.py`.
    Outputs go to `results/2026-12-07_guide_element_mapping/`: cau's genome alignment in section 2,
    the two tracks in section 7, and `guide_element_mapping.tsv` from the last cell.
    """)


@app.cell
def import_marimo():
    import marimo as mo

    return (mo,)


@app.cell
def imports():
    import hashlib
    import importlib.metadata
    import json
    import subprocess
    import sys
    from pathlib import Path

    import pandas as pd

    # cau's own overlap, so the tiers and the final mapping agree; it runs on pyranges1 (rust)
    from crispr_analysis_utils import element_mapping as em

    return Path, em, hashlib, importlib, json, pd, subprocess, sys


@app.cell
def paths(Path, hashlib):
    HERE = Path(__file__).resolve().parent
    REPO = HERE.parents[1]
    OUT = REPO / "results" / "2026-12-07_guide_element_mapping"
    DESIGN = REPO / "results" / "2026-12-05_design_metadata"
    FEATURE_REFERENCE = REPO / "metadata" / "sequencing" / "hiPSC-EC_feature-reference.csv"
    LIBRARY = REPO / "metadata" / "legacy" / "guides" / "240918_EC_TAPseq_CRISPR.full.tsv"
    REFERENCE = Path.home() / "Annotations/HG38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta"
    STORE = Path.home() / "Annotations/HG38/GENCODE/gencode.v43.annotation.parquet"

    def md5(path):
        h = hashlib.md5()
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        return h.hexdigest()

    def check_inputs():
        """Stop unless every original and reference file matches inputs.md5 (`~/` paths are under home)."""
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

    return (
        DESIGN,
        FEATURE_REFERENCE,
        LIBRARY,
        OUT,
        REFERENCE,
        check_inputs,
        md5,
    )


@app.cell(hide_code=True)
def inputs_md(mo):
    mo.md(r"""
    ## 1. Inputs

    The originals and references must match `inputs.md5`. Every guide in the feature reference must be
    in the library file, and its guide sets must all be of one kind, which is its **guide label**:
    a region set (`chr:start-end`), a TSS set (`<GENE>_TSS_N`), safe-targeting or negative control.
    The design elements, positive control pairs and loci are read as `build_elements.py` and
    `build_gene_metadata.py` wrote them.
    """)


@app.cell
def inputs(DESIGN, FEATURE_REFERENCE, LIBRARY, check_inputs, mo, pd):
    check_inputs()

    guides = pd.read_csv(FEATURE_REFERENCE, encoding="utf-8-sig", dtype=str, keep_default_na=False)
    if guides.id.duplicated().any() or (guides.sequence == "").any():
        raise SystemExit("the feature reference has duplicate ids or empty sequences")

    _sets = (pd.read_csv(LIBRARY, sep="\t", usecols=["OligoID", "guideSet"], dtype=str)
               .drop_duplicates())
    _kind = (_sets.guideSet
             .where(~_sets.guideSet.str.match(r"^chr\w+:\d+-\d+$"), "region_set")
             .where(~_sets.guideSet.str.contains(r"_TSS(?:_\d+)?$"), "tss_set"))
    _sets = _sets.assign(label=_kind)
    _unknown = set(_sets.label) - {"region_set", "tss_set", "safe_targeting", "negative_control"}
    if _unknown:
        raise SystemExit(f"guide sets of no known kind: {sorted(_unknown)[:5]}")
    _per_guide = _sets.groupby("OligoID").agg(
        guide_label=("label", lambda s: ";".join(sorted(set(s)))),
        guide_set=("guideSet", lambda s: ";".join(sorted(set(s)))),
    )
    _absent = sorted(set(guides.id) - set(_per_guide.index))
    _mixed = _per_guide.index[_per_guide.guide_label.str.contains(";")]
    if _absent or len(_mixed):
        raise SystemExit(f"guides not in the library file: {_absent[:5]}; guides with two labels: {list(_mixed[:5])}")
    labels = _per_guide.reindex(guides.id).rename_axis("guide_id").reset_index()

    design_raw = pd.read_csv(DESIGN / "elements" / "design_elements_raw.tsv", sep="\t", dtype={"chrom": str},
                             keep_default_na=False)
    pairs = pd.read_csv(DESIGN / "elements" / "positive_control_pairs_raw.tsv", sep="\t", dtype=str)
    loci = pd.read_csv(DESIGN / "ec_screen_16_loci_2mb_locus.bed", sep="\t", header=None,
                       names=["chrom", "start", "end", "index_gene"])
    if design_raw.element_id.duplicated().any() or not set(pairs.element_id) <= set(design_raw.element_id):
        raise SystemExit("design element ids are not unique, or a pair names no design element")

    mo.md(f"""
    **{len(guides):,} guides**, labels {labels.guide_label.value_counts().to_dict()}.
    **{len(design_raw):,} design elements**, **{len(pairs)} positive control pairs**, **{len(loci)} loci**.
    """)
    return design_raw, guides, labels, loci


@app.cell(hide_code=True)
def alignment_md(mo):
    mo.md(r"""
    ## 2. Where each guide maps

    `cau guide-alignment run` scans the genome for every guide's exact site with an NGG PAM, letting the
    5' base differ (`--tolerate-5p 1`: the designer wrote a G there when the protospacer had none).
    Its table is the one raw output, in `alignments/`, with `run_metadata/` and `logs/` beside it.
    The scan (~20 s) reruns only when the feature reference, the genome or the cau commit changed,
    which `alignments/stamp.json` records.
    """)


@app.cell
def alignment(
    FEATURE_REFERENCE,
    OUT,
    Path,
    REFERENCE,
    guides,
    importlib,
    json,
    md5,
    mo,
    pd,
    subprocess,
    sys,
):
    _direct = json.loads(importlib.metadata.distribution("crispr-analysis-utils").read_text("direct_url.json"))
    _stamp = {"cau_commit": _direct["vcs_info"]["commit_id"],
              "feature_reference_md5": md5(FEATURE_REFERENCE),
              "reference_md5": md5(REFERENCE)}
    _table = OUT / "alignments" / "guide_genome_annotation.tsv"
    _stamp_file = OUT / "alignments" / "stamp.json"
    _fresh = _table.exists() and _stamp_file.exists() and json.loads(_stamp_file.read_text()) == _stamp
    if not _fresh:
        subprocess.run(
            # the cau beside this Python, so the root pixi env's pinned commit runs, whatever PATH says
            [str(Path(sys.executable).with_name("cau")), "guide-alignment", "run",
             "--guides", str(FEATURE_REFERENCE), "--sep", ",", "--header", "--id-col", "0", "--spacer-col", "4",
             "--reference", str(REFERENCE), "--tolerate-5p", "1", "--outdir", str(OUT)],
            check=True,
        )
        _stamp_file.write_text(json.dumps(_stamp, indent=2) + "\n")

    alignment = pd.read_csv(_table, sep="\t", dtype=str, keep_default_na=False)
    _missing = set(guides.id) - set(alignment.alias)
    if _missing:
        raise SystemExit(f"guides missing from the alignment: {sorted(_missing)[:5]}")
    # per guide, as cau's own log counts them: a multi guide has one row per site
    _per_guide = alignment.groupby("alias").site_class.first().value_counts().to_dict()
    mo.md(f"""
    {'Scanned the genome' if not _fresh else 'Alignment up to date, not rescanned'} (cau {_stamp['cau_commit'][:7]}).
    **{alignment.alias.nunique():,} guides** by class: {_per_guide}, in {len(alignment):,} rows
    ({(alignment.chr != '').sum():,} sites).
    """)
    return (alignment,)


@app.cell(hide_code=True)
def tiers_md(mo):
    mo.md(r"""
    ## 3. Guide labels and tiers

    Every guide carries two separate facts. Its **guide label** is the kind of guide set the lab put it
    in, from section 1. Its **guide tier** is where it maps:

    | Tier | Means |
    | --- | --- |
    | `targeting` | a site overlaps a design element |
    | `safe_targeting` | it maps, and no site is on a design element or in a locus |
    | `guide_cluster` | a site is in a locus, on no design element, within `CLUSTER_GAP` of another such site |
    | `stray_guide` | the same, but alone |
    | `non_targeting` | no site in the genome |

    The two are independent, and a guide whose label and tier disagree is reviewed in section 4.
    Both overlaps go through `cau`'s `map_to_elements`, the loci as its elements the second time, so the
    tiers and the final mapping call an overlap the same thing. The 5' G that `--tolerate-5p 1` allows to
    differ is still a site; a match with no NGG 3' of it is not (`site_class == "no_site"`), which is why
    the two guides the log warns about count as `non_targeting`.
    """)


@app.cell
def tier_constants():
    CLUSTER_GAP = 300  # a peak's width: two guides this far apart or less are one cluster
    SITE_KEY = ["guide_id", "chr", "start", "strand"]
    # the tier a label implies; a guide whose tier differs is reviewed
    AGREES = {"region_set": "targeting", "tss_set": "targeting",
              "safe_targeting": "safe_targeting", "negative_control": "non_targeting"}

    ROLE_COLOUR = {"peak": "31,119,180", "tss_targeting": "255,127,14", "validated_enhancer": "44,160,44",
                   "safe_targeting": "127,127,127"}
    TIER_COLOUR = {"targeting": "150,150,150", "safe_targeting": "31,119,180", "guide_cluster": "214,39,40",
                   "stray_guide": "255,127,14", "non_targeting": "100,100,100", "near_match": "148,103,189"}

    def write_bed(path, frame, name, colour=None, strand="."):
        """A BED9 when coloured, so IGV paints each feature; chrom/start/end are already 0-based."""
        _out = frame.loc[:, ["chrom", "start", "end"]].assign(name=name, score=0, strand=strand)
        if colour is not None:
            _out = _out.assign(thickStart=_out.start, thickEnd=_out.end, itemRgb=colour)
        _out.sort_values(["chrom", "start"]).to_csv(path, sep="\t", header=False, index=False)
        return len(_out)

    return AGREES, CLUSTER_GAP, ROLE_COLOUR, SITE_KEY, TIER_COLOUR, write_bed


@app.cell
def assign_rule(SITE_KEY, pd):
    # A guide's PAM is the 3 bp 3\' of its spacer: the part Cas9 must read before it cuts, so the element
    # holding the PAM is the one the guide perturbs. Neighbouring elements overlap, so a site can fall in
    # more than one, and this is the only rule that says which element it belongs to.
    def assign_sites(hits, regions):
        """One element per site. First the element holding the whole PAM; where two hold it, the element
        most of the guides whose spacers overlap this one sit on; where those are silent or split, the
        nearest element centre. A site whose PAM no element holds keeps the element it overlaps most."""
        _where = regions.set_index("element_id")[["Start", "End"]]
        _on = hits.loc[hits.element_id.fillna("").ne("")].join(_where, on="element_id").reset_index(drop=True)
        _pam_start = _on.end.where(_on.strand == "+", _on.start - 3)
        _on = _on.assign(pam_start=_pam_start, pam_end=_pam_start + 3)
        _on = _on.assign(
            whole_pam=(_on.pam_start >= _on.Start) & (_on.pam_end <= _on.End),
            overlap=_on[["end", "End"]].min(axis=1) - _on[["start", "Start"]].max(axis=1),
            to_centre=(((_on.Start + _on.End) - (_on.pam_start + _on.pam_end)) / 2).abs(),
        )
        _holders = _on.groupby(SITE_KEY).whole_pam.transform("sum")

        # settled: one element holds the PAM, or none does and the site falls back on the overlap
        _settled = (_on.loc[(_holders.eq(1) & _on.whole_pam) | _holders.eq(0)]
                    .sort_values([*SITE_KEY, "overlap", "element_id"],
                                 ascending=[True] * len(SITE_KEY) + [False, True])
                    .drop_duplicates(SITE_KEY))
        # only a site the PAM alone settled votes, never one that fell back on the overlap
        _voters = _settled.loc[_settled.whole_pam, ["chr", "start", "end", "element_id"]]
        _by_chrom = {_c: _f for _c, _f in _voters.groupby("chr")}

        _broken = []
        for _key, _candidates in _on.loc[_holders.gt(1) & _on.whole_pam].groupby(SITE_KEY, sort=False):
            _near = _by_chrom.get(_key[1])
            _votes = {}
            if _near is not None:
                _over = _near[(_near.start < _candidates.end.iloc[0]) & (_near.end > _candidates.start.iloc[0])]
                _votes = _over.element_id[_over.element_id.isin(set(_candidates.element_id))].value_counts().to_dict()
            _broken.append(_candidates.assign(votes=_candidates.element_id.map(_votes).fillna(0))
                           .sort_values(["votes", "to_centre", "element_id"], ascending=[False, True, True])
                           .index[0])  # the row itself, so the frame keeps its dtypes

        _chosen = pd.concat([_settled, _on.loc[_broken]], ignore_index=True) if _broken else _settled
        assigned_by = {"its PAM alone": int(_holders.eq(1).groupby([_on[c] for c in SITE_KEY]).any().sum()),
                       "the spacers around it or the nearest centre": len(_broken),
                       "overlap, its PAM in no element": int(_holders.eq(0).groupby([_on[c] for c in SITE_KEY]).any().sum())}
        return (_chosen.drop(columns=["Start", "End", "pam_start", "pam_end", "whole_pam", "overlap", "to_centre"]),
                assigned_by)

    # the rule itself, on four elements that overlap the way real ones do: A and B share 40 bp, C and D
    # the same 1 kb away. A step that stops working fails here, not somewhere downstream.
    _t_regions = pd.DataFrame({"element_id": ["A", "B", "C", "D"], "Chromosome": "chrT",
                               "Start": [0, 260, 1000, 1260], "End": [300, 560, 1300, 1560]})
    _t_sites = pd.DataFrame(
        [("tied", 277, 297, "+"), ("voter_a", 262, 282, "-"), ("voter_b1", 285, 305, "+"),
         ("voter_b2", 290, 310, "+"), ("lone", 1277, 1297, "+"), ("edge", 250, 270, "+")],
        columns=["guide_id", "start", "end", "strand"]).assign(chr="chrT")
    _t_hits = _t_sites.merge(_t_regions, how="cross")
    _t_hits = _t_hits[(_t_hits.start < _t_hits.End) & (_t_hits.end > _t_hits.Start)][[*SITE_KEY, "end", "element_id"]]
    _t_got = assign_sites(_t_hits, _t_regions)[0].set_index("guide_id").element_id.to_dict()
    # voter_a, voter_b1, voter_b2: one element holds the whole PAM. edge: tied, and voter_a is the only
    # spacer over it. tied: voter_b1 and voter_b2 outvote voter_a. lone: nothing overlaps it, and D's
    # centre is nearer its PAM than C's.
    _t_want = {"voter_a": "A", "voter_b1": "B", "voter_b2": "B", "edge": "A", "tied": "B", "lone": "D"}
    if _t_got != _t_want:
        raise SystemExit(f"assign_sites placed {_t_got}, expected {_t_want}")
    return (assign_sites,)


@app.cell
def overlaps(SITE_KEY, alignment, design, em, guides, loci, mo):
    # the alignment names the sequence-and-PAM id guide_id and the ordered oligo alias; cau wants one id.
    # A protospacer match with no NGG beside it is not a site: dCas9 cannot bind there, and cau already
    # leaves those out of n_target_sites. The run tolerates a mismatch at the 5' G, so they do turn up.
    _mapped = (alignment.loc[(alignment.site_class != "no_site") & (alignment.pam_matches == "TRUE")]
               .drop(columns="guide_id").rename(columns={"alias": "guide_id"}))
    sites = _mapped.assign(start=_mapped["start"].astype(int), end=_mapped["end"].astype(int))[list(em.SITE_COLUMNS)]

    _as_regions = lambda df: df.rename(columns={"chrom": "Chromosome", "start": "Start", "end": "End"})
    _region_columns = ["Chromosome", "Start", "End", "element_id", "element_category"]
    element_hits = em.map_to_elements(
        sites,
        _as_regions(design).assign(element_category=design.design_role)[_region_columns],
        guides=guides.id,
    )

    # the same overlap again, with the 16 loci as the elements
    _locus_hits = em.map_to_elements(
        sites,
        _as_regions(loci).assign(element_id=loci.index_gene, element_category="locus")[_region_columns],
    )
    _locus_of_site = (_locus_hits.loc[_locus_hits.element_id.fillna("").ne(""), [*SITE_KEY, "element_id"]]
                      .rename(columns={"element_id": "locus"})
                      .drop_duplicates(SITE_KEY))
    site_locus = sites.merge(_locus_of_site, on=SITE_KEY, how="left")

    mo.md(f"""
    **{len(sites):,} sites** of {sites.guide_id.nunique():,} guides.
    {element_hits.loc[element_hits.target_class == "targeting", "guide_id"].nunique():,} guides have a site on a
    design element; {site_locus.locus.notna().sum():,} sites are in a locus.
    """)
    return element_hits, site_locus, sites


@app.cell
def tiers(CLUSTER_GAP, element_hits, guides, mo, pd, site_locus, sites):
    _on_element = set(element_hits.loc[element_hits.target_class == "targeting", "guide_id"])
    _off = (site_locus.loc[~site_locus.guide_id.isin(_on_element) & site_locus.locus.notna()]
            .sort_values(["chr", "start"]))
    _break = _off.chr.ne(_off.chr.shift()) | (_off.start - _off.end.shift() > CLUSTER_GAP)
    _clustered = _off.assign(cluster=_break.cumsum())
    clusters = _clustered.assign(cluster_guides=_clustered.cluster.map(_clustered.groupby("cluster").guide_id.nunique()))

    # in order, so a guide with sites of two kinds takes the strongest claim
    _tier = pd.Series("non_targeting", index=pd.Index(guides.id, name="guide_id"))
    _tier[sorted(set(sites.guide_id))] = "safe_targeting"
    _tier[sorted(set(clusters.loc[clusters.cluster_guides == 1, "guide_id"]))] = "stray_guide"
    _tier[sorted(set(clusters.loc[clusters.cluster_guides > 1, "guide_id"]))] = "guide_cluster"
    _tier[sorted(_on_element)] = "targeting"
    guide_tier = _tier.rename("guide_tier").reset_index()

    if len(guide_tier) != len(guides) or guide_tier.guide_id.duplicated().any():
        raise SystemExit("every guide needs exactly one tier")
    if set(clusters.guide_id) != set(_off.guide_id):
        raise SystemExit("a guide in a locus and on no design element is in no cluster")

    _sizes = clusters.groupby("cluster").guide_id.nunique()
    mo.md(f"""
    Tiers: {guide_tier.guide_tier.value_counts().to_dict()}.
    In a locus and on no design element: **{len(_sizes[_sizes > 1])} clusters** of
    {int(_sizes[_sizes > 1].sum())} guides, and **{int((_sizes == 1).sum())} stray guides**.
    """)
    return (guide_tier,)


@app.cell(hide_code=True)
def review_md(mo):
    mo.md(r"""
    ### Label against tier

    Every guide, by the kind of set the lab put it in and by where it maps. The diagonal agrees:
    a region or TSS set that targets, a safe-targeting guide that is safe, a negative control that
    matches nothing. Everything off it is `review`, and section 4 decides it case by case.
    """)


@app.cell
def review_table(AGREES, guide_tier, labels, mo, pd):
    _both = labels.merge(guide_tier, on="guide_id")
    review = _both.loc[_both.guide_tier != _both.guide_label.map(AGREES)].reset_index(drop=True)
    _table = pd.crosstab(_both.guide_label, _both.guide_tier)

    mo.md(f"""
    {_table.to_markdown()}

    **{len(review)} guides to review**: {review.guide_label.value_counts().to_dict()} by label,
    {review.guide_tier.value_counts().to_dict()} by tier.
    """)
    return (review,)


@app.cell(hide_code=True)
def cases_md(mo):
    mo.md(r"""
    ## 4. The cases to review

    The reviewed guides' sites, grouped by the same `CLUSTER_GAP`: a **case** is one run of sites with no
    gap wider than that, keyed by its span written from 1, so it pastes into a genome browser. Every case
    so far comes from a single guide set. A guide that maps nowhere is a case of its own, keyed by its id.
    """)


@app.cell
def cases(
    CLUSTER_GAP,
    design,
    element_hits,
    labels,
    mo,
    pd,
    review,
    site_locus,
    sites,
):
    _reviewed = (site_locus[site_locus.guide_id.isin(review.guide_id)]
                 .merge(review[["guide_id", "guide_label", "guide_set", "guide_tier"]], on="guide_id")
                 .sort_values(["chr", "start"]))
    _break = _reviewed.chr.ne(_reviewed.chr.shift()) | (_reviewed.start - _reviewed.end.shift() > CLUSTER_GAP)
    _grouped = _reviewed.assign(group=_break.cumsum())
    _join = lambda s: ";".join(sorted(set(s.dropna())))
    _by_group = (_grouped.groupby("group")
                 .agg(chr=("chr", "first"), start=("start", "min"), end=("end", "max"),
                      guides=("guide_id", "nunique"), guide_set=("guide_set", _join),
                      guide_label=("guide_label", _join), guide_tier=("guide_tier", _join), locus=("locus", _join)))
    _key = _by_group.chr + ":" + (_by_group.start + 1).astype(str) + "-" + _by_group.end.astype(str)
    case_sites = _grouped.assign(case=_grouped.group.map(_key))
    cases = _by_group.assign(case=_key).reset_index(drop=True)

    _nowhere = review.loc[~review.guide_id.isin(sites.guide_id)]
    cases = pd.concat([cases, _nowhere.assign(case=_nowhere.guide_id, guides=1, locus="")[
        ["case", "guide_set", "guide_label", "guide_tier", "guides", "locus"]]], ignore_index=True)
    # the guides that map nowhere bring no coordinates, which would float the whole column
    cases = cases.astype({"start": "Int64", "end": "Int64"})
    if cases.case.duplicated().any():
        raise SystemExit(f"two cases share a key: {sorted(cases.case[cases.case.duplicated()])}")
    if cases.guides.sum() < len(review):
        raise SystemExit("a reviewed guide is in no case")


    # The element a case belongs to, found from its own guide sets: the element most of the set's other
    # guides already target on this chromosome. Guides, not gene names, so a rename cannot break it.
    _set_of = labels.set_index("guide_id").guide_set
    _targeting = element_hits.loc[element_hits.target_class == "targeting", ["guide_id", "element_id"]]
    _sets_hit = (_targeting.assign(guide_set=_targeting.guide_id.map(_set_of).str.split(";")).explode("guide_set")
                 .groupby(["guide_set", "element_id"]).guide_id.nunique().rename("on_it")
                 .sort_values(ascending=False).reset_index())
    _where = design.set_index("element_id")[["chrom", "start", "end"]]

    def _own_element(row):
        _theirs = _sets_hit[_sets_hit.guide_set.isin(row.guide_set.split(";"))].join(_where, on="element_id")
        _theirs = _theirs[_theirs.chrom == row.chr]
        if _theirs.empty:
            return pd.Series({"own_element": "", "own_on_it": 0, "own_gap": pd.NA})
        _b = _theirs.iloc[0]
        return pd.Series({"own_element": _b.element_id, "own_on_it": int(_b.on_it),
                          "own_gap": max(_b.start - row.end, row.start - _b.end, 0)})

    cases = pd.concat([cases, cases.apply(_own_element, axis=1)], axis=1)

    mo.md(f"""
    **{len(cases)} cases** over {len(review)} guides: {len(cases) - len(_nowhere)} with sites,
    {len(_nowhere)} that map nowhere. By tier: {cases.guide_tier.value_counts().to_dict()}.
    """)
    return case_sites, cases


@app.cell(hide_code=True)
def igv_md(mo):
    mo.md(r"""
    ### A session to review them in

    `results/2026-12-07_guide_element_mapping/igv/review.xml` opens the design elements, the loci, every
    guide site and the cases over the per-day ATAC of the same screen, so each case can be judged against
    what is around it. **Regions → Import Regions** on `review_cases.bed` puts the cases in IGV's region
    navigator, to step through one at a time. The BEDs are written here, not in the last cell: they are
    what the review reads, not an output of the analysis.
    """)


@app.cell
def igv_session(
    OUT,
    cases,
    elements,
    elements_bed,
    loci,
    mo,
    reviewed_sites,
    sites_bed,
    write_bed,
):
    ATAC = {"Day 0 ATAC": "d0_ipsc", "Day 2 ATAC": "d2_meso", "Day 4 ATAC": "d4_ec"}

    _igv = OUT / "igv"
    _igv.mkdir(parents=True, exist_ok=True)
    _cases_bed = cases.loc[cases.chr.notna()].rename(columns={"chr": "chrom"})
    # the elements and the sites are the analysis's own outputs, a folder up; only the review aids live here
    _written = [
        (f"../{elements_bed.parent.name}/{elements_bed.name}", "elements", len(elements)),
        (f"../{sites_bed.parent.name}/{sites_bed.name}", "guide sites", len(reviewed_sites)),
        ("loci.bed", "loci", write_bed(_igv / "loci.bed", loci, loci.index_gene)),
        ("review_cases.bed", "review cases",
         write_bed(_igv / "review_cases.bed", _cases_bed,
                   _cases_bed.guide_set + " " + _cases_bed.guide_tier + " (" + _cases_bed.guides.astype(str) + ")")),
    ]

    _resources = [f'    <Resource path="{p}" type="bed"/>' for p, _n, _c in _written]
    _tracks = [f'    <Track attributeKey="{n}" clazz="org.broad.igv.track.FeatureTrack" displayMode="EXPANDED"'
               f' fontSize="10" id="{p}" name="{n}" visible="true"/>' for p, n, _c in _written]
    for _name, _day in ATAC.items():
        _url = f"https://mitra.stanford.edu/engreitz/oak/igv/hg38/scE2G/2025_0324_WTC11_EC/{_day}/ATAC_norm.bw"
        _resources.append(f'    <Resource path="{_url}" type="bw"/>')
        _tracks.append(f'    <Track attributeKey="{_name}" autoScale="true" clazz="org.broad.igv.track.DataSourceTrack"'
                       f' fontSize="10" height="50" id="{_url}" name="{_name}" renderer="BAR_CHART"'
                       f' visible="true" windowFunction="mean"/>')

    _first = cases.case.iloc[0]
    _session = OUT / "igv" / "review.xml"
    _session.write_text(
        '<?xml version="1.0" encoding="UTF-8" standalone="no"?>\n'
        f'<Session genome="hg38" locus="{_first}" version="8">\n'
        "  <Resources>\n" + "\n".join(_resources) + "\n  </Resources>\n"
        '  <Panel height="700" name="DataPanel" width="1400">\n' + "\n".join(_tracks) + "\n  </Panel>\n"
        '  <Panel height="60" name="FeaturePanel" width="1400">\n'
        '    <Track attributeKey="Reference sequence" clazz="org.broad.igv.track.SequenceTrack"'
        ' fontSize="10" id="Reference sequence" name="Reference sequence" visible="true"/>\n'
        '    <Track attributeKey="Refseq Genes" clazz="org.broad.igv.track.FeatureTrack" fontSize="10"'
        ' id="hg38_genes" name="Refseq Genes" visible="true"/>\n  </Panel>\n'
        "</Session>\n"
    )

    mo.md(f"""
    `{_session.relative_to(OUT.parents[1])}`, opening at {_first}:
    {", ".join(f"**{n}** ({c:,})" for _p, n, c in _written)}, and the three ATAC tracks.
    """)


@app.cell(hide_code=True)
def decide_md(mo):
    mo.md(r"""
    ## 5. The decisions

    One line per case, reviewed in IGV. `widen` extends the nearest design element to cover the case's
    guides, `new:<design role>` makes an element of the case's span, and `keep` changes no element and
    lets the tier stand. Every case needs a line and every line needs a case, so the run stops while any
    case is open, and stops again if a line names a case that is no longer flagged.
    """)


@app.cell
def decisions():
    # case key -> (decision, why). Decisions: widen, keep, new:<design role>.
    DECISIONS = {
        # 2026-12-07. The guides sit on the gene's own v43 TSS and the design's element for that gene is
        # somewhere else, so the design element stays where it is and the guides get one of their own.
        "chr11:57761532-57762020": ("new:tss_targeting", "CTNND1's v43 TSS; its design element is 8 kb away"),
        "chr16:31094738-31095052": ("new:tss_targeting", "VKORC1's v43 TSS; its design element is 677 bp away"),
        "chr16:31202510-31203037": ("new:tss_targeting", "PYCARD's v43 TSS; its design element is 162 bp away"),
        "chr15:64460290-64460722": ("new:tss_targeting", "ZNF609's v43 TSS; its design element is 38 kb away, on another TSS"),
        # The window is in the right place and stops just short of its own guides. A TSS-targeting element
        # is not used for discovery, so widening is safe and keeps all 15 guides of the set on one element.
        "chr6:35920918-35921075": ("widen", "the SRPK1_TSS_1 guides stop 16 bp short of their element"),
        "chr11:35618012-35618154": ("widen", "the FJX1_TSS_1 guides stop 14 bp short of their element"),
        "chr17:29293763-29293891": ("widen", "the NUFIP2_TSS_1 guides stop 7 bp short of their element"),
        "chr16:66366867-66367104": ("widen", "the CDH5_TSS_1 guides stop 10 bp short of their element"),
        "chr4:145482072-145482299": ("widen", "the SMAD1_TSS_1 guides stop 23 bp short of their element"),
        "chr17:38752998-38753154": ("widen", "the PSMB3_TSS_1 guides stop 35 bp short of their element"),
        "chr5:31531683-31531873": ("widen", "the DROSHA_TSS_1 guides stop 52 bp short of their element"),
        "chr19:10961495-10961526": ("widen", "the SMARCA4_TSS_2 guides stop 113 bp short of their element"),
        "chr10:7818880-7818919": ("widen", "the TAF3_TSS_1 guides stop 126 bp short of their element"),
        "chr17:39450866-39450885": ("widen", "the MED1_TSS_1 guide stops 139 bp short of its element"),
        "chr15:65610712-65610731": ("widen", "the VWA9_TSS_1 guide stops 150 bp short of its element, chr15:65610882-65611381_INTS14"),
        "chr10:86521245-86521377": ("widen", "the WAPAL_TSS_1 guides stop 157 bp short of their element, chr10:86521535-86522034_WAPL"),
        "chr5:154477778-154477848": ("widen", "the HAND1_TSS_1 guides stop 166 bp short of their element"),
        "chr10:86757084-86757103": ("widen", "the BMPR1A_TSS_1 guide stops 195 bp short of its element"),
        # 2026-12-07. Two stretches of the Tycko safe-targeting set, tiled the way every other block of it is,
        # that fall inside the TBX3 locus only because that window is 2.7 Mb where the other fifteen are 2 Mb.
        # 534 kb from TBX3's TSS and 161 kb from RBM19's, in a desert: controls, not a missing design element.
        # Each block is one perturbed patch of chromatin, so each becomes one element of its own.
        "chr12:114126970-114127088": ("new:safe_targeting", "the first TBX3-locus block: 15 guides over 2.9 kb"),
        "chr12:114127582-114127779": ("join:chr12:114126970-114127088", "same block"),
        "chr12:114128215-114129520": ("join:chr12:114126970-114127088", "same block"),
        "chr12:114129832-114129885": ("join:chr12:114126970-114127088", "same block"),
        "chr12:114148790-114150612": ("new:safe_targeting", "the second TBX3-locus block: 14 guides over 1.8 kb"),
        # 2026-12-07. Two TSS sets whose guides sit just outside the element their set targets.
        "chr5:154682501-154682555": ("widen", "the LARP1_TSS_2 guides stop 24 bp short of the day-0 peak their set targets"),
        "chr7:107744155-107744394": ("widen:chr7:107743447-107743946_CBLL1",
                                     "the 6 CBLL1_TSS_2 guides sit 208 bp past CBLL1's TSS element, which absorbs them"),
        # 2026-12-07. The guides that match nowhere in hg38 exactly. Their design regions are hg19
        # coordinates: lifted, every one of them has its intended site in its own window, 15 of them one
        # base off and two with the sequence intact but the PAM gone. They belong to no element, so they
        # are kept; the rescue cell below records the near-match, flagged, so their effect can be looked
        # at later. Listed one by one on purpose: a guide that stops mapping later must come up for review.
        "240911_EC_TAPseq_Enhancers_22647": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240911_EC_TAPseq_Enhancers_22656": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240911_EC_TAPseq_Enhancers_28273": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240911_EC_TAPseq_Enhancers_28326": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240911_EC_TAPseq_Enhancers_28327": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240911_EC_TAPseq_Enhancers_31157": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240911_EC_TAPseq_Enhancers_31159": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240911_EC_TAPseq_Enhancers_31160": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240911_EC_TAPseq_Enhancers_31171": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240911_EC_TAPseq_Enhancers_31414": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240911_EC_TAPseq_Enhancers_31605": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240911_EC_TAPseq_Enhancers_31606": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240911_EC_TAPseq_Enhancers_31607": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240911_EC_TAPseq_Enhancers_31616": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240911_EC_TAPseq_Enhancers_31617": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240911_EC_TAPseq_Enhancers_8327": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240913_EC_TAPseq_TSS_1927": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240913_EC_TAPseq_TSS_2355": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
        "240913_EC_TAPseq_TSS_3750": ("keep", "designed on hg19; its hg38 near-match is in the rescue table"),
    }

    # Guides whose sites a case's element must cover as well, though the review never flagged them.
    # Enhancers_26949 is the one guide with two matches: designed against a chr16 peak, it also cuts
    # 10 bp from the ZNF609 case, and the user asked for it on the ZNF609 element.
    ALSO_COVER = {"chr15:64460290-64460722": ["240911_EC_TAPseq_Enhancers_26949"]}
    return ALSO_COVER, DECISIONS


@app.cell
def decisions_check(DECISIONS, cases, design, mo):
    # safe_targeting is a role no design element carries: only the review can make one
    _roles = set(design.design_role) | {"safe_targeting"}
    _verbs = {"widen", "keep"} | {f"new:{r}" for r in _roles}
    _joins = lambda v: v.startswith("join:") and v.split(":", 1)[1] in DECISIONS
    _names = lambda v: v.startswith("widen:") and v.split(":", 1)[1] in set(design.element_id)
    _bad = {k: v[0] for k, v in DECISIONS.items()
            if v[0] not in _verbs and not _joins(v[0]) and not _names(v[0])}
    _extra = sorted(set(DECISIONS) - set(cases.case))
    open_cases = cases.loc[~cases.case.isin(DECISIONS)].copy()
    if _bad:
        raise SystemExit(f"decisions that are not one of {sorted(_verbs)}, or join:<a decided case>: {_bad}")

    decided = cases.assign(
        decision=cases.case.map({k: v[0] for k, v in DECISIONS.items()}),
        why=cases.case.map({k: v[1] for k, v in DECISIONS.items()}),
    )
    mo.md(f"""
    **{len(DECISIONS)} of {len(cases)} cases decided**, {len(open_cases)} open{f"; {len(_extra)} line(s) naming no case: {_extra}" if _extra else ""}.

    {open_cases.sort_values(["guide_tier", "guides"], ascending=[True, False]).head(60).to_markdown(index=False)
     if len(open_cases) else "Every case is decided."}
    """)


@app.cell(hide_code=True)
def refine_md(mo):
    mo.md(r"""
    ## 6. From design elements to elements

    Each decision is applied to the design: `widen` moves the edges of the nearest design element out to
    the case's guides, `new` adds an element of the case's own span, and `keep` changes nothing. A widened
    element keeps its design id, which still names the coordinates it was designed with; `element_start`
    and `element_end` carry where it ends up. Nothing is written until every case is decided.
    """)


@app.cell
def refine(
    ALSO_COVER,
    CLUSTER_GAP,
    DECISIONS,
    PEAK_DECISIONS,
    case_sites,
    cases,
    design,
    mo,
    pd,
    sites,
):
    # a case joined to another is part of that case's element, not one of its own
    _joined = {}
    for _c, (_v, _) in DECISIONS.items():
        if _v.startswith("join:"):
            _joined.setdefault(_v.split(":", 1)[1], []).append(_c)

    def _span_of(case):
        """The sites of the case, of every case joined to it, and of any guide ALSO_COVER names for it."""
        _own = case_sites.loc[case_sites.case.isin([case, *_joined.get(case, [])])]
        _chrom, _start, _end = _own.chr.iloc[0], _own.start.min(), _own.end.max()
        _extra = sites.loc[sites.guide_id.isin(ALSO_COVER.get(case, []))
                           & (sites.chr == _chrom)
                           & (sites.start < _end + CLUSTER_GAP) & (sites.end > _start - CLUSTER_GAP)]
        return _chrom, min(_start, *_extra.start, _end), max(_end, *_extra.end, _start)

    _widened, _added, _changes = {}, [], []
    for _case, (_verb, _why) in DECISIONS.items():
        if _verb == "keep":
            _changes.append({"case": _case, "decision": _verb, "element_id": "", "why": _why})
            continue
        if _verb.startswith("join:"):
            continue  # the case it joins makes the element; recorded below, once that id exists
        _chrom, _start, _end = _span_of(_case)
        if _verb.startswith("widen"):
            # widen:<element id> names the element; plain widen takes the one the case's own guide sets use
            _want = _verb.split(":", 1)[1] if ":" in _verb else cases.loc[cases.case == _case].iloc[0].own_element
            if not _want:
                raise SystemExit(f"{_case}: its guide sets target no element on {_chrom}, so there is nothing "
                                 "to widen; name one with widen:<element id>, or use new: instead")
            _found = design.loc[design.element_id == _want]
            if _found.empty:
                raise SystemExit(f"{_case}: no design element is named {_want}")
            _el = _found.iloc[0]
            if _el.chrom != _chrom:
                raise SystemExit(f"{_case}: {_want} is on {_el.chrom}, the case on {_chrom}")
            _widened[_el.element_id] = (min(_start, _el.start), max(_end, _el.end))
            _changes.append({"case": _case, "decision": _verb, "element_id": _el.element_id,
                             "was": f"{_el.chrom}:{_el.start + 1}-{_el.end}",
                             "now": f"{_chrom}:{_widened[_el.element_id][0] + 1}-{_widened[_el.element_id][1]}",
                             "why": _why})
        else:
            _role = _verb.split(":", 1)[1]
            _gene = _case and case_sites.loc[case_sites.case == _case, "guide_set"].iloc[0].split("_TSS")[0]
            _twin = design.loc[design.intended_gene_symbol == _gene]
            if _role == "tss_targeting" and _twin.empty:
                raise SystemExit(f"{_case}: no design element names {_gene}, so its gene id is unknown")
            _id = f"{_chrom}:{_start + 1}-{_end}_" + (_gene if _role == "tss_targeting" else _role)
            _added.append({"chrom": _chrom, "start": _start, "end": _end, "element_id": _id,
                           "design_role": _role, "day": "",
                           "intended_gene_id": _twin.intended_gene_id.iloc[0] if len(_twin) else "",
                           "intended_gene_symbol": _gene if _role == "tss_targeting" else "",
                           "coordinates_from": "guide_sites", "in_guide_library": True, "source_file": ""})
            _changes.append({"case": _case, "decision": _verb, "element_id": _id,
                             "now": f"{_chrom}:{_start + 1}-{_end}", "why": _why})

    for _case, (_verb, _why) in DECISIONS.items():
        if not _verb.startswith("join:"):
            continue
        _anchor = _verb.split(":", 1)[1]
        _made = [c for c in _changes if c["case"] == _anchor and c["element_id"]]
        if not _made:
            raise SystemExit(f"{_case} joins {_anchor}, which makes no element of its own")
        _changes.append({"case": _case, "decision": "join", "element_id": _made[0]["element_id"], "why": _why})

    elements = design.assign(design_element_id=design.element_id, change="unchanged",
                             element_start=design.start, element_end=design.end)
    for _element_id, (_s, _e) in _widened.items():
        _at = elements.element_id == _element_id
        elements.loc[_at, ["element_start", "element_end", "change"]] = [_s, _e, "widened"]
    elements = pd.concat([elements, pd.DataFrame(_added).assign(
        design_element_id="", change="new", element_start=lambda d: d.start, element_end=lambda d: d.end)],
        ignore_index=True)
    # the review's own merges: two peak elements become one, named like an automatic merge
    _renamed = {}

    def _now(element_id):
        while element_id in _renamed:
            element_id = _renamed[element_id]
        return element_id

    for _a, (_verb, _why) in PEAK_DECISIONS.items():
        if _verb == "keep":
            continue
        if not _verb.startswith("join:"):
            raise SystemExit(f"{_a}: {_verb} is neither keep nor join:<element id>")
        _a, _b = _now(_a), _now(_verb.split(":", 1)[1])
        if _a == _b:
            continue  # both have already been joined into the same element
        _pair = elements.loc[elements.element_id.isin([_a, _b])]
        if len(_pair) != 2 or set(_pair.design_role) != {"peak"}:
            raise SystemExit(f"join {_a} with {_b}: they are not two peak elements")
        if _pair.chrom.nunique() != 1:
            raise SystemExit(f"join {_a} with {_b}: they are on different chromosomes")
        _start, _end = int(_pair.element_start.min()), int(_pair.element_end.max())
        _day = "_".join(sorted({_d for _s in _pair.day for _d in _s.split("_") if _d}))
        _id = f"{_pair.chrom.iloc[0]}:{_start + 1}-{_end}_{_day}"
        _row = _pair.iloc[0].to_dict() | {
            "start": _start, "end": _end, "element_start": _start, "element_end": _end,
            "element_id": _id, "day": _day, "change": "joined", "design_element_id": "",
            "design_element_ids": ";".join(sorted(set(";".join(_pair.design_element_ids).split(";")))),
            "is_in_positive_control_pair": bool(_pair.is_in_positive_control_pair.any()),
            "in_guide_library": bool(_pair.in_guide_library.any())}
        elements = pd.concat([elements[~elements.element_id.isin([_a, _b])], pd.DataFrame([_row])],
                             ignore_index=True)
        _renamed[_a] = _renamed[_b] = _id
        _changes.append({"case": _a, "decision": f"join:{_b}", "element_id": _id,
                         "was": f"{_pair.chrom.iloc[0]}:{_pair.element_start.iloc[0] + 1}-{_pair.element_end.iloc[0]}",
                         "now": f"{_pair.chrom.iloc[0]}:{_start + 1}-{_end}", "why": _why})

    changes = pd.DataFrame(_changes)

    mo.md(f"""
    **{len(elements):,} elements** from {len(design):,} design elements:
    {elements.change.value_counts().to_dict()}.
    {len(cases) - len(DECISIONS)} cases still open.

    {changes.to_markdown(index=False) if len(changes) else ""}
    """)
    return (elements,)


@app.cell(hide_code=True)
def rescue_md(mo):
    mo.md(r"""
    ## 6. The guides designed on hg19

    Nineteen guides match nowhere in GRCh38. Their design regions are hg19 coordinates, and at the
    lifted position hg38 differs: fifteen by a single base, two with the sequence intact but the PAM
    gone, one by two bases and one by four. They cannot be placed by exact match, so they are not in
    `sites`, not in the tiers and not in any element.

    This section records where each one was *meant* to bind, flagged. A near-match is not a site: four
    of them have no NGG in hg38 and so cannot be bound at all, and in others the mismatch sits in the
    seed. Whether they work depends on which allele WTC11 carries, which this analysis cannot see.
    The table is here so that question can be asked later of the data.
    """)


@app.cell
def rescue(REFERENCE, alignment, elements, em, mo, pd, review, sites):
    import pysam  # cau depends on pysam, so it is always installed beside it

    RESCUE_PAD = 5_000  # a guide sits among its set's other oligo ids; this is room to spare
    RESCUE_MAX_MISMATCH = 4

    _fasta = pysam.FastaFile(str(REFERENCE))
    _rc = lambda s: s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
    _spacer = alignment.drop_duplicates("alias").set_index("alias").spacer

    def _window(guide_id, reach=5):
        """Where the guide's set puts it: beside the site of the nearest oligo id around it."""
        _stem, _n = guide_id.rsplit("_", 1)[0], int(guide_id.rsplit("_", 1)[1])
        _near = sites[sites.guide_id.isin([f"{_stem}_{i}" for i in range(_n - reach, _n + reach + 1)])]
        if _near.empty:
            raise SystemExit(f"{guide_id}: no oligo id within {reach} of it maps, so it has no window")
        _near = _near[_near.chr == _near.chr.value_counts().idxmax()]
        _nearest = (_near.guide_id.str.rsplit("_", n=1).str[1].astype(int) - _n).abs().idxmin()
        _at = int(_near.start[_nearest])
        return _near.chr[_nearest], max(_at - RESCUE_PAD, 0), _at + RESCUE_PAD

    def _closest(spacer, chrom, start, end):
        """The best the window does for the spacer: fewest mismatches, a PAM breaking ties."""
        _plus = _fasta.fetch(chrom, start, end).upper()
        _best = _rank = None
        for _strand, _hay in (("+", _plus), ("-", _rc(_plus))):
            for _i in range(len(_hay) - 23):
                _mm = [j + 1 for j in range(20) if _hay[_i + j] != spacer[j]]
                _pam = _hay[_i + 20:_i + 23]
                _key = (len(_mm), _pam[1:] != "GG")
                if _rank and _key >= _rank:
                    continue
                _best = (_mm, _strand, start + (_i if _strand == "+" else len(_hay) - _i - 20), _pam)
                _rank = _key
        return _best

    _rows = []
    for _g in sorted(set(alignment.loc[alignment.site_class == "no_site", "alias"]) & set(review.guide_id)):
        _chrom, _from, _to = _window(_g)
        _mm, _strand, _at, _pam = _closest(_spacer[_g], _chrom, _from, _to)
        if len(_mm) > RESCUE_MAX_MISMATCH:
            raise SystemExit(f"{_g}: nothing within {RESCUE_MAX_MISMATCH} mismatches of {_chrom}:{_from + 1}-{_to}")
        _rows.append({"guide_id": _g, "chr": _chrom, "start": _at, "end": _at + 20, "strand": _strand,
                      "mismatches": len(_mm), "mismatch_at": ",".join(map(str, _mm)),
                      "pam": _pam, "has_pam": _pam[1:] == "GG", "window": f"{_chrom}:{_from + 1}-{_to}"})

    # which refined element each near-match falls on, by the same overlap the real sites go through
    _at_elements = elements.rename(columns={"chrom": "Chromosome"}).assign(
        Start=elements.element_start.astype("int64"), End=elements.element_end.astype("int64"),
        element_category=elements.design_role)
    rescued = pd.DataFrame(_rows)
    # elements of different days overlap, so a near-match can fall on several, as a third of the exact
    # sites do: one row per guide here, ids joined, and the mapping keeps the pairs
    _hits = em.map_to_elements(rescued[list(em.SITE_COLUMNS)],
                               _at_elements[["Chromosome", "Start", "End", "element_id", "element_category"]])
    _hits = _hits.loc[_hits.element_id.fillna("").ne("")]
    rescued = rescued.merge(
        _hits.groupby("guide_id").agg(**{c: (c, lambda s: ";".join(sorted(set(s))))
                                         for c in ("element_id", "element_category")}),
        on="guide_id", how="left").fillna({"element_id": "", "element_category": ""})

    mo.md(f"""
    **{len(rescued)} guides placed by near-match**, none of them a site:
    {rescued.mismatches.value_counts().sort_index().to_dict()} mismatches, {rescued.has_pam.sum()} with a PAM,
    {rescued.element_id.fillna("").ne("").sum()} landing on an element.

    {rescued.drop(columns="window").to_markdown(index=False)}
    """)
    return (rescued,)


@app.cell(hide_code=True)
def outputs_md(mo):
    mo.md(r"""
    ## 7. The two tracks this analysis writes

    `elements.bed`, the elements after the review, coloured by design role, and `guide_sites.bed`,
    every site that went into the review, coloured by guide tier. The near-matches of section 6 are in
    the sites too, in their own colour and named so they cannot be mistaken for a site: they never
    entered the tiers and they never moved an element.

    The IGV session below reads both of them, so what you review is what the analysis writes.
    """)


@app.cell
def outputs(
    OUT,
    ROLE_COLOUR,
    TIER_COLOUR,
    elements,
    guide_tier,
    mo,
    pd,
    rescued,
    sites,
    write_bed,
):
    # the three files this analysis is for live together, so `metadata/guides` can be one link to them
    GUIDES_OUT = OUT / "guides"
    GUIDES_OUT.mkdir(parents=True, exist_ok=True)
    elements_bed = GUIDES_OUT / "elements.bed"
    sites_bed = GUIDES_OUT / "guide_sites.bed"

    _elements_out = elements.assign(start=elements.element_start.astype("int64"),
                                    end=elements.element_end.astype("int64"))
    _exact = (sites.merge(guide_tier, on="guide_id").rename(columns={"chr": "chrom"})
              .assign(site_evidence="exact", mismatches=0, mismatch_at="", has_pam=True))
    _near = (rescued.merge(guide_tier, on="guide_id").rename(columns={"chr": "chrom"})
             .assign(site_evidence="near_match"))
    _columns = ["guide_id", "chrom", "start", "end", "strand", "guide_tier",
                "site_evidence", "mismatches", "mismatch_at", "has_pam"]
    reviewed_sites = pd.concat([_exact[_columns], _near[_columns]], ignore_index=True)

    _n_elements = write_bed(elements_bed, _elements_out, _elements_out.element_id,
                            _elements_out.design_role.map(ROLE_COLOUR))
    # the same elements as a table, for what reads them by role or intended gene (the IGVF guide metadata)
    elements_tsv = GUIDES_OUT / "elements.tsv"
    (_elements_out.fillna({"design_element_ids": "", "is_in_positive_control_pair": False})
     .sort_values(["chrom", "start", "element_id"])
     [["chrom", "start", "end", "element_id", "design_role", "change", "design_element_ids", "day",
       "intended_gene_id", "intended_gene_symbol", "is_in_positive_control_pair", "in_guide_library"]]
     .to_csv(elements_tsv, sep="\t", index=False))
    _n_sites = write_bed(
        sites_bed, reviewed_sites,
        reviewed_sites.guide_id + reviewed_sites.site_evidence.map({"exact": "", "near_match": " near-match"}),
        reviewed_sites.guide_tier.map(TIER_COLOUR).where(reviewed_sites.site_evidence == "exact",
                                                         TIER_COLOUR["near_match"]),
        reviewed_sites.strand)

    mo.md(f"""
    `{elements_bed.relative_to(OUT.parents[1])}`: **{_n_elements:,} elements**
    {elements.change.value_counts().to_dict()}, by role {elements.design_role.value_counts().to_dict()};
    the same as a table in `{elements_tsv.name}`.

    `{sites_bed.relative_to(OUT.parents[1])}`: **{_n_sites:,} sites** of
    {reviewed_sites.guide_id.nunique():,} guides, {(reviewed_sites.site_evidence == "near_match").sum()} of them
    near-matches.
    """)
    return GUIDES_OUT, elements_bed, reviewed_sites, sites_bed


@app.cell(hide_code=True)
def mapping_md(mo):
    mo.md(r"""
    ## 8. The mapping

    **One row per guide**, every guide of the library, so the file has as many rows as the library has
    guides. Elements that overlap are no longer merged into one, so a guide's site can fall in two of them:
    a pair of overlapping promoters, or two peaks of a chain that touch end to end. The site is given to
    the element holding its **PAM**, by `assign_sites` in section 3, and `element_ids` keeps every element
    it hit, so nothing is lost by the choice. Of a guide's own sites, the one cau marks best comes first.

    A guide on no element is named by its tier instead: `safe_targeting` for one that maps outside every
    locus, `non_targeting` for one that matches nowhere. `site_evidence` tells the kinds of row apart:
    `exact`, `near_match` for the 19 designed on hg19, `no_site` for a guide with no coordinates at all.
    """)


@app.cell
def mapping(
    PEAK_MAX_GUIDES,
    PEAK_MIN_GUIDES,
    SITE_KEY,
    alignment,
    assign_sites,
    elements,
    em,
    guide_tier,
    guides,
    labels,
    mo,
    pd,
    reviewed_sites,
    site_locus,
):
    MAPPING_COLUMNS = ["guide_id", "spacer", "guide_label", "guide_set", "guide_tier", "chr", "start", "end",
                       "strand", "site_evidence", "mismatches", "mismatch_at", "has_pam", "element_id",
                       "element_ids", "element_category", "target_class", "locus"]

    _in = reviewed_sites.rename(columns={"chrom": "chr"})
    _regions = elements.rename(columns={"chrom": "Chromosome"}).assign(
        Start=elements.element_start.astype("int64"), End=elements.element_end.astype("int64"),
        element_category=elements.design_role)
    _hits = em.map_to_elements(_in[list(em.SITE_COLUMNS)],
                               _regions[["Chromosome", "Start", "End", "element_id", "element_category"]],
                               guides=guides.id)

    # the alignment's own guide_id is the sequence-and-PAM id, so drop it before the oligo id takes the name
    _best_site = (alignment.drop(columns="guide_id").rename(columns={"alias": "guide_id"})
                  .assign(start=pd.to_numeric(alignment.start, errors="coerce"))
                  [["guide_id", "chr", "start", "best_site"]])

    # one element per site by the PAM rule, then one row per guide: the site cau marks best — of a guide's
    # sites it is the one whose 5' base pairs
    _on, _assigned_by = assign_sites(_hits, _regions)
    _every = (_hits.loc[_hits.element_id.fillna("").ne("")].groupby("guide_id").element_id
              .apply(lambda s: ";".join(sorted(set(s)))).rename("element_ids").reset_index())
    _chosen = (_on.merge(_best_site, on=["guide_id", "chr", "start"], how="left")
               .sort_values(["guide_id", "best_site"], ascending=[True, False])
               .drop_duplicates("guide_id").drop(columns="best_site"))

    # a guide on no element keeps its best site, or none at all, and is named by its tier
    _rest = _hits.loc[~_hits.guide_id.isin(_chosen.guide_id)].merge(
        _best_site, on=["guide_id", "chr", "start"], how="left")
    _rest = (_rest.sort_values(["guide_id", "best_site"], ascending=[True, False])
             .drop_duplicates("guide_id").drop(columns="best_site"))

    mapping = (pd.concat([_chosen, _rest], ignore_index=True)
               .merge(_every, on="guide_id", how="left")
               .merge(labels, on="guide_id", how="left")
               .merge(guide_tier, on="guide_id", how="left")
               .merge(_in[[*SITE_KEY, "site_evidence", "mismatches", "mismatch_at", "has_pam"]],
                      on=SITE_KEY, how="left")
               .merge(site_locus[[*SITE_KEY, "locus"]].drop_duplicates(SITE_KEY), on=SITE_KEY, how="left")
               .merge(alignment.drop_duplicates("alias")[["alias", "spacer"]].rename(columns={"alias": "guide_id"}),
                      on="guide_id", how="left"))
    mapping = mapping.assign(
        site_evidence=mapping.site_evidence.fillna("no_site"),
        mismatches=mapping.mismatches.astype("Float64").astype("Int64"),
        mismatch_at=mapping.mismatch_at.fillna(""),
        element_ids=mapping.element_ids.fillna(""),
        element_category=mapping.element_category.fillna(""),
        locus=mapping.locus.fillna(""),
        element_id=mapping.element_id.fillna("").mask(mapping.element_id.fillna("").eq(""), mapping.guide_tier),
    )[MAPPING_COLUMNS].sort_values("guide_id", ignore_index=True)

    if len(mapping) != len(guides) or mapping.guide_id.duplicated().any():
        raise SystemExit(f"{len(mapping):,} rows for {len(guides):,} guides, duplicated: "
                         f"{mapping.guide_id.duplicated().sum()}")
    if set(mapping.guide_id) != set(guides.id):
        raise SystemExit("the mapping and the library do not hold the same guides")
    _named_by_tier = set(mapping.loc[~mapping.element_id.isin(elements.element_id), "element_id"])
    if _named_by_tier - {"safe_targeting", "non_targeting"}:
        raise SystemExit(f"guides left on no element with a tier that is no name for one: {sorted(_named_by_tier)}")

    _per_element = mapping.loc[mapping.element_id.isin(elements.element_id)].element_id.value_counts()
    # the discovery elements as the review counted them, now that TSS elements have competed for guides
    _per_peak = mapping.loc[mapping.element_category == "peak"].element_id.value_counts().reindex(
        elements.loc[elements.design_role == "peak", "element_id"]).fillna(0).astype(int)
    mo.md(f"""
    **{len(mapping):,} rows**, one per guide. Elements named by tier:
    {mapping.loc[mapping.element_id.isin(_named_by_tier)].element_id.value_counts().to_dict()}; the rest sit on
    {_per_element.size:,} of the {len(elements):,} elements, **{_per_element.median():.0f} guides** on the median
    one and {_per_element.max()} on the largest.

    **Peak elements**: {_per_peak.median():.0f} guides on the median one, {_per_peak.max()} on the largest,
    {int(_per_peak.between(1, PEAK_MIN_GUIDES - 1).sum())} under {PEAK_MIN_GUIDES} and
    {int(_per_peak.gt(PEAK_MAX_GUIDES).sum())} over {PEAK_MAX_GUIDES}, {int(_per_peak.eq(0).sum())} reached by no guide.

    By evidence {mapping.site_evidence.value_counts().to_dict()}, by target class
    {mapping.target_class.value_counts().to_dict()}.
    {mapping.element_ids.str.count(";").gt(0).sum():,} guides have a site in more than one element; every
    element they hit is in `element_ids`. Sites were given an element by {_assigned_by}.
    """)
    return (mapping,)


@app.cell
def write_mapping(GUIDES_OUT, OUT, elements_bed, mapping, md5, mo, sites_bed):
    _path = GUIDES_OUT / "guide_element_mapping.tsv"
    mapping.to_csv(_path, sep="\t", index=False)

    mo.md(f"""
    `{_path.relative_to(OUT.parents[1])}` — **{len(mapping):,} rows**, md5 `{md5(_path)}`.

    Beside it: `{elements_bed.name}`, `{sites_bed.name}` and `alignments/` from section 2, with
    `igv/` holding the review session. The design elements it refines come from
    `2026-12-05_design_metadata`; nothing here writes back to `metadata/`.
    """)


@app.cell(hide_code=True)
def merge_md(mo):
    mo.md(r"""
    ### Which peaks become one element

    A peak called on day 0 and again on day 2 at the same place is one piece of chromatin seen twice, and
    the design treated it that way: guides were picked for each day's peak and then merged, the best kept,
    so the two copies carry **the same ~15 guides**. Left apart they would be two elements testing one
    perturbation.

    Overlap alone is not sameness. Seven 300 bp peaks at chr2:202,038,961-202,040,068 touch end to end, and
    merging whatever overlapped chained them into one 1.1 kb element of 51 guides; the 130 elements over 800
    cells on day 0 are all chains like it. So two peaks become one element only when they were called on
    **different days** and share at least `PEAK_MERGE_OVERLAP` of the shorter one: the same peak seen twice,
    not its neighbour. Peaks of one day never merge, and a chain of distinct peaks stays apart, its guides
    split between the peaks by their PAM (section 8).

    A merged element spans the union of its peaks and is named for the days it was called on, `_day0_day2`,
    as the design's own combined file did. A chain of three days' peaks each overlapping the next by half
    is still one element; where a cluster holds two peaks that share less than that, it is listed below and
    reviewed. Only peaks merge: TSS-targeting elements and validated enhancers stay as they are, even where
    they overlap a peak.
    """)


@app.cell
def merge_peaks(design_raw, mo, pd):
    PEAK_MERGE_OVERLAP = 0.5  # of the shorter peak, and only between peaks of different days

    _peaks = design_raw[design_raw.design_role == "peak"].sort_values(["chrom", "start"]).reset_index(drop=True)
    _rows = list(_peaks.itertuples())
    _parent = list(range(len(_rows)))

    def _root(i):
        while _parent[i] != i:
            _parent[i] = _parent[_parent[i]]
            i = _parent[i]
        return i

    # of the shorter peak, so a short peak inside a long one still counts as the same peak seen twice
    def _shared(a, b):
        return (min(a.end, b.end) - max(a.start, b.start)) / min(a.end - a.start, b.end - b.start)

    for _i, _a in enumerate(_rows):
        for _j in range(_i + 1, len(_rows)):
            _b = _rows[_j]
            if _b.chrom != _a.chrom or _b.start >= _a.end:
                break  # sorted by start: nothing further along can reach back
            if _a.day != _b.day and _shared(_a, _b) >= PEAK_MERGE_OVERLAP:
                _parent[_root(_i)] = _root(_j)

    _members = {}
    for _i in range(len(_rows)):
        _members.setdefault(_root(_i), []).append(_i)

    # a cluster held together by a chain of overlaps can still hold two peaks that barely touch
    _chains = pd.DataFrame(
        [{"group": _g, "peaks": len(_m),
          "least_shared": round(min(_shared(_rows[_i], _rows[_j]) for _i in _m for _j in _m if _i < _j), 2)}
         for _g, _m in _members.items() if len(_m) > 2],
        columns=["group", "peaks", "least_shared"])

    _merged = _peaks.assign(group=[_root(_i) for _i in range(len(_rows))]).groupby("group").agg(
        chrom=("chrom", "first"), start=("start", "min"), end=("end", "max"),
        day=("day", lambda s: "_".join(sorted(set(s)))),
        is_in_positive_control_pair=("is_in_positive_control_pair", "any"),
        in_guide_library=("in_guide_library", "any"),
        coordinates_from=("coordinates_from", lambda s: ";".join(sorted(set(s)))),
        source_file=("source_file", lambda s: ";".join(sorted(set(s)))),
        design_element_ids=("element_id", lambda s: ";".join(s)),
    )
    _merged = _merged.assign(
        design_role="peak", intended_gene_id="", intended_gene_symbol="",
        element_id=_merged.chrom + ":" + (_merged.start + 1).astype(str) + "-" + _merged.end.astype(str)
        + "_" + _merged.day)
    design = pd.concat(
        [_merged, design_raw[design_raw.design_role != "peak"].assign(design_element_ids=design_raw.element_id)],
        ignore_index=True)[list(design_raw.columns) + ["design_element_ids"]]
    # named by the element they became, so a decision about one names a real element
    peak_chains = (_chains[_chains.least_shared < PEAK_MERGE_OVERLAP]
                   .join(_merged[["element_id", "chrom", "start", "end", "day"]], on="group")
                   [["element_id", "chrom", "start", "end", "day", "peaks", "least_shared"]]
                   .reset_index(drop=True))

    _was = design_raw.design_role.value_counts().to_dict()
    if design.element_id.duplicated().any():
        raise SystemExit("two merged elements share an id")
    if sum(len(s.split(";")) for s in design.design_element_ids) != len(design_raw):
        raise SystemExit("a design element was lost or counted twice in the merge")

    mo.md(f"""
    **{len(design):,} elements** from {len(design_raw):,} design elements: {_was} became
    {design.design_role.value_counts().to_dict()}.
    Peaks called on more than one day: {(design.day.str.count("_") > 0).sum():,}, by combination
    {design.loc[design.design_role == "peak", "day"].value_counts().to_dict()}.

    **{len(peak_chains)} clusters** merged through a chain of overlaps hold a pair sharing less than
    {PEAK_MERGE_OVERLAP:.0%}; they are reviewed with the small elements below.
    {peak_chains.to_markdown(index=False) if len(peak_chains) else ""}
    """)
    return design, peak_chains


@app.cell
def peak_review_md(mo):
    mo.md(r"""
    ### The elements left with few guides

    Splitting a chain gives each peak the guides whose PAM is in it, and a peak at the end of a chain can
    be left with fewer than it was designed with. An element with fewer than `PEAK_MIN_GUIDES` guides and a
    neighbouring peak is reviewed here: it can `join:<element id>` that neighbour, becoming one element
    named like an automatic merge, or `keep` its guides and be tested as it is. An element that small with
    no neighbour at all is kept without a line: nothing changed it, and there is nothing to join it to.

    The clusters above are reviewed the same way, with `keep` to leave them merged.
    The suggestion is `join` with the neighbour the element shares the most bases with, wherever the joined
    element stays within `PEAK_MAX_GUIDES` guides, around the 15 the design aimed at. Shared bases, not the
    smaller join: a neighbour sharing 150 bp is the same peak called twice, one sharing 1 bp is next door.
    Only `PEAK_DECISIONS` decides.
    """)


@app.cell
def peak_review(assign_sites, design, em, mo, pd, sites):
    PEAK_MIN_GUIDES = 10  # an element left with fewer guides than this is reviewed
    PEAK_MAX_GUIDES = 25  # the review suggests no join that grows an element past this

    # the guides each peak element would hold, by the rule section 8 maps with, so the review sees the
    # counts the mapping will produce
    _peak_regions = design.loc[design.design_role == "peak"].rename(
        columns={"chrom": "Chromosome", "start": "Start", "end": "End"}).assign(element_category="peak")
    _peak_hits = em.map_to_elements(
        sites, _peak_regions[["Chromosome", "Start", "End", "element_id", "element_category"]])
    _on_peaks, _ = assign_sites(_peak_hits, _peak_regions)
    _guides_of = _on_peaks.groupby("element_id").guide_id.apply(set)
    peak_guides = (_guides_of.map(len).reindex(_peak_regions.element_id).fillna(0).astype(int)
                   .rename("guides"))

    _span = _peak_regions.set_index("element_id")[["Chromosome", "Start", "End"]]
    _rows = []
    for _id in peak_guides[peak_guides.between(1, PEAK_MIN_GUIDES - 1)].index:
        _chrom, _start, _end = _span.loc[_id]
        _touching = _span[(_span.Chromosome == _chrom) & (_span.Start <= _end) & (_span.End >= _start)].drop(index=_id)
        for _nb in _touching.index:
            _rows.append({"element_id": _id, "guides": int(peak_guides[_id]), "neighbour": _nb,
                          "neighbour_guides": int(peak_guides[_nb]),
                          "shares_bp": int(min(_end, _span.End[_nb]) - max(_start, _span.Start[_nb])),
                          "joined_guides": len(_guides_of.get(_id, set()) | _guides_of.get(_nb, set()))})
    small_peaks = pd.DataFrame(_rows, columns=["element_id", "guides", "neighbour", "neighbour_guides",
                                               "shares_bp", "joined_guides"])

    _few = peak_guides[peak_guides.between(1, PEAK_MIN_GUIDES - 1)]
    mo.md(f"""
    **{len(peak_guides):,} peak elements**, {peak_guides.median():.0f} guides on the median one,
    {peak_guides.max()} on the largest, {int(peak_guides.eq(0).sum())} with none (peaks the library
    never targeted).

    **{len(_few)} with fewer than {PEAK_MIN_GUIDES}**: {small_peaks.element_id.nunique()} have a
    neighbouring peak and are reviewed, the other {len(_few) - small_peaks.element_id.nunique()} stand alone
    and are kept.

    {small_peaks.to_markdown(index=False) if len(small_peaks) else ""}
    """)
    return PEAK_MAX_GUIDES, PEAK_MIN_GUIDES, small_peaks


@app.cell
def peak_decisions():
    # element id -> (decision, why). Decisions: keep, join:<element id>.
    PEAK_DECISIONS = {
        # 2026-12-08. Three elements here, one per peak call: this day-0 peak keeps its 6 guides; the
        # day-2 peak on its right shares 147 bp, 49%, just under the half the merge rule asks for.
        "chr2:201888399-201888699_day0": ("keep", "its own day-0 peak call; 6 guides"),
        # 2026-12-08. 16 elements sharing 40-50% with a peak of another day: the merge rule missed them
        # by a hair, and they are separate calls all the same, as chr2:201888399 above. Kept apart.
        "chr10:7407292-7407592_day2": ("keep", "7 guides; shares 123 bp with chr10:7407470-7407770_day0, under the merge rule's half"),
        "chr10:86423810-86424110_day0": ("keep", "8 guides; shares 149 bp with chr10:86423658-86423958_day4, under the merge rule's half"),
        "chr12:114444345-114444645_day4": ("keep", "9 guides; shares 145 bp with chr12:114444189-114444489_day0, under the merge rule's half"),
        "chr12:114671974-114672274_day4": ("keep", "9 guides; shares 145 bp with chr12:114672130-114672430_day0, under the merge rule's half"),
        "chr12:114674445-114674745_day4": ("keep", "9 guides; shares 125 bp with chr12:114674621-114674921_day2, under the merge rule's half"),
        "chr12:116088211-116088511_day2": ("keep", "7 guides; shares 144 bp with chr12:116088368-116088668_day0, under the merge rule's half"),
        "chr16:66457820-66458120_day2": ("keep", "8 guides; shares 149 bp with chr16:66457972-66458297_day0_day4, under the merge rule's half"),
        "chr16:66845605-66845905_day4": ("keep", "8 guides; shares 138 bp with chr16:66845768-66846068_day0, under the merge rule's half"),
        "chr17:28347798-28348098_day4": ("keep", "8 guides; shares 132 bp with chr17:28347967-28348267_day2, under the merge rule's half"),
        "chr2:201972274-201972574_day0": ("keep", "7 guides; shares 132 bp with chr2:201972443-201972743_day4, under the merge rule's half"),
        "chr5:154541465-154541789_day0_day2": ("keep", "7 guides; shares 148 bp with chr5:154541642-154541942_day4, under the merge rule's half"),
        "chr5:31382473-31382773_day2": ("keep", "8 guides; shares 140 bp with chr5:31382276-31382612_day0_day4, under the merge rule's half"),
        "chr7:44250980-44251280_day2": ("keep", "9 guides; shares 148 bp with chr7:44251133-44251433_day4, under the merge rule's half"),
        "chr7:44639770-44640070_day0": ("keep", "7 guides; shares 150 bp with chr7:44639921-44640221_day2, under the merge rule's half"),
        "chr7:45712333-45712633_day0": ("keep", "9 guides; shares 132 bp with chr7:45712502-45712802_day2, under the merge rule's half"),
        "chr7:45712502-45712802_day2": ("keep", "7 guides; shares 132 bp with chr7:45712333-45712633_day0, under the merge rule's half"),
        # 2026-12-08. 15 elements sharing 20-40% with a peak of another day: a call of its own where it
        # still holds more than 6 guides (13), merged into its neighbour where it does not (2).
        "chr10:7442165-7442465_day0": ("keep", "8 guides of its own; shares 118 bp with its neighbour"),
        "chr10:86362921-86363221_day0": ("keep", "9 guides of its own; shares 87 bp with its neighbour"),
        "chr10:86534446-86534746_day4": ("keep", "9 guides of its own; shares 93 bp with its neighbour"),
        "chr10:86747838-86748138_day4": ("keep", "9 guides of its own; shares 115 bp with its neighbour"),
        "chr10:86823349-86823689_day2_day4": ("keep", "9 guides of its own; shares 89 bp with its neighbour"),
        "chr12:114449729-114450029_day4": ("keep", "9 guides of its own; shares 111 bp with its neighbour"),
        "chr17:28392510-28392810_day4": ("keep", "7 guides of its own; shares 109 bp with its neighbour"),
        "chr17:28870963-28871263_day4": ("keep", "9 guides of its own; shares 84 bp with its neighbour"),
        "chr17:38532379-38532679_day4": ("keep", "8 guides of its own; shares 92 bp with its neighbour"),
        "chr17:39218070-39218370_day0": ("keep", "7 guides of its own; shares 84 bp with its neighbour"),
        "chr19:11178409-11178709_day4": ("keep", "9 guides of its own; shares 121 bp with its neighbour"),
        "chr7:107945246-107945546_day4": ("keep", "9 guides of its own; shares 117 bp with its neighbour"),
        "chr7:44631554-44631854_day4": ("keep", "8 guides of its own; shares 64 bp with its neighbour"),
        "chr15:66592399-66592699_day4": ("join:chr15:66592607-66592907_day2", "only 2 guides left; 20 joined"),
        "chr5:32158239-32158539_day4": ("join:chr5:32158461-32158761_day0", "only 6 guides left; 23 joined"),
        # 2026-12-08. The neighbour is a call of the same day, so the merge rule never touches it. Where
        # both are small, one element of them is worth more than two: 3 of these.
        "chr2:202573871-202574192_day2_day4": ("join:chr2:202574164-202574464_day4", "9 guides, same day as its neighbour; 9 joined"),
        "chr5:154259253-154259553_day0": ("join:chr5:154259519-154259819_day0", "6 guides, same day as its neighbour; 12 joined"),
        "chr5:154259519-154259819_day0": ("keep", "already joined from chr5:154259253-154259553_day0"),
        # 2026-12-08. The other 6 beside a call of the same day: the neighbour is a full element, and
        # joining would put two calls of one day into one element of 22-24 guides. Kept apart.
        "chr16:66026019-66026319_day2": ("keep", "5 guides; its neighbour chr16:66026255-66026573_day0_day2 is a call of the same day, 65 bp shared"),
        "chr16:66344585-66344887_day0_day2_day4": ("keep", "9 guides; its neighbour chr16:66344338-66344638_day2 is a call of the same day, 54 bp shared"),
        "chr19:11120881-11121181_day2": ("keep", "7 guides; its neighbour chr19:11120581-11120881_day2 is a call of the same day, 1 bp shared"),
        "chr4:145838859-145839159_day0": ("keep", "8 guides; its neighbour chr4:145839140-145839475_day0_day2 is a call of the same day, 20 bp shared"),
        "chr4:54670125-54670425_day0": ("keep", "9 guides; its neighbour chr4:54669828-54670128_day0 is a call of the same day, 4 bp shared"),
        "chr4:55184948-55185274_day2_day4": ("keep", "9 guides; its neighbour chr4:55184653-55184953_day2 is a call of the same day, 6 bp shared"),
        # 2026-12-08. The 9 that only touch their neighbour, 4-54 bp: reviewed in
        # igv-sessions/2026-12-08_elements_to_review.xml and kept apart, every one of them.
        "chr10:86918258-86918558_day2": ("keep", "9 guides; touches chr10:86918011-86918311_day4 over 54 bp"),
        "chr12:115998093-115998393_day2": ("keep", "8 guides; touches chr12:115998350-115998650_day0 over 44 bp"),
        "chr17:29636928-29637228_day4": ("keep", "8 guides; touches chr17:29636636-29636936_day2 over 9 bp"),
        "chr17:38464777-38465077_day2": ("keep", "8 guides; touches chr17:38465074-38465374_day0 over 4 bp"),
        "chr4:144548548-144548848_day2": ("keep", "6 guides; touches chr4:144548822-144549122_day4 over 27 bp"),
        "chr4:144548822-144549122_day4": ("keep", "6 guides; touches chr4:144548548-144548848_day2 over 27 bp"),
        "chr4:55030132-55030432_day4": ("keep", "6 guides; touches chr4:55029874-55030174_day2 over 43 bp"),
        "chr5:32158728-32159028_day4": ("keep", "6 guides; touches chr5:32158461-32158761_day0 over 34 bp"),
        "chr7:106793057-106793357_day4": ("keep", "8 guides; touches chr7:106793312-106793612_day0 over 46 bp"),
        # 2026-12-08. The 7 clusters merged through a chain of overlaps: every neighbouring pair in them
        # shares half or more, so each pair is one peak called twice; only the two ends drift apart.
        # Splitting would make 20 elements of 3-12 guides, so they stay merged.
        "chr10:8042943-8043410_day0_day2_day4": ("keep", "3 peaks, each pair sharing half or more; ends share 45%"),
        "chr10:86664770-86665250_day0_day2_day4": ("keep", "3 peaks, each pair sharing half or more; ends share 40%"),
        "chr10:86672416-86672871_day0_day2_day4": ("keep", "3 peaks, each pair sharing half or more; ends share 49%"),
        "chr17:29019782-29020250_day0_day2_day4": ("keep", "3 peaks, each pair sharing half or more; ends share 44%"),
        "chr19:11227464-11227968_day0_day2_day4": ("keep", "3 peaks, each pair sharing half or more; ends share 32%"),
        "chr4:55087310-55087877_day0_day2_day4": ("keep", "3 peaks, each pair sharing half or more; ends share 11%"),
        "chr5:154691437-154691906_day0_day2_day4": ("keep", "3 peaks, each pair sharing half or more; ends share 44%"),
    }
    return (PEAK_DECISIONS,)


@app.cell
def peak_open(PEAK_DECISIONS, PEAK_MAX_GUIDES, mo, peak_chains, small_peaks):
    _reviewable = sorted(set(small_peaks.element_id) | set(peak_chains.element_id))
    _open = [_e for _e in _reviewable if _e not in PEAK_DECISIONS]
    _extra = sorted(set(PEAK_DECISIONS) - set(_reviewable))
    _suggest = (small_peaks[small_peaks.joined_guides.le(PEAK_MAX_GUIDES) & small_peaks.element_id.isin(_open)]
                .sort_values(["element_id", "shares_bp"], ascending=[True, False])
                .drop_duplicates("element_id"))  # the neighbour it shares most with, not the smallest join
    _lines = "\n".join(
        f'    "{_r.element_id}": ("join:{_r.neighbour}", "{_r.guides} guides, {_r.joined_guides} joined"),'
        for _r in _suggest.itertuples())

    mo.md(f"""
    **{len(PEAK_DECISIONS)} of {len(_reviewable)} elements decided**, {len(_open)} open{f"; {len(_extra)} line(s) naming no reviewed element: {_extra}" if _extra else ""}.

    {f"Suggested, to paste into `PEAK_DECISIONS` and edit:{chr(10)}```python{chr(10)}{_lines}{chr(10)}```" if _open else "Every element is decided."}
    """)


if __name__ == "__main__":
    app.run()
