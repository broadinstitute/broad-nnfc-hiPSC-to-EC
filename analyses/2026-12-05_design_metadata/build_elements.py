"""Original files -> design elements, positive control pairs and the gene TSS table.

Design elements record the design's intent only: no merging, no dedupe and nothing that
depends on where guides map (docs/adr/0001). Run after build_genes.py, whose genes and
loci files it reads: pixi run python build_elements.py
"""

import gzip
import re
from collections import defaultdict

import pandas as pd

from common import GTF_V43, LAB_TSS, LEGACY, OUT, check_inputs, label, lift_hg19_to_hg38

DAYS = {"d0_ipsc": "day0", "d2_meso": "day2", "d4_ec": "day4"}
REGION = re.compile(r"^(chr[\w]+):(\d+)-(\d+)$")
TSS_SUFFIX = re.compile(r"_TSS(_\d+)?$")
GENE_TYPES_IN_LOCI = {"protein_coding", "lncRNA"}
# symbols in the original files that GENCODE v43 names differently
ALIASES = {"C5ORF22": "C5orf22", "WAPAL": "WAPL", "C4ORF51": "C4orf51", "KIAA1211": "CRACD",
           "H2AFV": "H2AZ2", "KIAA0100": "BLTP2", "CCDC151": "ODAD3", "VWA9": "INTS14"}
# promoter targets the guide library names but no original file gives coordinates for
TSS_FROM_GENCODE = ["C2CD6", "C4orf51", "C5orf22", "INTS14", "TIMM29"]


def region(text):
    """'chr:s-e' as written in the design (start counted from 1) -> BED (chrom, start, end)."""
    chrom, s, e = REGION.match(text).groups()
    return chrom, int(s) - 1, int(e)


# --- GENCODE v43 ---------------------------------------------------------------------------

def read_gencode():
    genes, tx = {}, defaultdict(list)
    attr = lambda a, key: (m.group(1) if (m := re.search(f'{key} "([^"]+)"', a)) else None)
    with gzip.open(GTF_V43, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.split("\t", 8)
            if c[2] not in ("gene", "transcript"):
                continue
            gene_id = attr(c[8], "gene_id")
            if gene_id.endswith("_PAR_Y"):
                continue
            start, end, strand = int(c[3]) - 1, int(c[4]), c[6]
            tss = start if strand == "+" else end - 1
            if c[2] == "gene":
                genes[gene_id.split(".")[0]] = {"gene_id": gene_id.split(".")[0], "gene_symbol": attr(c[8], "gene_name"),
                                                "gene_type": attr(c[8], "gene_type"), "chrom": c[0], "strand": strand}
            else:
                tags = set(re.findall(r'tag "([^"]+)"', c[8]))
                tx[gene_id.split(".")[0]].append((tss, "MANE_Select" in tags, "basic" in tags))
    for gid, g in genes.items():
        mane = [t for t, is_mane, _ in tx[gid] if is_mane]
        basic = [t for t, _, is_basic in tx[gid] if is_basic]
        g["mane_tss"] = mane[0] if len(mane) == 1 else None
        g["basic_tss"] = (min(basic) if g["strand"] == "+" else max(basic)) if basic else None
        g["tss"] = g["mane_tss"] if g["mane_tss"] is not None else g["basic_tss"]
    return pd.DataFrame(genes.values())


def resolver(gencode):
    by_symbol = gencode.groupby("gene_symbol")["gene_id"].agg(list)

    def resolve(symbol):
        hits = by_symbol.get(ALIASES.get(symbol, symbol), [])
        if len(hits) != 1:
            raise SystemExit(f"check 7 failed: {symbol} names {len(hits)} genes in GENCODE v43")
        return hits[0]
    return resolve


def tss_window(tss, strand):
    """500 bp with the TSS 250 bp from the window's 5' edge, the convention of 240914_promoters_hg38_filtered.bed."""
    return (tss - 250, tss + 250) if strand == "+" else (tss - 249, tss + 251)


# --- design elements ---------------------------------------------------------------------

def library():
    lib = pd.read_csv(LEGACY / "guides" / "240918_EC_TAPseq_CRISPR.full.tsv", sep="\t", usecols=["guideSet", "subpool"], dtype=str)
    sets = set(lib["guideSet"].dropna())
    regions = {s for s in sets if REGION.match(s)}
    tss_genes = {TSS_SUFFIX.sub("", s) for s in sets if TSS_SUFFIX.search(s)}
    return regions, tss_genes


def peaks(library_regions):
    rows = []
    for stem, day in DAYS.items():
        bed = pd.read_csv(LEGACY / "guides" / f"{stem}.300bp.regions.hg38.bed", sep="\t", header=None, usecols=[0, 1, 2],
                          names=["chrom", "start", "end"])
        rows.append(bed.assign(day=day, source_file=f"{stem}.300bp.regions.hg38.bed"))
    p = pd.concat(rows, ignore_index=True)
    p["element_id"] = [f"{label(c, s, e)}_{d}" for c, s, e, d in zip(p.chrom, p.start, p.end, p.day)]
    p["design_role"], p["coordinates_from"] = "peak", "hg38"

    # check 3: the guide tool took the peaks in hg19; lifted back, a guide set is its peak shifted by 1 bp
    sets = pd.DataFrame([region(s) for s in sorted(library_regions)], columns=["chrom", "start", "end"])
    sets["name"] = sorted(library_regions)
    lifted, _ = lift_hg19_to_hg38(sets)
    back = {(c, s + 1, e) for c, s, e in zip(lifted.chrom, lifted.start, lifted.end)}
    intervals = set(zip(p.chrom, p.start, p.end))
    p["in_guide_library"] = [k in back for k in zip(p.chrom, p.start, p.end)]
    matched = intervals & back
    expected = {"peak intervals in the library": (len(matched), 3788), "peak intervals not in it": (len(intervals - matched), 122),
                "library regions that are no peak": (len(back - intervals), 24)}
    for what, (got, want) in expected.items():
        if got != want:
            raise SystemExit(f"check 3 failed: {what}: {got}, expected {want}")
    unmatched_sets = set(lifted.loc[[(c, s + 1, e) not in intervals for c, s, e in zip(lifted.chrom, lifted.start, lifted.end)], "name"])
    return p, unmatched_sets


def validated_enhancers(library_regions):
    v = pd.read_csv(LEGACY / "guides" / "validate_pairs_from_previous_studies.tsv", sep="\t")
    v38 = pd.DataFrame([region(r) for r in v.HG38], columns=["chrom", "start", "end"])
    v19 = pd.DataFrame([region(r) for r in v.HG19], columns=["chrom", "start", "end"]).assign(name=v.HG38.values)
    lifted, lost = lift_hg19_to_hg38(v19)
    lifted_labels = {label(c, s, e) for c, s, e in zip(lifted.chrom, lifted.start, lifted.end)}
    if len(lost) or lifted_labels != set(v.HG38) or len(v) != 26:
        raise SystemExit("check 5 failed: liftOver of the HG19 column does not give the HG38 column for all 26 rows")
    e = v38.assign(element_id=v.HG38.values, design_role="validated_enhancer", coordinates_from="hg19_liftover",
                   in_guide_library=v.HG19.isin(library_regions).values,
                   source_file="validate_pairs_from_previous_studies.tsv")
    return e.drop_duplicates("element_id"), v


def tss_targeting(gencode, resolve, library_tss_genes):
    parts = []
    p = pd.read_csv(LEGACY / "guides" / "240914_promoters_hg38_filtered.bed", sep="\t", header=None,
                    names=["chrom", "start", "end", "name", "score", "strand"])
    parts.append(p.assign(gene=p.name.str.replace(TSS_SUFFIX, "", regex=True), coordinates_from="hg38",
                          source_file="240914_promoters_hg38_filtered.bed"))

    gw = pd.read_csv(LEGACY / "guides" / "hand_kdr_cdh5_prkd1_promoters.bed", sep="\t", header=None,
                     names=["chrom", "start", "end", "name", "score", "strand"])
    four = gw[gw.name.isin(["HAND1", "KDR", "CDH5", "PRKD1"])]
    if len(four) != 4:
        raise SystemExit(f"expected one window each for HAND1, KDR, CDH5, PRKD1, found {len(four)}")
    parts.append(four.assign(gene=four.name, coordinates_from="hg38", source_file="hand_kdr_cdh5_prkd1_promoters.bed"))

    old = pd.read_csv(LEGACY / "guides" / "sox2_hey2_dll4_promoter_regions_from_old_file.bed", sep="\t", header=None,
                      names=["chrom", "start", "end", "name"])
    old = old[old.name.str.endswith("_TSS")]
    lifted, lost = lift_hg19_to_hg38(old)
    if len(lost):
        raise SystemExit(f"liftOver lost {list(lost.name)}")
    parts.append(lifted.assign(gene=lifted.name.str.replace(TSS_SUFFIX, "", regex=True), coordinates_from="hg19_liftover",
                               source_file="sox2_hey2_dll4_promoter_regions_from_old_file.bed"))

    design = pd.read_csv(LEGACY / "guides" / "positive_control_pairs_sceptre_results_evvie_design.tsv", sep="\t")
    points = design[design.gRNA_type == "TSS"][["grna_target", "old_name"]].drop_duplicates()
    pos = points.grna_target.str.extract(r"^(chr\w+):(\d+)$")
    hg19 = pd.DataFrame({"chrom": pos[0], "start": pos[1].astype(int) - 251, "end": pos[1].astype(int) + 250,
                         "name": points.grna_target.values})
    lifted, lost = lift_hg19_to_hg38(hg19)
    if len(lost):
        raise SystemExit(f"liftOver lost {list(lost.name)}")
    gene_of = dict(zip(points.grna_target, points.old_name.str.replace(TSS_SUFFIX, "", regex=True)))
    parts.append(lifted.assign(gene=lifted.name.map(gene_of), evvie_point=lifted.name, coordinates_from="hg19_liftover",
                               source_file="positive_control_pairs_sceptre_results_evvie_design.tsv"))

    rows = []
    for symbol in TSS_FROM_GENCODE:
        g = gencode.set_index("gene_id").loc[resolve(symbol)]
        s, e = tss_window(g.tss, g.strand)
        rows.append({"chrom": g.chrom, "start": s, "end": e, "gene": symbol, "coordinates_from": "gencode_v43_tss",
                     "source_file": "GENCODE v43 (MANE TSS, else 5'-most basic)"})
    parts.append(pd.DataFrame(rows))

    t = pd.concat(parts, ignore_index=True)
    t["intended_gene_id"] = t.gene.map(resolve)
    t["intended_gene_symbol"] = t.gene
    t["element_id"] = [f"{label(c, s, e)}_{g}" for c, s, e, g in zip(t.chrom, t.start, t.end, t.gene)]
    t["design_role"] = "tss_targeting"
    t["in_guide_library"] = t.gene.isin({ALIASES.get(g, g) for g in library_tss_genes} | library_tss_genes)
    return t


# --- pairs -------------------------------------------------------------------------------

def positive_control_pairs(elements, validated, tss, target_ids, resolve):
    pairs = []
    for el, sym, src in zip(validated.HG38, validated.Response_ID, validated.Source):
        pairs.append((el, sym, src))
    evvie = pd.read_csv(LEGACY / "guides" / "positive_control_pairs_sceptre_results_evvie.tsv", sep="\t")
    by_point = dict(zip(tss.evvie_point.dropna(), tss.loc[tss.evvie_point.notna(), "element_id"]))
    hg19_to_hg38 = dict(zip(validated.HG19, validated.HG38))
    for target, sym in zip(evvie.grna_target, evvie.response_id):
        element = by_point.get(target) or hg19_to_hg38.get(target)
        if element is None:
            raise SystemExit(f"check 6 failed: Evvie's {target} ({sym}) matches no design element")
        pairs.append((element, sym, "WTC11_random_DCTAP_screen"))
    for el, sym, gid in zip(tss.element_id, tss.intended_gene_symbol, tss.intended_gene_id):
        if gid in target_ids:
            pairs.append((el, sym, "tss_targeting"))
    df = pd.DataFrame(pairs, columns=["element_id", "intended_target_gene_symbol", "source"])
    df["intended_target_gene_id"] = df.intended_target_gene_symbol.map(resolve)
    df = (df.groupby(["element_id", "intended_target_gene_id", "intended_target_gene_symbol"], as_index=False)
            .agg(source=("source", lambda s: ";".join(sorted(set(s))))))
    missing_el = set(df.element_id) - set(elements.element_id)
    not_read_out = set(df.loc[~df.intended_target_gene_id.isin(target_ids), "intended_target_gene_symbol"])
    if missing_el or not_read_out:
        raise SystemExit(f"check 6 failed: elements not in the design {sorted(missing_el)}; genes not read out {sorted(not_read_out)}")
    return df[["element_id", "intended_target_gene_id", "intended_target_gene_symbol", "source"]]


# --- gene TSS table ----------------------------------------------------------------------

def gene_tss(gencode, design_ids, target_ids, loci):
    g = gencode.copy()
    g["locus"] = None
    for chrom, s, e, central in loci.itertuples(index=False):
        inside = (g.chrom == chrom) & g.tss.between(s, e - 1) & g.gene_type.isin(GENE_TYPES_IN_LOCI)
        g.loc[inside, "locus"] = central
    g = g[g.gene_id.isin(design_ids) | g.locus.notna()].copy()

    lab = pd.read_csv(LAB_TSS, sep="\t")
    lab_pos = dict(zip(lab.Ensembl_ID, lab.start - 1))  # the lab writes the position between bases, one past the TSS

    def choice(r):
        pos = lab_pos.get(r.gene_id)
        if pos is None:
            return "not_in_lab_file"
        return "mane" if pos == r.mane_tss else "basic_5prime" if pos == r.basic_tss else "other_transcript"

    out = pd.DataFrame({
        "gene_id": g.gene_id, "gene_symbol": g.gene_symbol, "gene_type": g.gene_type, "strand": g.strand,
        "mane_chrom": g.chrom.where(g.mane_tss.notna()), "mane_start": g.mane_tss, "mane_end": g.mane_tss + 1,
        "basic_chrom": g.chrom.where(g.basic_tss.notna()), "basic_start": g.basic_tss, "basic_end": g.basic_tss + 1,
        "lab_choice": [choice(r) for r in g.itertuples()],
        "locus": g.locus, "is_target_gene": g.gene_id.isin(target_ids),
        "is_central_gene": g.gene_symbol.isin(set(loci.central)) & g.locus.eq(g.gene_symbol),
    })
    for c in ["mane_start", "mane_end", "basic_start", "basic_end"]:
        out[c] = out[c].astype("Int64")
    return out.sort_values(["gene_symbol"]).reset_index(drop=True)


def main():
    check_inputs()
    gencode = read_gencode()
    resolve = resolver(gencode)
    library_regions, library_tss_genes = library()

    genes = pd.read_csv(OUT / "metadata_genes_final.csv")
    target_ids = set(genes.intended_target_gene_id.str.split(".").str[0])
    loci = pd.read_csv(OUT / "ec_screen_16_loci_2mb_locus.bed", sep="\t", header=None, names=["chrom", "start", "end", "central"])

    p, unmatched_sets = peaks(library_regions)
    v_el, validated = validated_enhancers(library_regions)
    t = tss_targeting(gencode, resolve, library_tss_genes)
    norm = lambda s: ALIASES.get(s, s)
    untargeted = {g for g in library_tss_genes if g not in {"safe_targeting", "negative_control"}}
    untargeted = sorted(g for g in untargeted if norm(g) not in {norm(x) for x in t.gene})
    if untargeted:
        raise SystemExit(f"promoter targets in the guide library with no TSS-targeting element: {untargeted}")
    if not unmatched_sets <= set(validated.HG19):
        raise SystemExit(f"check 3 failed: library regions that are neither a peak nor a validated enhancer: {sorted(unmatched_sets - set(validated.HG19))}")

    cols = ["chrom", "start", "end", "element_id", "design_role", "day", "intended_gene_id", "intended_gene_symbol",
            "coordinates_from", "in_guide_library", "source_file"]
    elements = pd.concat([p, v_el, t], ignore_index=True).reindex(columns=cols)
    if elements.element_id.duplicated().any():
        raise SystemExit(f"duplicate element ids: {sorted(elements.element_id[elements.element_id.duplicated()])}")
    pairs = positive_control_pairs(elements, validated, t, target_ids, resolve)
    elements.insert(cols.index("element_id") + 1, "is_in_positive_control_pair", elements.element_id.isin(pairs.element_id))
    elements = elements.sort_values(["chrom", "start", "end", "element_id"]).reset_index(drop=True)
    for c in ["start", "end"]:
        elements[c] = elements[c].astype(int)

    design_ids = target_ids | set(t.intended_gene_id) | set(pairs.intended_target_gene_id)
    tss = gene_tss(gencode, design_ids, target_ids, loci)
    missing = target_ids - set(tss.gene_id)
    if missing:
        raise SystemExit(f"check 7 failed: target genes missing from GENCODE v43: {sorted(missing)}")
    # the genes file names target genes in GENCODE v44; report where v43 names them differently
    v43_symbol = dict(zip(gencode.gene_id, gencode.gene_symbol))
    renamed = sorted({f"{s} (v44) = {v43_symbol[i]} (v43)" for i, s in
                      zip(genes.intended_target_gene_id.str.split(".").str[0], genes.intended_target_gene_symbol) if v43_symbol[i] != s})
    print(f"target genes named differently in v43 and v44: {len(renamed)} {renamed}")

    elements.to_csv(OUT / "design_elements.tsv", sep="\t", index=False)
    pairs.to_csv(OUT / "positive_control_pairs.tsv", sep="\t", index=False)
    tss.to_csv(OUT / "gene_tss.tsv", sep="\t", index=False)
    print(elements.design_role.value_counts().to_string())
    print(f"in the guide library: {elements.in_guide_library.sum()} of {len(elements)}")
    print(f"positive control pairs: {len(pairs)} ({pairs.source.value_counts().to_dict()})")
    print(f"gene TSS table: {len(tss)} genes, {tss.locus.notna().sum()} inside a locus, lab choice {tss.lab_choice.value_counts().to_dict()}")
    outside = tss[tss.is_target_gene & tss.locus.isna()]
    print(f"target genes outside every locus: {len(outside)}")


if __name__ == "__main__":
    main()
