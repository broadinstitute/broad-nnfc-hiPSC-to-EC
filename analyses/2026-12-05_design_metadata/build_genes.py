"""Original files -> target genes file and loci files.

A port of 2025-10-08_create_gene_metadata (annotate_gene_primers.py, then
create_gene_metadata.py) that must reproduce its metadata_genes_final.csv byte for byte.
Run: pixi run python build_genes.py
"""

import csv
import gzip
from multiprocessing import Pool

import pandas as pd

from common import LEGACY, OUT, TRANSCRIPTS_V44, check_inputs, md5

# md5 of results/2025-10-08_create_gene_metadata/metadata_genes_final.csv, the file 24 analyses read
GENES_MD5 = "4b1a4076ebe75afa823b05b58e897730"
FASTA_FIELDS = ["transcript_id", "gene_id", "otthumg_id", "otthumt_id", "transcript_name", "gene_symbol", "gene_length", "gene_type"]
KEPT = ["transcript_id", "gene_id", "gene_symbol", "gene_type"]
MATCH_COLUMNS = ["outer_primer", "inner_primer", "outer_distance_from_transcript_end",
                 "inner_distance_from_transcript_end", "distance_between_primers", "primers_found",
                 "is_intended_target", "intended_target_gene_symbol"] + KEPT


def read_fasta(path):
    name, seq = None, []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].rstrip("\n"), []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def match_batch(args):
    """Every (transcript, primer pair) where the inner primer occurs, as annotate_gene_primers.py wrote it."""
    batch, primers = args
    out = []
    for transcript_id, seq in batch:
        parts = transcript_id.split("|")
        for p in primers:
            inner_pos = seq.find(p["inner_primer"])
            if inner_pos == -1:
                continue
            outer_pos = seq.find(p["outer_primer"])
            row = {
                "outer_primer": p["outer_primer"],
                "inner_primer": p["inner_primer"],
                "outer_distance_from_transcript_end": len(seq) - (outer_pos + len(p["outer_primer"])) if outer_pos != -1 else -1,
                "inner_distance_from_transcript_end": len(seq) - (inner_pos + len(p["inner_primer"])),
                "distance_between_primers": abs(outer_pos - inner_pos) if outer_pos != -1 else -1,
                "primers_found": "both" if outer_pos != -1 else "inner",
                "is_intended_target": p["intended_target_gene_symbol"] in parts,
                "intended_target_gene_symbol": p["intended_target_gene_symbol"],
            }
            for field in KEPT:
                i = FASTA_FIELDS.index(field)
                row[field] = parts[i] if i < len(parts) else None
            out.append(row)
    return out


def primer_matches(raw_csv, fasta, out_csv):
    with open(raw_csv, newline="") as f:
        primers = list(csv.DictReader(f))
    transcripts = list(read_fasta(fasta))
    batches = [(transcripts[i:i + 1000], primers) for i in range(0, len(transcripts), 1000)]
    with Pool(8) as pool:
        rows = [r for batch in pool.imap(match_batch, batches) for r in batch]  # imap keeps FASTA order
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=MATCH_COLUMNS)
        w.writeheader()
        w.writerows(rows)


def split_join(value, mapping):
    return ",".join(mapping.get(g, g) for g in value.split(",")) if pd.notna(value) else value


def main():
    check_inputs()
    (OUT / "intermediates").mkdir(parents=True, exist_ok=True)
    matches_csv = OUT / "intermediates" / "primer_matches.csv"
    primer_matches(LEGACY / "genes" / "metadata_genes_raw.csv", TRANSCRIPTS_V44, matches_csv)

    raw = pd.read_csv(LEGACY / "genes" / "metadata_genes_raw.csv")
    matches = pd.read_csv(matches_csv)
    symbol_to_id = {r["gene_symbol"]: r["gene_id"] for _, r in matches.iterrows()}
    # primers whose transcripts never carry the intended symbol: rename to the symbol they do hit
    n_intended = matches.groupby("inner_primer")["is_intended_target"].sum()
    renamed = matches[matches["inner_primer"].isin(n_intended[n_intended == 0].index)]
    rename = {r["intended_target_gene_symbol"]: r["gene_symbol"] for _, r in renamed.iterrows()}

    info = pd.read_csv(LEGACY / "ec_screen_16_loci_2mb_info_raw.tsv", sep="\t")
    loci = pd.read_csv(LEGACY / "ec_screen_16_loci_2mb_locus_raw.bed", sep="\t", header=None,
                       names=["chrom", "start", "end", "gene_symbol"])
    info["central_gene"] = info["central_gene"].replace(rename)
    for col in ["gene_names", "genes_above_tpm_ids", "ubiq_genes"]:
        # shortcut: splits on "," as the original did, though these cells use ";", so only single-gene cells are renamed
        info[col] = info[col].apply(split_join, mapping=rename)
    loci["gene_symbol"] = loci["gene_symbol"].replace(rename)
    info = info.rename(columns={
        "locus": "central_gene_id", "central_gene": "central_gene_symbol", "gene_names": "locus_gene_symbols",
        "genes_above_tpm_ids": "gene_above_tpm_symbols", "n_ubiq_genes": "n_ubiquitinous_genes",
        "ubiq_genes": "ubiquitinous_gene_symbols"})
    info.to_csv(OUT / "ec_screen_16_loci_2mb_info.tsv", sep="\t", index=False)
    loci.to_csv(OUT / "ec_screen_16_loci_2mb_locus.bed", sep="\t", index=False, header=False)

    locus_of = {}
    for _, r in info.iterrows():
        central = r["central_gene_symbol"]
        locus_of[central] = (True, central)
        for g in r["locus_gene_symbols"].split(";"):
            if not locus_of.get(g, [False])[0]:
                locus_of[g] = (False, central)

    extra = pd.read_csv(LEGACY / "genes" / "all_genes_for_primer_design_w_tpm_legacy.tsv", sep="\t")
    extra["updated_gene_name"] = extra["gene_name"].replace(rename)
    for kind in set(extra["type"]):
        extra[kind.replace(" ", "_").lower()] = extra["type"].apply(lambda x: kind in x)

    genes = raw
    genes["intended_target_gene_symbol"] = genes["intended_target_gene_symbol"].replace(rename)
    genes["intended_target_gene_id"] = genes["intended_target_gene_symbol"].replace(symbol_to_id)
    genes["is_central_gene"] = genes["intended_target_gene_symbol"].apply(lambda x: locus_of[x][0] if x in locus_of else False)
    genes["locus_central_gene"] = genes["intended_target_gene_symbol"].apply(lambda x: locus_of[x][1] if x in locus_of else None)
    for new, source in {"is_d0_marker": "d0_marker", "is_d2_marker": "d2_marker", "is_d4_marker": "d4_marker",
                        "is_housekeeping_gene": "p2_housekeeping", "is_in_positive_control_pair": "positive_control"}.items():
        flag = dict(zip(extra["updated_gene_name"], extra[source]))
        genes[new] = genes["intended_target_gene_symbol"].apply(lambda x: flag.get(x, False))
    genes = genes[["intended_target_gene_id", "intended_target_gene_symbol", "outer_primer", "inner_primer",
                   "inner_primer_adapter", "is_central_gene", "locus_central_gene", "is_d0_marker", "is_d2_marker",
                   "is_d4_marker", "is_housekeeping_gene", "is_in_positive_control_pair", "well", "batch"]]
    out = OUT / "metadata_genes_final.csv"
    genes.to_csv(out, index=False)
    if md5(out) != GENES_MD5:
        raise SystemExit(f"check 2 failed: {out} differs from the genes file analyses read (md5 {GENES_MD5})")
    print(f"check 2 ok: {out.name} reproduces the genes file byte for byte ({len(genes)} primer pairs)")


if __name__ == "__main__":
    main()
