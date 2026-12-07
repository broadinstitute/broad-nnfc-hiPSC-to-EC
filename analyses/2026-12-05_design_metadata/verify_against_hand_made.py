"""One-time comparison of the built tables with the hand-made files they replace (checks 4 and 6).

The hand-made files are archived after this passes, so the comparison lives here, not in the
build. Run with the folder that holds them and the v3 guide design results:
  pixi run python verify_against_hand_made.py <hand-made dir> <guide design v3 results dir>
"""

import sys
from pathlib import Path

import pandas as pd

from common import ELEMENTS_OUT, label

BED6 = ["chrom", "start", "end", "c4", "c5", "c6"]


def windows(df):
    return set(zip(df.chrom, df.start.astype(int), df.end.astype(int)))


def main(hand: Path, v3: Path) -> int:
    e = pd.read_csv(ELEMENTS_OUT / "design_elements_raw.tsv", sep="\t")
    pairs = pd.read_csv(ELEMENTS_OUT / "positive_control_pairs_raw.tsv", sep="\t")
    t = e[e.design_role == "tss_targeting"]
    failed = False

    # check 4a: our liftOver reproduces the hand-lifted hg19 sources exactly
    for name, src in [("sox2_hey2_dll4_promoter_regions_from_old_file_TSS_hg38.bed", "sox2_hey2_dll4_promoter_regions_from_old_file.bed"),
                      ("positive_control_pairs_sceptre_results_evvie_design_TSS_hg38_final.bed", "positive_control_pairs_sceptre_results_evvie_design.tsv")]:
        ref = windows(pd.read_csv(hand / name, sep="\t", header=None, names=BED6))
        ours = windows(t[t.source_file == src])
        ok = ref == ours
        failed |= not ok
        print(f"check 4 {'ok  ' if ok else 'FAIL'} {src}: {len(ours & ref)}/{len(ref)} hand-lifted windows reproduced")

    # check 4b: every difference from the hand-made promoter list is accounted for
    extra = pd.read_csv(hand / "extra_list_of_targeted_elements_hg38.bed", sep="\t", header=None, names=BED6)
    ref, ours = windows(extra), windows(t)
    only_ours, only_ref = sorted(ours - ref), sorted(ref - ours)
    print(f"check 4: {len(ours & ref)} TSS-targeting windows equal the hand-made list; {len(only_ours)} only here, {len(only_ref)} only there")
    named = lambda w, df, col: ";".join(df.loc[(df.chrom == w[0]) & (df.start == w[1]) & (df.end == w[2]), col].astype(str))
    for w in only_ours:
        print(f"  here only   {label(*w)}  {named(w, t, 'element_id')}")
    for w in only_ref:
        print(f"  there only  {label(*w)}  {named(w, extra, 'c5')}  [{named(w, extra, 'c6')}]")

    # check 6b: Evvie's and the validated pairs name the same genes as v3's positive-control table
    v3p = pd.read_csv(v3 / "inputs" / "positive_control_genes_v2.tsv", sep="\t")
    v3_pairs = set(zip(v3p.grna_target, v3p.response_id))
    studies = pairs[pairs.source.str.contains("WTC11|Pilot")]
    el = e.set_index("element_id")
    # v3 names an element as chr:start-end with start counted from 1 or from 0 (the bedtools merge column), or by its element id
    def keys(r):
        c, s, e_ = el.at[r.element_id, "chrom"], el.at[r.element_id, "start"], el.at[r.element_id, "end"]
        return {(n, r.intended_target_gene_id) for n in (label(c, s, e_), f"{c}:{s}-{e_}", r.element_id)}
    missing = [f"{r.element_id} {r.intended_target_gene_symbol}" for r in studies.itertuples() if not keys(r) & v3_pairs]
    print(f"check 6 {'ok  ' if not missing else 'note'}: {len(studies) - len(missing)}/{len(studies)} study pairs are in v3's table")
    for m in missing:
        print(f"  not in v3   {m}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1]), Path(sys.argv[2])))
