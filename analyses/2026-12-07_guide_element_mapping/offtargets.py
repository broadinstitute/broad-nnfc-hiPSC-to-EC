"""Off-target sites for the five controls that look like they bind something.

cas-offinder is installed but unusable here: its only OpenCL device is the
Apple GPU, whose kernel reports hits it has not found (226 of 234 rows in a
3-mismatch test were 10-20 mismatches away, all labelled 0). So this scans
the genome directly: every NRG site whose spacer is within MAX_MM mismatches,
and every site reached by a DNA or RNA bulge of up to MAX_BULGE bases with
MAX_MM_BULGE mismatches besides. No seed is assumed, so a mismatch may fall
anywhere, and NAG is searched as well as NGG.

A bulge is a query of its own: a DNA bulge leaves `b` genomic bases unpaired,
so the window is `b` longer than the spacer and the guide's bases sit either
side of the gap; an RNA bulge leaves `b` guide bases unpaired, so the window
is `b` shorter. Both are a list of (offset in the window, guide base), which
is what `score` takes, and the plain search is the list with no gap in it.

The genome pass is the cost, so each window length is read once per contig
per strand into `columns` and every query of that length is then scored in
memory.

    pixi run --manifest-path ~/GitHub/crispr-analysis-utils/pyproject.toml \
        -e dev python -I offtargets.py
"""
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pysam

GENOME = "/Users/emattei/Annotations/HG38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta"
OUT = Path(__file__).resolve().parent / "offtargets"  # beside this file: results/ is gitignored
MAX_MM = 6          # mismatches allowed with no bulge
MAX_MM_BULGE = 3    # a bulge already costs binding energy; six more mismatches is not a site
MAX_BULGE = 1       # one base, DNA or RNA, as cas-offinder's own default search does
# the gene each guide moves in the day 0 calibration
GUIDES = {
    "TSS_1927": ("GGAACCGCCCGGCCGCGGGT", "POLDIP2"),
    "TSS_5175": ("GCCCATACCGTAGGAGGCGG", "DDX56"),
    "TSS_5387": ("GGTTCGCGTACGTTATCCAA", "KIFC2"),
    "TSS_5336": ("GCATCAACGATACATCGCTA", "PIF1"),
    "TSS_5087": ("GTTAGTGGCCCGGGCTGGTG", "TOP2A"),
}
COMP = bytes.maketrans(b"ACGTN", b"TGCAN")


def queries(spacer: str, max_bulge: int) -> list[tuple[str, int, int, tuple]]:
    """(label, window length, mismatch budget, ((offset, base), ...)) per query."""
    s = spacer.encode()
    n = len(s)
    out = [("none", n, MAX_MM, tuple(enumerate(s)))]
    seen = {out[0][3]}
    for b in range(1, max_bulge + 1):
        # a DNA bulge: b genomic bases nobody pairs, between guide bases p-1 and p
        for p in range(1, n):
            pairs = tuple([(o, s[o]) for o in range(p)] + [(o + b, s[o]) for o in range(p, n)])
            if pairs not in seen:
                seen.add(pairs)
                out.append((f"DNA{b}@{p}", n + b, MAX_MM_BULGE, pairs))
        # an RNA bulge: b guide bases nobody pairs, so the window is shorter
        for p in range(n - b + 1):
            pairs = tuple(enumerate(s[:p] + s[p + b :]))
            if pairs not in seen:
                seen.add(pairs)
                out.append((f"RNA{b}@{p}", n - b, MAX_MM_BULGE, pairs))
    return out


def candidates(seq: np.ndarray, length: int) -> np.ndarray:
    """Starts of windows of `length` followed by an NRG PAM: 7 positions in 8 go."""
    n = len(seq) - length - 3
    if n <= 0:
        return np.empty(0, np.int64)
    r, g = seq[length + 1 : length + 1 + n], seq[length + 2 : length + 2 + n]
    return np.flatnonzero(((r == 65) | (r == 71)) & (g == 71)).astype(np.int64)


def columns(seq: np.ndarray, idx: np.ndarray, length: int) -> np.ndarray:
    """The window's bases, one row per offset: the genome pass, paid once."""
    cols = np.empty((length, len(idx)), np.uint8)
    for o in range(length):
        np.take(seq, idx + o, out=cols[o])
    return cols


def score(cols: np.ndarray, pairs: tuple, budget: int) -> tuple[np.ndarray, np.ndarray]:
    """Positions in `cols` within `budget` mismatches of `pairs`, and the counts."""
    alive = None  # None means "every window still in budget": no gather needed yet
    mm = np.zeros(cols.shape[1], np.uint8)
    for k, (o, base) in enumerate(pairs):
        mm += (cols[o] if alive is None else cols[o, alive]) != base
        if k % 4 == 3:  # most windows are over budget by the eighth base
            keep = mm <= budget
            alive = np.flatnonzero(keep) if alive is None else alive[keep]
            mm = mm[keep]
            if not len(alive):
                return alive, mm
    keep = mm <= budget
    alive = np.flatnonzero(keep) if alive is None else alive[keep]
    return alive, mm[keep]


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    plan = {name: queries(spacer, MAX_BULGE) for name, (spacer, _) in GUIDES.items()}
    lengths = sorted({q[1] for qs in plan.values() for q in qs})
    print(f"{sum(len(q) for q in plan.values())} queries over window lengths {lengths}")

    fasta = pysam.FastaFile(GENOME)
    # one row per site per guide: a site several queries reach keeps the best
    best: dict[tuple, tuple] = {}
    for contig in fasta.references:
        raw = fasta.fetch(contig).upper().encode()
        for strand, seq in (("+", np.frombuffer(raw, np.uint8)),
                            ("-", np.frombuffer(raw.translate(COMP)[::-1], np.uint8))):
            for length in lengths:
                idx = candidates(seq, length)
                if not len(idx):
                    continue
                cols = columns(seq, idx, length)
                for name, qs in plan.items():
                    for label, qlen, budget, pairs in qs:
                        if qlen != length:
                            continue
                        hits, mm = score(cols, pairs, budget)
                        for h, m in zip(hits.tolist(), mm.tolist()):
                            i = int(idx[h])
                            start = i if strand == "+" else len(seq) - i - length
                            key = (name, contig, start, strand, length)
                            site = seq[i : i + length + 3].tobytes().decode()
                            row = (m, label, site[:-3], site[-3:])
                            if key not in best or row < best[key]:
                                best[key] = row
                del cols
        print(f"  {contig}: {len(best):,} sites so far", flush=True)

    path = OUT / "offtarget_sites.tsv"
    with open(path, "w") as out:
        out.write("guide\tchr\tstart\tstrand\tbulge\tgenomic_site\tpam\tmismatches\n")
        for (name, contig, start, strand, _), (m, label, site, pam) in sorted(
            best.items(), key=lambda kv: (kv[0][0], kv[1][0], kv[0][1], kv[0][2])
        ):
            out.write(f"{name}\t{contig}\t{start}\t{strand}\t{label}\t{site}\t{pam}\t{m}\n")
    print(f"\n{len(best):,} sites -> {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
