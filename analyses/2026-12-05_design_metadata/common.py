"""Paths and checks shared by build_genes.py and build_elements.py."""

import hashlib
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
LEGACY = REPO / "metadata" / "legacy"
OUT = REPO / "results" / "2026-12-05_design_metadata"
HOME = Path.home()
CHAIN = HOME / "Annotations/HG19/hg19ToHg38.over.chain.gz"
GTF_V43 = HOME / "Annotations/HG38/GENCODE/gencode.v43.primary_assembly.annotation.gtf.gz"
TRANSCRIPTS_V44 = HOME / "Annotations/HG38/GENCODE/gencode.v44.transcripts.fa.bgz"
TRANSCRIPTS_V43 = HOME / "Annotations/HG38/GENCODE/gencode.v43.transcripts.fa.gz"
LAB_TSS = HOME / "Annotations/HG38/GENCODE/gencode.v43.protein_coding.TSS1bp.bed6"


def md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_inputs() -> None:
    """Stop unless every original and reference file matches its recorded md5."""
    bad = []
    for listing, root in [(HERE / "legacy.md5", LEGACY), (HERE / "references.md5", HOME)]:
        for line in listing.read_text().splitlines():
            expected, name = line.split("  ", 1)
            path = root / name
            if not path.exists():
                bad.append(f"missing: {path}")
            elif md5(path) != expected:
                bad.append(f"changed: {path}")
    if bad:
        raise SystemExit("input check failed:\n  " + "\n  ".join(bad))


def lift_hg19_to_hg38(bed: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """liftOver chrom/start/end/name (BED4: liftOver reads a 6th column as strand and clobbers it).

    Returns (lifted, unmapped); `name` must be unique so rows can be joined back.
    """
    if bed["name"].duplicated().any():
        raise ValueError("lift_hg19_to_hg38 needs unique names")
    with tempfile.TemporaryDirectory() as tmp:
        src, dst, unmapped = (Path(tmp) / n for n in ("in.bed", "out.bed", "unmapped.bed"))
        bed[["chrom", "start", "end", "name"]].to_csv(src, sep="\t", header=False, index=False)
        subprocess.run(["liftOver", src, CHAIN, dst, unmapped], check=True, capture_output=True)
        cols = ["chrom", "start", "end", "name"]
        lifted = pd.read_csv(dst, sep="\t", header=None, names=cols, dtype={"name": str})
        lost = [l.split("\t")[3].strip() for l in unmapped.read_text().splitlines() if not l.startswith("#")]
    return lifted, bed[bed["name"].isin(lost)]


def label(chrom: str, start: int, end: int) -> str:
    """chr:start-end counted from 1, so pasting it into a genome browser shows exactly the BED window."""
    return f"{chrom}:{start + 1}-{end}"
