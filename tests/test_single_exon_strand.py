#!/usr/bin/env python3
"""Regression test and before/after check for single-exon minus-strand bugs
in select_best_transcripts.pl (requires Bio::EnsEMBL Perl modules).

Run with pytest:
    pytest tests/test_single_exon_strand.py -v

Run as a before/after comparison against `main`:
    python3 tests/test_single_exon_strand.py
"""

from __future__ import annotations

import re
import subprocess
import tempfile
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
SCRIPT_REL = Path("src/perl/ensembl/tools/anno/support_scripts_perl/select_best_transcripts.pl")
SCRIPT_PATH = REPO_ROOT / SCRIPT_REL


def _has_ensembl_perl() -> bool:
    """Return True if Bio::EnsEMBL::Exon is available to perl."""
    proc = subprocess.run(
        ["perl", "-MBio::EnsEMBL::Exon", "-e", "1"],
        capture_output=True,
        check=False,
    )
    return proc.returncode == 0


def _longest_orf_aa(cdna: str) -> int:
    """Return longest complete sense-strand ATG..stop ORF length in amino acids."""
    best, stops = 0, {"TAA", "TAG", "TGA"}
    for frame in range(3):
        i = frame
        while i + 3 <= len(cdna):
            if cdna[i : i + 3] != "ATG":
                i += 3
                continue
            j = i + 3
            while j + 3 <= len(cdna) and cdna[j : j + 3] not in stops:
                j += 3
            if j + 3 <= len(cdna):
                best = max(best, (j - i) // 3)
                i = j
            i += 3
    return best


def run_case(script_path: Path, unstranded: bool) -> dict[str, int]:
    """Run select_best_transcripts.pl on 4 '+' and 4 '-' single-exon coding genes."""
    rev = str.maketrans("ACGT", "TGCA")
    # TTA = Leu on sense, revcomp = TAA (STOP) on antisense; UTRs have stops in all frames.
    orf = "ATG" + ("GCTTTAGAATTACTGTTA" * 50)[:894] + "TAA"
    utr5, utr3 = ("TAATAGTGATTACTATCA" * 30)[:400], ("TAATAGTGATTACTATCA" * 30)[:500]
    tx_sense = utr5 + orf + utr3

    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        parts, gtf_lines, pos = ["A" * 500], [], 501
        for idx, true_strand in enumerate(["+"] * 4 + ["-"] * 4, start=1):
            genomic = tx_sense if true_strand == "+" else tx_sense.translate(rev)[::-1]
            end = pos + len(genomic) - 1
            strand_col = "." if unstranded else true_strand
            attrs = f'gene_id "g{idx}"; transcript_id "t{idx}";'
            gtf_lines.append(f"chr1\tST\ttranscript\t{pos}\t{end}\t.\t{strand_col}\t.\t{attrs}\n")
            gtf_lines.append(f'chr1\tST\texon\t{pos}\t{end}\t.\t{strand_col}\t.\t{attrs} exon_number "1";\n')
            parts.extend([genomic, "A" * 500])
            pos = end + 501

        genome = "".join(parts)
        fa, in_gtf, out_gtf = tmp_dir / "g.fa", tmp_dir / "in.gtf", tmp_dir / "out.gtf"
        fa.write_text(f">chr1\n{genome}\n", encoding="utf-8")
        in_gtf.write_text("".join(gtf_lines), encoding="utf-8")

        subprocess.run(
            [
                "perl",
                str(script_path),
                "-genome_file",
                str(fa),
                "-region_details",
                f"chr1.rs1.re{len(genome)}",
                "-input_gtf_file",
                str(in_gtf),
                "-output_gtf_file",
                str(out_gtf),
                "-final_biotype",
                "transcriptomic",
                "-cds_search",
            ],
            check=True,
            capture_output=True,
            text=True,
        )

        cdna = dict(re.findall(r">(\S+)\n([ACGTN]+)", Path(f"{out_gtf}.cdna").read_text(encoding="utf-8")))
        counts = {"+": 0, "-": 0}
        for line in out_gtf.read_text(encoding="utf-8").splitlines():
            cols = line.split("\t")
            if len(cols) == 9 and cols[2] == "transcript":
                tid = re.search(r'transcript_id "([^"]+)"', cols[8])
                if tid and _longest_orf_aa(cdna.get(tid.group(1), "")) >= 100:
                    counts[cols[6]] += 1
        return counts


@pytest.mark.skipif(not _has_ensembl_perl(), reason="Bio::EnsEMBL Perl modules not installed")
def test_unstranded_single_exon_recovers_both_strands() -> None:
    """Unstranded ('.') single-exon coding transcripts recover both '+' and '-' genes."""
    assert run_case(SCRIPT_PATH, unstranded=True) == {"+": 4, "-": 4}


@pytest.mark.skipif(not _has_ensembl_perl(), reason="Bio::EnsEMBL Perl modules not installed")
def test_explicit_minus_strand_preserves_cds() -> None:
    """Explicit '-' single-exon coding transcripts retain >=100 aa CDS after UTR trimming."""
    assert run_case(SCRIPT_PATH, unstranded=False) == {"+": 4, "-": 4}


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as td:
        base = Path(td) / "baseline.pl"
        base.write_text(
            subprocess.check_output(["git", "show", f"main:{SCRIPT_REL}"], cwd=REPO_ROOT, text=True),
            encoding="utf-8",
        )
        for name, flag in (("unstranded_dot", True), ("explicit_strand_utr", False)):
            print(f"{name:<20} main={run_case(base, flag)}  fixed={run_case(SCRIPT_PATH, flag)}")
