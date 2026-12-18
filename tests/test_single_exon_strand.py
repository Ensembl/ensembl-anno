#!/usr/bin/env python3
"""Minimal regression test and before/after check for single-exon minus-strand bugs
in select_best_transcripts.pl.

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

REPO_ROOT = Path(__file__).resolve().parent.parent
SCRIPT_REL = Path("src/perl/ensembl/tools/anno/support_scripts_perl/select_best_transcripts.pl")
SCRIPT_PATH = REPO_ROOT / SCRIPT_REL

# Single-file mock pre-populating %INC for Bio::EnsEMBL::* with exact Ensembl Core
# coordinate semantics (coding_region_start = min coord, coding_region_end = max coord).
MOCK_ENSEMBL_PM = r"""
package MockEnsembl;
use strict; use warnings;
BEGIN {
  $INC{$_} = __FILE__ for qw(
    Bio/EnsEMBL/Utils/Exception.pm Bio/EnsEMBL/Gene.pm Bio/EnsEMBL/Exon.pm
    Bio/EnsEMBL/DBEntry.pm Bio/EnsEMBL/Transcript.pm Bio/EnsEMBL/DBSQL/DBAdaptor.pm
    Bio/EnsEMBL/Analysis.pm Bio/EnsEMBL/Translation.pm Bio/EnsEMBL/DnaDnaAlignFeature.pm
    Bio/EnsEMBL/Analysis/Runnable/GeneBuilder.pm Bio/EnsEMBL/Variation/Utils/FastaSequence.pm
    Bio/EnsEMBL/Analysis/Tools/GeneBuildUtils/GeneUtils.pm
    Bio/EnsEMBL/Analysis/Tools/GeneBuildUtils/ExonUtils.pm
    Bio/EnsEMBL/Analysis/Tools/GeneBuildUtils/TranscriptUtils.pm
    Bio/EnsEMBL/Analysis/Tools/GeneBuildUtils/TranslationUtils.pm
    Bio/EnsEMBL/Analysis/Tools/Algorithms/ClusterUtils.pm
  );
}
package Bio::EnsEMBL::Utils::Exception;
use Exporter 'import'; our @EXPORT_OK = qw(warning throw);
sub warning { warn "WARNING: $_[0]\n" } sub throw { die "THROW: $_[0]\n" }
package Bio::EnsEMBL::Variation::Utils::FastaSequence;
use Exporter 'import'; our @EXPORT_OK = qw(setup_fasta get_fasta_seq);
our %SEQS;
sub setup_fasta {
  my (%a) = @_; open my $fh, '<', $a{-FASTA} or die $!; my $n = '';
  while (<$fh>) { chomp; if (/^>(\S+)/) { $n = $1; $SEQS{$n} = ''; } else { $SEQS{$n} .= uc($_); } }
}
sub get_fasta_seq {
  my ($n, $s, $e, $st) = @_; my $q = substr($SEQS{$n}, $s - 1, $e - $s + 1);
  if (defined $st && $st == -1) { $q = reverse $q; $q =~ tr/ACGTN/TGCAN/; }
  return $q;
}
package Bio::EnsEMBL::SeqObj;
sub new { bless { seq => $_[1] }, $_[0] } sub seq { $_[0]->{seq} }
package Bio::EnsEMBL::Slice;
sub new { my ($c, %a) = @_; bless \%a, $c }
sub seq_region_name { $_[0]->{-seq_region_name} } sub length { $_[0]->{-seq_region_length} }
sub name { $_[0]->{-seq_region_name} }
package Bio::EnsEMBL::Analysis; sub new { my ($c, %a) = @_; bless \%a, $c }
package Bio::EnsEMBL::Exon;
sub new { my ($c, %a) = @_; bless { start=>$a{-START}, end=>$a{-END}, strand=>$a{-STRAND}//1, slice=>$a{-SLICE} }, $c }
sub start { $_[0]->{start} = $_[1] if defined $_[1]; $_[0]->{start} }
sub end   { $_[0]->{end}   = $_[1] if defined $_[1]; $_[0]->{end} }
sub seq_region_start { $_[0]->{start} } sub seq_region_end { $_[0]->{end} }
sub strand { $_[0]->{strand} } sub slice { $_[0]->{slice} } sub length { $_[0]->{end} - $_[0]->{start} + 1 }
sub seq { Bio::EnsEMBL::SeqObj->new(Bio::EnsEMBL::Variation::Utils::FastaSequence::get_fasta_seq($_[0]->{slice}->seq_region_name, $_[0]->{start}, $_[0]->{end}, $_[0]->{strand})) }
sub coding_region_start { my ($s, $t) = @_; my $cs = $t->coding_region_start // return undef; $s->{start} > $cs ? $s->{start} : $cs }
sub coding_region_end   { my ($s, $t) = @_; my $ce = $t->coding_region_end   // return undef; $s->{end}   < $ce ? $s->{end}   : $ce }
sub is_coding { defined($_[0]->coding_region_start($_[1])) ? 1 : 0 }
package Bio::EnsEMBL::Translation;
sub new { bless {}, $_[0] }
for my $m (qw(start_Exon end_Exon start end seq)) {
  no strict 'refs'; *{$m} = sub { $_[0]->{$m} = $_[1] if defined $_[1]; $_[0]->{$m} };
}
sub length { length($_[0]->{seq} // '') }
package Bio::EnsEMBL::Transcript;
use List::Util qw(min max);
sub new { my ($c, %a) = @_; my $ex = $a{-EXONS}||[]; bless { exons=>$ex, slice=>($ex->[0] ? $ex->[0]->slice : undef) }, $c }
for my $m (qw(stable_id biotype slice analysis translation)) {
  no strict 'refs'; *{$m} = sub { $_[0]->{$m} = $_[1] if defined $_[1]; $_[0]->{$m} };
}
sub get_all_Exons { [@{$_[0]->{exons}}] } sub get_all_Introns { [] }
sub strand { $_[0]->{exons}[0]->strand } sub seq_region_name { $_[0]->{slice}->seq_region_name }
sub start { min(map { $_->start } @{$_[0]->{exons}}) } sub end { max(map { $_->end } @{$_[0]->{exons}}) }
sub seq_region_start { $_[0]->start } sub seq_region_end { $_[0]->end }
sub length { my $l = 0; $l += $_->length for @{$_[0]->{exons}}; $l }
sub seq { Bio::EnsEMBL::SeqObj->new(join('', map { $_->seq->seq } @{$_[0]->{exons}})) }
sub coding_region_start { my ($s) = @_; my $tl = $s->{translation} or return undef; $s->strand == 1 ? $tl->start_Exon->start + $tl->start - 1 : $tl->end_Exon->end - $tl->end + 1 }
sub coding_region_end   { my ($s) = @_; my $tl = $s->{translation} or return undef; $s->strand == 1 ? $tl->end_Exon->start + $tl->end - 1 : $tl->start_Exon->end - $tl->start + 1 }
sub get_all_CDS {
  my ($s) = @_; my ($cs, $ce) = ($s->coding_region_start, $s->coding_region_end); return [] unless defined $cs;
  [map { Bio::EnsEMBL::Exon->new(-START=>max($_->start,$cs), -END=>min($_->end,$ce), -STRAND=>$_->strand, -SLICE=>$_->slice) } @{$s->{exons}}]
}
sub translateable_seq { join('', map { $_->seq->seq } @{$_[0]->get_all_CDS}) }
sub get_all_five_prime_UTRs {
  my ($s) = @_; my ($cs, $ce) = ($s->coding_region_start, $s->coding_region_end); return [] unless defined $cs;
  my $e = $s->{exons}[0];
  return $s->strand == 1 && $e->start < $cs ? [Bio::EnsEMBL::Exon->new(-START=>$e->start, -END=>$cs-1, -STRAND=>1, -SLICE=>$e->slice)]
       : $s->strand == -1 && $e->end  > $ce ? [Bio::EnsEMBL::Exon->new(-START=>$ce+1, -END=>$e->end, -STRAND=>-1, -SLICE=>$e->slice)] : [];
}
sub get_all_three_prime_UTRs {
  my ($s) = @_; my ($cs, $ce) = ($s->coding_region_start, $s->coding_region_end); return [] unless defined $cs;
  my $e = $s->{exons}[-1];
  return $s->strand == 1 && $e->end > $ce   ? [Bio::EnsEMBL::Exon->new(-START=>$ce+1, -END=>$e->end, -STRAND=>1, -SLICE=>$e->slice)]
       : $s->strand == -1 && $e->start < $cs ? [Bio::EnsEMBL::Exon->new(-START=>$e->start, -END=>$cs-1, -STRAND=>-1, -SLICE=>$e->slice)] : [];
}
sub three_prime_utr { my $u = $_[0]->get_all_three_prime_UTRs; @$u ? Bio::EnsEMBL::SeqObj->new($u->[0]->seq->seq) : undef }
package Bio::EnsEMBL::Gene;
sub new { my ($c, %a) = @_; bless { transcripts=>[], %a }, $c }
sub add_Transcript { push @{$_[0]->{transcripts}}, $_[1] } sub get_all_Transcripts { [@{$_[0]->{transcripts}}] }
sub slice { $_[0]->{slice} = $_[1] if defined $_[1]; $_[0]->{slice} // $_[0]->{transcripts}[0]->slice }
for my $m (qw(stable_id biotype analysis canonical_transcript)) {
  no strict 'refs'; *{$m} = sub { $_[0]->{$m} = $_[1] if defined $_[1]; $_[0]->{$m} };
}
package Bio::EnsEMBL::Analysis::Tools::GeneBuildUtils::ExonUtils;
use Exporter 'import'; our @EXPORT_OK = qw(clone_Exon);
sub clone_Exon { my ($e) = @_; Bio::EnsEMBL::Exon->new(-START=>$e->start, -END=>$e->end, -STRAND=>$e->strand, -SLICE=>$e->slice) }
package Bio::EnsEMBL::Analysis::Tools::GeneBuildUtils::TranscriptUtils;
use Exporter 'import'; our @EXPORT_OK = qw(calculate_exon_phases clone_Transcript features_overlap);
sub calculate_exon_phases { 1 } sub features_overlap { $_[0]->start <= $_[1]->end && $_[0]->end >= $_[1]->start }
sub clone_Transcript { $_[0] }
package Bio::EnsEMBL::Analysis::Tools::GeneBuildUtils::TranslationUtils;
use Exporter 'import'; our @EXPORT_OK = qw(contains_internal_stops compute_translation);
sub contains_internal_stops { 0 }
sub compute_translation {
  my ($tr) = @_; my $seq = uc($tr->seq->seq); my ($bs, $be, $bl) = (0, 0, 0);
  for my $f (0..2) {
    for (my $i = $f; $i + 2 < length($seq); $i += 3) {
      next unless substr($seq, $i, 3) eq 'ATG';
      for (my $j = $i + 3; $j + 2 < length($seq); $j += 3) {
        if (substr($seq, $j, 3) =~ /^(?:TAA|TAG|TGA)$/) {
          if ($j + 3 - $i > $bl) { ($bs, $be, $bl) = ($i + 1, $j + 3, $j + 3 - $i); }
          $i = $j; last;
        }
      }
    }
  }
  return undef unless $bl;
  my $tl = Bio::EnsEMBL::Translation->new(); my $ex = $tr->get_all_Exons;
  $tl->start_Exon($ex->[0]); $tl->start($bs); $tl->end_Exon($ex->[-1]); $tl->end($be);
  $tl->seq('A' x ($bl / 3 - 1)); $tr->translation($tl); return $tl;
}
package Bio::EnsEMBL::Analysis::Tools::Algorithms::ClusterUtils;
use Exporter 'import'; our @EXPORT = qw(cluster_Genes_by_coding_exon_overlap);
sub new { bless { g => $_[1] }, $_[0] } sub get_Genes { $_[0]->{g} }
sub get_Genes_by_Type { my ($s, $t) = @_; my %ok = map { $_ => 1 } @$t; [grep { $ok{$_->biotype} } @{$s->{g}}] }
sub cluster_Genes_by_coding_exon_overlap { ([], [map { __PACKAGE__->new([$_]) } @{$_[0]}]) }
package Bio::EnsEMBL::Analysis::Runnable::GeneBuilder;
sub new { my ($c, %a) = @_; bless { g => $a{-genes}||[] }, $c } sub run { 1 } sub output { $_[0]->{g} }
1;
"""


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
        (tmp_dir / "MockEnsembl.pm").write_text(MOCK_ENSEMBL_PM, encoding="utf-8")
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
                f"-I{tmp_dir}",
                "-MMockEnsembl",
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


def test_unstranded_single_exon_recovers_both_strands() -> None:
    """Unstranded ('.') single-exon coding transcripts recover both '+' and '-' genes."""
    assert run_case(SCRIPT_PATH, unstranded=True) == {"+": 4, "-": 4}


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
