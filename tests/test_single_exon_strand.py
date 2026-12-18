#!/usr/bin/env python3
"""Regression test and before/after demonstration for single-exon minus-strand bugs
in select_best_transcripts.pl:

  1. Unstranded ('.' / '?') single-exon RNA-seq transcripts were coerced to '+' (1)
     before ORF calling, dropping or mis-orienting minus-strand single-exon coding genes.
  2. remove_five_prime_exons() and remove_three_prime_exons() inverted
     coding_region_start() / coding_region_end() on strand -1, truncating the CDS of
     minus-strand single-exon transcripts whenever UTRs were present.

Run as a standalone demonstration (compares `main` vs current working tree):
    python3 tests/test_single_exon_strand.py

Run with pytest:
    pytest tests/test_single_exon_strand.py

If Bio::EnsEMBL Perl modules are installed in your environment, pass
`--use-system-ensembl` to run directly against the real Ensembl Perl API instead of
the bundled lightweight Bio::EnsEMBL test shims.
"""

from __future__ import annotations

import argparse
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, Tuple

REPO_ROOT = Path(__file__).resolve().parent.parent
SCRIPT_REL = Path("src/perl/ensembl/tools/anno/support_scripts_perl/select_best_transcripts.pl")
SCRIPT_PATH = REPO_ROOT / SCRIPT_REL

# Minimal Bio::EnsEMBL Perl shims implementing exact Ensembl Core coordinate semantics
# (coding_region_start = lowest genomic coord, coding_region_end = highest genomic coord).
PERL_MOCK_MODULES: Dict[str, str] = {
    "Bio/EnsEMBL/Utils/Exception.pm": r"""
package Bio::EnsEMBL::Utils::Exception;
use strict; use warnings;
use Exporter 'import';
our @EXPORT_OK = qw(warning throw);
sub warning { my ($m) = @_; warn "WARNING: $m\n"; }
sub throw   { my ($m) = @_; die  "THROW: $m\n"; }
1;
""",
    "Bio/EnsEMBL/Variation/Utils/FastaSequence.pm": r"""
package Bio::EnsEMBL::Variation::Utils::FastaSequence;
use strict; use warnings;
use Exporter 'import';
our @EXPORT_OK = qw(setup_fasta get_fasta_seq);
our %SEQS;
sub setup_fasta {
  my (%args) = @_;
  my $file = $args{-FASTA} || $args{-fasta};
  open my $fh, '<', $file or die "Cannot open FASTA $file: $!";
  my $name = '';
  while (<$fh>) {
    chomp;
    if (/^>(\S+)/) { $name = $1; $SEQS{$name} = ''; }
    else { $SEQS{$name} .= uc($_); }
  }
  close $fh;
}
sub get_fasta_seq {
  my ($name, $start, $end, $strand) = @_;
  my $seq = substr($SEQS{$name}, $start - 1, $end - $start + 1);
  if (defined $strand && $strand == -1) {
    $seq = reverse $seq;
    $seq =~ tr/ACGTNacgtn/TGCANtgcan/;
  }
  return $seq;
}
1;
""",
    "Bio/EnsEMBL/Slice.pm": r"""
package Bio::EnsEMBL::Slice;
use strict; use warnings;
sub new {
  my ($class, %a) = @_;
  return bless {
    start => $a{-start} // 1,
    end => $a{-end} // 1,
    strand => $a{-strand} // 1,
    seq_region_name => $a{-seq_region_name} // 'chr1',
    seq_region_length => $a{-seq_region_length} // 1,
  }, $class;
}
sub seq_region_name   { $_[0]->{seq_region_name} }
sub seq_region_length { $_[0]->{seq_region_length} }
sub length            { $_[0]->{seq_region_length} }
sub name              { "toplevel:mock:$_[0]->{seq_region_name}:$_[0]->{start}:$_[0]->{end}:1" }
1;
""",
    "Bio/EnsEMBL/Analysis.pm": r"""
package Bio::EnsEMBL::Analysis;
use strict; use warnings;
sub new { my ($c, %a) = @_; bless \%a, $c; }
1;
""",
    "Bio/EnsEMBL/DBEntry.pm": "package Bio::EnsEMBL::DBEntry; 1;\n",
    "Bio/EnsEMBL/DBSQL/DBAdaptor.pm": "package Bio::EnsEMBL::DBSQL::DBAdaptor; 1;\n",
    "Bio/EnsEMBL/DnaDnaAlignFeature.pm": "package Bio::EnsEMBL::DnaDnaAlignFeature; 1;\n",
    "Bio/EnsEMBL/SeqObj.pm": r"""
package Bio::EnsEMBL::SeqObj;
use strict; use warnings;
sub new { my ($c, $s) = @_; bless { seq => $s }, $c; }
sub seq { $_[0]->{seq} }
1;
""",
    "Bio/EnsEMBL/Exon.pm": r"""
package Bio::EnsEMBL::Exon;
use strict; use warnings;
use Bio::EnsEMBL::SeqObj;
use Bio::EnsEMBL::Variation::Utils::FastaSequence qw(get_fasta_seq);
sub new {
  my ($class, %a) = @_;
  return bless {
    start     => $a{-START} // $a{-start},
    end       => $a{-END} // $a{-end},
    strand    => $a{-STRAND} // $a{-strand} // 1,
    slice     => $a{-SLICE} // $a{-slice},
    phase     => $a{-PHASE} // -1,
    end_phase => $a{-END_PHASE} // -1,
  }, $class;
}
sub start            { my ($s, $v) = @_; $s->{start} = $v if defined $v; return $s->{start}; }
sub end              { my ($s, $v) = @_; $s->{end} = $v if defined $v; return $s->{end}; }
sub seq_region_start { $_[0]->{start} }
sub seq_region_end   { $_[0]->{end} }
sub strand           { my ($s, $v) = @_; $s->{strand} = $v if defined $v; return $s->{strand}; }
sub slice            { my ($s, $v) = @_; $s->{slice} = $v if defined $v; return $s->{slice}; }
sub phase            { my ($s, $v) = @_; $s->{phase} = $v if defined $v; return $s->{phase}; }
sub end_phase        { my ($s, $v) = @_; $s->{end_phase} = $v if defined $v; return $s->{end_phase}; }
sub length           { $_[0]->{end} - $_[0]->{start} + 1 }
sub seq {
  my ($s) = @_;
  my $str = get_fasta_seq($s->{slice}->seq_region_name(), $s->{start}, $s->{end}, $s->{strand});
  return Bio::EnsEMBL::SeqObj->new($str);
}
sub coding_region_start {
  my ($self, $tr) = @_;
  my $tl = $tr->translation() or return undef;
  my $cs = $tr->coding_region_start();
  my $ce = $tr->coding_region_end();
  return undef if !defined $cs || $self->{end} < $cs || $self->{start} > $ce;
  return $self->{start} > $cs ? $self->{start} : $cs;
}
sub coding_region_end {
  my ($self, $tr) = @_;
  my $tl = $tr->translation() or return undef;
  my $cs = $tr->coding_region_start();
  my $ce = $tr->coding_region_end();
  return undef if !defined $ce || $self->{end} < $cs || $self->{start} > $ce;
  return $self->{end} < $ce ? $self->{end} : $ce;
}
sub is_coding {
  my ($self, $tr) = @_;
  return defined($self->coding_region_start($tr)) ? 1 : 0;
}
1;
""",
    "Bio/EnsEMBL/Translation.pm": r"""
package Bio::EnsEMBL::Translation;
use strict; use warnings;
sub new { my ($c, %a) = @_; bless \%a, $c; }
sub start_Exon { my ($s, $v) = @_; $s->{start_exon} = $v if defined $v; $s->{start_exon}; }
sub end_Exon   { my ($s, $v) = @_; $s->{end_exon}   = $v if defined $v; $s->{end_exon}; }
sub start      { my ($s, $v) = @_; $s->{start}      = $v if defined $v; $s->{start}; }
sub end        { my ($s, $v) = @_; $s->{end}        = $v if defined $v; $s->{end}; }
sub seq        { my ($s, $v) = @_; $s->{seq}        = $v if defined $v; $s->{seq} // ''; }
sub length     { length($_[0]->seq()) }
1;
""",
    "Bio/EnsEMBL/Transcript.pm": r"""
package Bio::EnsEMBL::Transcript;
use strict; use warnings;
use List::Util qw(min max);
use Bio::EnsEMBL::Exon;
use Bio::EnsEMBL::SeqObj;
sub new {
  my ($class, %a) = @_;
  my $exons = $a{-EXONS} || $a{-exons} || [];
  return bless {
    exons => $exons,
    strand => @$exons ? $exons->[0]->strand() : 1,
    slice => @$exons ? $exons->[0]->slice() : undef,
    biotype => 'not_set',
  }, $class;
}
sub get_all_Exons { [ @{$_[0]->{exons}} ] }
sub get_all_Introns { [] }
sub stable_id   { my ($s, $v) = @_; $s->{stable_id} = $v if defined $v; $s->{stable_id}; }
sub biotype     { my ($s, $v) = @_; $s->{biotype}   = $v if defined $v; $s->{biotype}; }
sub slice       { my ($s, $v) = @_; $s->{slice}     = $v if defined $v; $s->{slice}; }
sub analysis    { my ($s, $v) = @_; $s->{analysis}  = $v if defined $v; $s->{analysis}; }
sub translation { my ($s, $v) = @_; $s->{translation} = $v if defined $v; $s->{translation}; }
sub strand      { my ($s, $v) = @_; $s->{strand} = $v if defined $v; $s->{exons}->[0]->strand(); }
sub seq_region_name { $_[0]->{slice}->seq_region_name() }
sub start       { my ($s, $v) = @_; return min(map { $_->start } @{$s->{exons}}); }
sub end         { my ($s, $v) = @_; return max(map { $_->end   } @{$s->{exons}}); }
sub seq_region_start { $_[0]->start() }
sub seq_region_end   { $_[0]->end() }
sub length { my $l = 0; $l += $_->length() for @{$_[0]->{exons}}; return $l; }
sub seq {
  my ($s) = @_;
  my $str = join('', map { $_->seq->seq() } @{$s->{exons}});
  return Bio::EnsEMBL::SeqObj->new($str);
}
sub coding_region_start {
  my ($s) = @_;
  my $tl = $s->{translation} or return undef;
  if ($s->strand() == 1) {
    return $tl->start_Exon->start() + $tl->start() - 1;
  } else {
    return $tl->end_Exon->end() - $tl->end() + 1;
  }
}
sub coding_region_end {
  my ($s) = @_;
  my $tl = $s->{translation} or return undef;
  if ($s->strand() == 1) {
    return $tl->end_Exon->start() + $tl->end() - 1;
  } else {
    return $tl->start_Exon->end() - $tl->start() + 1;
  }
}
sub get_all_CDS {
  my ($s) = @_;
  my $tl = $s->{translation} or return [];
  my $cs = $s->coding_region_start();
  my $ce = $s->coding_region_end();
  my @cds;
  for my $e (@{$s->{exons}}) {
    next if $e->end < $cs || $e->start > $ce;
    push @cds, Bio::EnsEMBL::Exon->new(
      -START => max($e->start, $cs),
      -END => min($e->end, $ce),
      -STRAND => $e->strand,
      -SLICE => $e->slice,
    );
  }
  return \@cds;
}
sub translateable_seq {
  my ($s) = @_;
  my $cds = $s->get_all_CDS();
  return '' unless @$cds;
  return join('', map { $_->seq->seq() } @$cds);
}
sub get_all_five_prime_UTRs {
  my ($s) = @_;
  my $tl = $s->{translation} or return [];
  my $cs = $s->coding_region_start();
  my $ce = $s->coding_region_end();
  my @u;
  for my $e (@{$s->{exons}}) {
    if ($s->strand == 1 && $e->start < $cs) {
      push @u, Bio::EnsEMBL::Exon->new(-START => $e->start, -END => min($e->end, $cs - 1), -STRAND => 1, -SLICE => $e->slice);
    } elsif ($s->strand == -1 && $e->end > $ce) {
      push @u, Bio::EnsEMBL::Exon->new(-START => max($e->start, $ce + 1), -END => $e->end, -STRAND => -1, -SLICE => $e->slice);
    }
  }
  return \@u;
}
sub get_all_three_prime_UTRs {
  my ($s) = @_;
  my $tl = $s->{translation} or return [];
  my $cs = $s->coding_region_start();
  my $ce = $s->coding_region_end();
  my @u;
  for my $e (@{$s->{exons}}) {
    if ($s->strand == 1 && $e->end > $ce) {
      push @u, Bio::EnsEMBL::Exon->new(-START => max($e->start, $ce + 1), -END => $e->end, -STRAND => 1, -SLICE => $e->slice);
    } elsif ($s->strand == -1 && $e->start < $cs) {
      push @u, Bio::EnsEMBL::Exon->new(-START => $e->start, -END => min($e->end, $cs - 1), -STRAND => -1, -SLICE => $e->slice);
    }
  }
  return \@u;
}
sub three_prime_utr {
  my ($s) = @_;
  my $u = $s->get_all_three_prime_UTRs();
  return undef unless @$u;
  return Bio::EnsEMBL::SeqObj->new(join('', map { $_->seq->seq() } @$u));
}
1;
""",
    "Bio/EnsEMBL/Gene.pm": r"""
package Bio::EnsEMBL::Gene;
use strict; use warnings;
use List::Util qw(min max);
use Bio::EnsEMBL::Slice;
sub new {
  my ($c, %a) = @_;
  bless { transcripts => [], biotype => 'not_set', %a }, $c;
}
sub add_Transcript { my ($s, $t) = @_; push @{$s->{transcripts}}, $t; }
sub get_all_Transcripts { [ @{$_[0]->{transcripts}} ] }
sub stable_id { my ($s, $v) = @_; $s->{stable_id} = $v if defined $v; $s->{stable_id}; }
sub biotype   { my ($s, $v) = @_; $s->{biotype}   = $v if defined $v; $s->{biotype}; }
sub slice     { my ($s, $v) = @_; $s->{slice}     = $v if defined $v; $s->{slice} // $s->{transcripts}[0]->slice(); }
sub analysis  { my ($s, $v) = @_; $s->{analysis}  = $v if defined $v; $s->{analysis}; }
sub canonical_transcript { my ($s, $v) = @_; $s->{canonical} = $v if defined $v; $s->{canonical}; }
sub strand    { $_[0]->{transcripts}[0]->strand() }
sub start     { min(map { $_->start } @{$_[0]->{transcripts}}) }
sub end       { max(map { $_->end   } @{$_[0]->{transcripts}}) }
1;
""",
    "Bio/EnsEMBL/Analysis/Tools/GeneBuildUtils/GeneUtils.pm": (
        "package Bio::EnsEMBL::Analysis::Tools::GeneBuildUtils::GeneUtils; 1;\n"
    ),
    "Bio/EnsEMBL/Analysis/Tools/GeneBuildUtils/ExonUtils.pm": r"""
package Bio::EnsEMBL::Analysis::Tools::GeneBuildUtils::ExonUtils;
use strict; use warnings;
use Exporter 'import';
use Bio::EnsEMBL::Exon;
our @EXPORT_OK = qw(clone_Exon);
sub clone_Exon {
  my ($e) = @_;
  return Bio::EnsEMBL::Exon->new(
    -START => $e->start, -END => $e->end, -STRAND => $e->strand,
    -SLICE => $e->slice, -PHASE => $e->phase, -END_PHASE => $e->end_phase,
  );
}
1;
""",
    "Bio/EnsEMBL/Analysis/Tools/GeneBuildUtils/TranscriptUtils.pm": r"""
package Bio::EnsEMBL::Analysis::Tools::GeneBuildUtils::TranscriptUtils;
use strict; use warnings;
use Exporter 'import';
use Bio::EnsEMBL::Transcript;
use Bio::EnsEMBL::Analysis::Tools::GeneBuildUtils::ExonUtils qw(clone_Exon);
our @EXPORT_OK = qw(calculate_exon_phases clone_Transcript features_overlap);
sub calculate_exon_phases { 1; }
sub features_overlap {
  my ($a, $b) = @_;
  return ($a->start <= $b->end && $a->end >= $b->start) ? 1 : 0;
}
sub clone_Transcript {
  my ($t) = @_;
  my @ex = map { clone_Exon($_) } @{$t->get_all_Exons()};
  my $nt = Bio::EnsEMBL::Transcript->new(-EXONS => \@ex);
  $nt->stable_id($t->stable_id); $nt->biotype($t->biotype); $nt->slice($t->slice);
  $nt->{'_unstranded'} = $t->{'_unstranded'};
  return $nt;
}
1;
""",
    "Bio/EnsEMBL/Analysis/Tools/GeneBuildUtils/TranslationUtils.pm": r"""
package Bio::EnsEMBL::Analysis::Tools::GeneBuildUtils::TranslationUtils;
use strict; use warnings;
use Exporter 'import';
use Bio::EnsEMBL::Translation;
our @EXPORT_OK = qw(contains_internal_stops compute_translation);
my %CODON = (
  TTT=>'F',TTC=>'F',TTA=>'L',TTG=>'L',CTT=>'L',CTC=>'L',CTA=>'L',CTG=>'L',
  ATT=>'I',ATC=>'I',ATA=>'I',ATG=>'M',GTT=>'V',GTC=>'V',GTA=>'V',GTG=>'V',
  TCT=>'S',TCC=>'S',TCA=>'S',TCG=>'S',CCT=>'P',CCC=>'P',CCA=>'P',CCG=>'P',
  ACT=>'T',ACC=>'T',ACA=>'T',ACG=>'T',GCT=>'A',GCC=>'A',GCA=>'A',GCG=>'A',
  TAT=>'Y',TAC=>'Y',TAA=>'*',TAG=>'*',CAT=>'H',CAC=>'H',CAA=>'Q',CAG=>'Q',
  AAT=>'N',AAC=>'N',AAA=>'K',AAG=>'K',GAT=>'D',GAC=>'D',GAA=>'E',GAG=>'E',
  TGT=>'C',TGC=>'C',TGA=>'*',TGG=>'W',CGT=>'R',CGC=>'R',CGA=>'R',CGG=>'R',
  AGT=>'S',AGC=>'S',AGA=>'R',AGG=>'R',GGT=>'G',GGC=>'G',GGA=>'G',GGG=>'G',
);
sub contains_internal_stops { 0 }
sub compute_translation {
  my ($tr) = @_;
  my $seq = uc($tr->seq->seq());
  my ($best_s, $best_e, $best_len, $best_pep) = (0, 0, 0, '');
  for my $frame (0..2) {
    my $i = $frame;
    while ($i + 2 < length($seq)) {
      my $c = substr($seq, $i, 3);
      if ($c eq 'ATG') {
        my $j = $i;
        my $pep = '';
        while ($j + 2 < length($seq)) {
          my $cc = substr($seq, $j, 3);
          my $aa = $CODON{$cc} // 'X';
          if ($aa eq '*') {
            my $len = ($j + 3) - $i;
            if ($len > $best_len) {
              $best_s = $i + 1; $best_e = $j + 3; $best_len = $len; $best_pep = $pep;
            }
            $i = $j;
            last;
          }
          $pep .= $aa;
          $j += 3;
        }
      }
      $i += 3;
    }
  }
  return undef unless $best_len > 0;
  my $exons = $tr->get_all_Exons();
  my $tl = Bio::EnsEMBL::Translation->new();
  $tl->start_Exon($exons->[0]);
  $tl->start($best_s);
  $tl->end_Exon($exons->[-1]);
  $tl->end($best_e);
  $tl->seq($best_pep);
  $tr->translation($tl);
  return $tl;
}
1;
""",
    "Bio/EnsEMBL/Analysis/Tools/Algorithms/ClusterUtils.pm": r"""
package Bio::EnsEMBL::Analysis::Tools::Algorithms::ClusterUtils;
use strict; use warnings;
use Exporter 'import';
our @EXPORT = qw(cluster_Genes_by_coding_exon_overlap);
{
  package Bio::EnsEMBL::Analysis::Tools::Algorithms::MockCluster;
  sub new { my ($c, $genes) = @_; bless { genes => $genes }, $c; }
  sub get_Genes { $_[0]->{genes} }
  sub get_Genes_by_Type {
    my ($s, $types) = @_;
    my %ok = map { $_ => 1 } @$types;
    return [ grep { $ok{$_->biotype} } @{$s->{genes}} ];
  }
}
sub cluster_Genes_by_coding_exon_overlap {
  my ($genes, $types_hash) = @_;
  my @unclustered = map { Bio::EnsEMBL::Analysis::Tools::Algorithms::MockCluster->new([$_]) } @$genes;
  return ([], \@unclustered);
}
1;
""",
    "Bio/EnsEMBL/Analysis/Runnable/GeneBuilder.pm": r"""
package Bio::EnsEMBL::Analysis::Runnable::GeneBuilder;
use strict; use warnings;
sub new { my ($c, %a) = @_; bless { genes => $a{-genes} || [] }, $c; }
sub run { 1; }
sub output { $_[0]->{genes} }
1;
""",
}


def revcomp(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def make_sense_orf(num_codons: int = 298) -> str:
    """Create a clean sense-strand ORF (ATG + sense codons + TAA) whose reverse
    complement is rich in stop codons (TTA -> TAA on reverse strand)."""
    # TTA encodes Leu on sense strand and its revcomp is TAA (STOP) on antisense!
    body = ("GCT" "TTA" "GAA" "TTA" "CTG" "TTA") * ((num_codons // 6) + 1)
    body = body[: num_codons * 3]
    return "ATG" + body + "TAA"


def make_utr(length: int) -> str:
    """Create a UTR sequence containing stop codons in all 6 frames (no spurious ORFs)."""
    unit = "TAATAGTGATTACTATCA"
    return (unit * ((length // len(unit)) + 1))[:length]


def build_synthetic_dataset(work_dir: Path, unstranded: bool) -> Tuple[Path, Path, str]:
    """Build a synthetic chromosome with 10 '+'-strand and 10 '-'-strand single-exon
    coding genes (each with 400 bp 5' UTR, 900 bp CDS, 500 bp 3' UTR)."""
    spacer = "A" * 500
    seq_parts: List[str] = [spacer]
    gtf_lines: List[str] = []
    pos = len(spacer) + 1
    orf_seq = make_sense_orf(298)  # 3 + 298*3 + 3 = 900 bp
    assert len(orf_seq) == 900

    for idx in range(1, 21):
        true_strand = "+" if idx <= 10 else "-"
        utr5 = make_utr(400)
        utr3 = make_utr(500)
        tx_sense = utr5 + orf_seq + utr3  # 1,800 bp
        genomic_tx = tx_sense if true_strand == "+" else revcomp(tx_sense)

        tx_start = pos
        tx_end = pos + len(genomic_tx) - 1
        gtf_strand = "." if unstranded else true_strand
        tid = f"tx_{true_strand}_{idx}"
        gid = f"gene_{true_strand}_{idx}"

        gtf_lines.append(
            f"chr1\tStringTie\ttranscript\t{tx_start}\t{tx_end}\t.\t{gtf_strand}\t.\t"
            f'gene_id "{gid}"; transcript_id "{tid}";\n'
        )
        gtf_lines.append(
            f"chr1\tStringTie\texon\t{tx_start}\t{tx_end}\t.\t{gtf_strand}\t.\t"
            f'gene_id "{gid}"; transcript_id "{tid}"; exon_number "1";\n'
        )
        seq_parts.append(genomic_tx)
        seq_parts.append(spacer)
        pos = tx_end + len(spacer) + 1

    full_seq = "".join(seq_parts)
    fasta_path = work_dir / "genome.fa"
    gtf_path = work_dir / "input.gtf"
    fasta_path.write_text(f">chr1\n{full_seq}\n", encoding="utf-8")
    gtf_path.write_text("".join(gtf_lines), encoding="utf-8")
    return fasta_path, gtf_path, f"chr1.rs1.re{len(full_seq)}"


def write_perl_mocks(mock_dir: Path) -> None:
    """Write lightweight Bio::EnsEMBL Perl mock modules into mock_dir."""
    for rel, code in PERL_MOCK_MODULES.items():
        target = mock_dir / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(code.lstrip("\n"), encoding="utf-8")


def longest_sense_orf_aa(cdna: str) -> int:
    """Compute longest complete ATG..stop ORF (in aa) on the sense strand of a cDNA,
    mirroring finalise_geneset.pl's compute_translation() when translation_coords is absent."""
    seq = cdna.upper()
    best_aa = 0
    stops = {"TAA", "TAG", "TGA"}
    for frame in range(3):
        i = frame
        while i + 3 <= len(seq):
            if seq[i : i + 3] != "ATG":
                i += 3
                continue
            j = i + 3
            while j + 3 <= len(seq) and seq[j : j + 3] not in stops:
                j += 3
            if j + 3 <= len(seq):
                best_aa = max(best_aa, (j - i) // 3)
                i = j
            i += 3
    return best_aa


def run_selector(
    script_path: Path,
    fasta_path: Path,
    input_gtf: Path,
    output_gtf: Path,
    region_details: str,
    *,
    perl_inc: Path | None = None,
) -> Dict[str, List[int]]:
    """Run select_best_transcripts.pl and return peptide lengths grouped by output strand."""
    cmd = ["perl"]
    if perl_inc is not None:
        cmd.extend(["-I", str(perl_inc)])
    cmd.extend(
        [
            str(script_path),
            "-genome_file",
            str(fasta_path),
            "-region_details",
            region_details,
            "-input_gtf_file",
            str(input_gtf),
            "-output_gtf_file",
            str(output_gtf),
            "-final_biotype",
            "transcriptomic",
            "-cds_search",
        ]
    )
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"select_best_transcripts.pl failed:\n{proc.stderr}\n{proc.stdout}")

    def read_fasta(path: Path) -> Dict[str, str]:
        seqs: Dict[str, List[str]] = {}
        if not path.exists():
            return {}
        cur_id = None
        for line in path.read_text(encoding="utf-8").splitlines():
            if line.startswith(">"):
                cur_id = line[1:].strip()
                seqs[cur_id] = []
            elif cur_id is not None:
                seqs[cur_id].append(line.strip())
        return {k: "".join(v) for k, v in seqs.items()}

    prot_seqs = read_fasta(Path(f"{output_gtf}.prot"))
    cdna_seqs = read_fasta(Path(f"{output_gtf}.cdna"))

    # Count transcripts per strand that retain a valid >= 100 aa single-exon peptide.
    # If .prot is absent (as on main after UTR trimming drops translation), fall back to
    # longest sense-strand ORF in .cdna, matching finalise_geneset.pl's recomputation.
    by_strand: Dict[str, List[int]] = {"+": [], "-": []}
    for line in output_gtf.read_text(encoding="utf-8").splitlines():
        cols = line.split("\t")
        if len(cols) != 9 or cols[2] != "transcript":
            continue
        strand = cols[6]
        m = re.search(r'transcript_id "([^"]+)"', cols[8])
        if not m:
            continue
        tid = m.group(1)
        if tid in prot_seqs:
            pep_len = len(prot_seqs[tid])
        elif tid in cdna_seqs:
            pep_len = longest_sense_orf_aa(cdna_seqs[tid])
        else:
            pep_len = 0
        if strand in by_strand:
            by_strand[strand].append(pep_len)
    return by_strand


def evaluate_script(script_path: Path, use_system_ensembl: bool = False) -> Dict[str, Dict[str, List[int]]]:
    """Run both single-exon scenarios against script_path and return per-strand ORF lengths."""
    results: Dict[str, Dict[str, List[int]]] = {}
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        perl_inc = None
        if not use_system_ensembl:
            perl_inc = tmp_path / "perl_mocks"
            write_perl_mocks(perl_inc)

        for label, unstranded in (("unstranded_dot", True), ("explicit_strand_utr", False)):
            sub = tmp_path / label
            sub.mkdir()
            fasta, in_gtf, region = build_synthetic_dataset(sub, unstranded=unstranded)
            out_gtf = sub / "output.gtf"
            results[label] = run_selector(script_path, fasta, in_gtf, out_gtf, region, perl_inc=perl_inc)
    return results


def test_unstranded_single_exon_recovers_both_strands() -> None:
    """Unstranded ('.') single-exon coding transcripts recover both '+' and '-' ORFs."""
    res = evaluate_script(SCRIPT_PATH)["unstranded_dot"]
    valid_plus = [p for p in res["+"] if p >= 100]
    valid_minus = [p for p in res["-"] if p >= 100]
    assert len(valid_plus) == 10, f"Expected 10 valid '+' single-exon ORFs, got {res['+']}"
    assert len(valid_minus) == 10, f"Expected 10 valid '-' single-exon ORFs, got {res['-']}"
    assert all(p == 299 for p in valid_plus + valid_minus)


def test_explicit_minus_strand_single_exon_preserves_cds_during_utr_trimming() -> None:
    """Explicit '-' single-exon coding transcripts retain full CDS after UTR trimming."""
    res = evaluate_script(SCRIPT_PATH)["explicit_strand_utr"]
    valid_plus = [p for p in res["+"] if p >= 100]
    valid_minus = [p for p in res["-"] if p >= 100]
    assert len(valid_plus) == 10, f"Expected 10 valid '+' single-exon ORFs, got {res['+']}"
    assert len(valid_minus) == 10, f"Expected 10 valid '-' single-exon ORFs, got {res['-']}"
    assert all(p == 299 for p in valid_plus + valid_minus)


def main() -> None:
    """CLI entry point for side-by-side baseline vs fixed demonstration."""
    parser = argparse.ArgumentParser(description="Demonstrate single-exon minus-strand fix.")
    parser.add_argument(
        "--use-system-ensembl",
        action="store_true",
        help="Use installed Bio::EnsEMBL modules instead of bundled mock modules.",
    )
    parser.add_argument(
        "--baseline-ref",
        default="main",
        help="Git ref to compare against (default: main).",
    )
    args = parser.parse_args()

    with tempfile.TemporaryDirectory() as tmp:
        baseline_script = Path(tmp) / "select_best_transcripts.baseline.pl"
        baseline_src = subprocess.check_output(
            ["git", "show", f"{args.baseline_ref}:{SCRIPT_REL}"],
            cwd=REPO_ROOT,
            text=True,
        )
        baseline_script.write_text(baseline_src, encoding="utf-8")

        before = evaluate_script(baseline_script, use_system_ensembl=args.use_system_ensembl)
        after = evaluate_script(SCRIPT_PATH, use_system_ensembl=args.use_system_ensembl)

    print("Single-exon coding gene recovery (10 true '+' and 10 true '-' input genes, >=100 aa CDS):")
    print(f"{'Scenario':<24} | {'Version':<10} | {'+ valid':>7} | {'- valid':>7} | {'- / + ratio':>11}")
    print("-" * 72)
    for scenario in ("unstranded_dot", "explicit_strand_utr"):
        for version, data in ((args.baseline_ref, before[scenario]), ("fixed", after[scenario])):
            n_plus = sum(1 for p in data["+"] if p >= 100)
            n_minus = sum(1 for p in data["-"] if p >= 100)
            ratio = f"{n_minus / n_plus:.2f}" if n_plus else "N/A"
            print(f"{scenario:<24} | {version:<10} | {n_plus:>7} | {n_minus:>7} | {ratio:>11}")


if __name__ == "__main__":
    main()
