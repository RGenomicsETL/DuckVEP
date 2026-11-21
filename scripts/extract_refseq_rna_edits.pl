#!/usr/bin/env perl
# Extract the _rna_edit attributes of every transcript in an unpacked VEP RefSeq
# cache into one tab-separated table:
#
#   seq_region_name  cache region directory (an Ensembl seq_region name)
#   stable_id        transcript identifier as cached (the RefSeq accession)
#   bam_edit_status  VEP _bam_edit_status: ok, failed, or empty when unset
#   rna_edit         one _rna_edit value, "cdna_start cdna_end sequence"
#
# One row per distinct (seq_region_name, stable_id, rna_edit); transcripts
# without edits are absent. Rows are sorted bytewise, so the output is a pure
# function of the cache. An accession is keyed by its region because the copy on
# an alternative haplotype or patch can carry different edits.
#
# usage: extract_refseq_rna_edits.pl CACHE_ASSEMBLY_DIR OUT.tsv [JOBS]
#   CACHE_ASSEMBLY_DIR  e.g. .../homo_sapiens_refseq/116_GRCh38
#   JOBS                parallel workers, default 4
# Requires Storable compatible with the cache (the perl of a VEP install).
use strict;
use warnings;
use File::Find qw(find);
use File::Temp qw(tempdir);
use Storable qw(fd_retrieve);

@ARGV == 2 || @ARGV == 3
  or die "usage: extract_refseq_rna_edits.pl CACHE_ASSEMBLY_DIR OUT.tsv [JOBS]\n";
my ($cache_dir, $out, $jobs) = @ARGV;
$jobs //= 4;
-f "$cache_dir/info.txt" or die "$cache_dir/info.txt not found\n";
$jobs =~ /^[1-9][0-9]*$/ or die "JOBS must be a positive integer\n";
!-e $out or die "$out exists\n";

my @files;
find(sub {
  push @files, $File::Find::name
    if -f $_ && /^\d+-\d+\.gz$/;
}, $cache_dir);
@files = sort @files;
@files or die "no transcript cache files under $cache_dir\n";

my $tmp = tempdir(CLEANUP => 1);
my @pids;
for my $job (0 .. $jobs - 1) {
  my $pid = fork() // die "fork: $!\n";
  if ($pid == 0) {
    open(my $part, '>', "$tmp/$job.tsv") or die "$tmp/$job.tsv: $!\n";
    for (my $i = $job; $i < @files; $i += $jobs) {
      my $file = $files[$i];
      open(my $fh, '-|', 'gzip', '-dc', $file) or die "$file: $!\n";
      my $cache = fd_retrieve($fh);
      close($fh) or die "gzip -dc $file failed\n";
      for my $region (keys %$cache) {
        for my $tr (@{$cache->{$region}}) {
          for my $attribute (@{$tr->{attributes} || []}) {
            next unless $attribute->{code} eq '_rna_edit';
            print $part join("\t", $region, $tr->{stable_id},
              $tr->{_bam_edit_status} // '', $attribute->{value}), "\n";
          }
        }
      }
    }
    close($part) or die "$tmp/$job.tsv: $!\n";
    exit 0;
  }
  push @pids, $pid;
}
for my $pid (@pids) {
  waitpid($pid, 0);
  $? == 0 or die "worker $pid failed\n";
}

my %rows;
for my $job (0 .. $jobs - 1) {
  open(my $part, '<', "$tmp/$job.tsv") or die "$tmp/$job.tsv: $!\n";
  while (my $line = <$part>) { $rows{$line} = 1; }
  close($part);
}
open(my $fh, '>', $out) or die "$out: $!\n";
print $fh join("\t", qw(seq_region_name stable_id bam_edit_status rna_edit)), "\n";
print $fh sort keys %rows;
close($fh) or die "$out: $!\n";
printf STDERR "%d files, %d edits\n", scalar(@files), scalar(keys %rows);
