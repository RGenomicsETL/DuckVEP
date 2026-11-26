#!/usr/bin/env perl
# Writes the VEP cache fixtures of test/sql/duckvep_vep_cache.test:
#   good/1_TEST            a two-region Storable cache in the shape VEP 116 writes
#   bad_*/1_TEST           one malformed region file each
# Run from the repository root with a perl that has Storable (the VEP perl):
#   perl test/data/vep_cache/make_fixture.pl test/data/vep_cache
use strict;
use warnings;
use Storable qw(nfreeze freeze);

# nstore_fd, as VEP writes region files: the file magic before the frozen image.
sub image { return "pst0" . nfreeze($_[0]) }
use File::Path qw(make_path remove_tree);

$Storable::canonical = 1;   # sorted hash keys: the fixture bytes do not depend on the perl run

my $root = shift or die "usage: make_fixture.pl OUT_DIR\n";

sub write_gz {
    my ($path, $bytes) = @_;
    (my $dir = $path) =~ s{/[^/]+$}{};
    make_path($dir);
    open my $gz, "| gzip -n -c > '$path'" or die "gzip: $!";
    binmode $gz;
    print {$gz} $bytes;
    close $gz or die "gzip $path failed";
}

sub write_text {
    my ($path, $text) = @_;
    (my $dir = $path) =~ s{/[^/]+$}{};
    make_path($dir);
    open my $fh, '>', $path or die "$path: $!";
    print {$fh} $text;
    close $fh;
}

sub coord_system {
    my ($name, $rank) = @_;
    return bless { name => $name, version => 'TEST', rank => $rank }, 'Bio::EnsEMBL::CoordSystem';
}

sub slice {
    my ($name, $length, $cs, $circular) = @_;
    return bless { seq_region_name => $name, seq_region_length => $length, coord_system => $cs,
                   circular => $circular, start => 1, end => $length, strand => 1 }, 'Bio::EnsEMBL::Slice';
}

sub exon {
    my ($id, $start, $end, $strand, $phase, $end_phase, $slice) = @_;
    return bless { stable_id => $id, start => $start, end => $end, strand => $strand,
                   phase => $phase, end_phase => $end_phase, slice => $slice }, 'Bio::EnsEMBL::Exon';
}

sub pair {
    my ($cs, $ce, $gs, $ge, $ori) = @_;
    return bless { from => bless({ start => $cs, end => $ce, id => 'cdna' }, 'Bio::EnsEMBL::Mapper::Unit'),
                   to => bless({ start => $gs, end => $ge, id => 'genome' }, 'Bio::EnsEMBL::Mapper::Unit'),
                   ori => $ori }, 'Bio::EnsEMBL::Mapper::Pair';
}

sub attribute {
    my ($code, $value) = @_;
    return bless { code => $code, value => $value, name => $code }, 'Bio::EnsEMBL::Attribute';
}

# A two-exon coding transcript on the plus strand: exons 101-130 and 201-230,
# CDS 111-130 + 201-220 (40 bases), 5' UTR 10, 3' UTR 10.
sub coding_transcript {
    my (%a) = @_;
    my $slice = $a{slice};
    my @exons = (exon("$a{id}.e1", 101, 130, 1, -1, 0, $slice), exon("$a{id}.e2", 201, 230, 1, 0, -1, $slice));
    my $translation = bless { dbID => $a{dbid} + 1000, stable_id => "$a{id}.p", version => 1,
                              start => 11, end => 20, start_exon => $exons[0], end_exon => $exons[1] },
                            'Bio::EnsEMBL::Translation';
    my $spliced = 'A' x 60;
    return bless {
        dbID => $a{dbid}, stable_id => $a{id}, version => 2, start => 101, end => 230, strand => 1,
        biotype => 'protein_coding', source => $a{source} // 'test', slice => $slice,
        is_canonical => 1, _gene_stable_id => $a{gene}, _gene_version => 3, _gene_symbol => "SYM$a{dbid}",
        _gene => bless({ stable_id => $a{gene} }, 'Bio::EnsEMBL::Gene'),
        ($a{source_cache} ? (_source_cache => $a{source_cache}) : ()),
        ($a{xref} ? (display_xref => bless({ display_id => $a{xref} }, 'Bio::EnsEMBL::DBEntry')) : ()),
        _trans_exon_array => \@exons, translation => $translation,
        cdna_coding_start => 11, cdna_coding_end => 50,
        attributes => [attribute('gencode_basic', 'GENCODE basic'), @{ $a{attributes} // [] }],
        _variation_effect_feature_cache => {
            spliced_seq => $spliced, translateable_seq => 'ATG' . ('GCA' x 11) . 'TAA' . 'G',
            peptide => 'M' . ('A' x 11), codon_table => $a{codon_table} // 1,
            seq_edits => $a{seq_edits} // [],
            mapper => bless({ exon_coord_mapper => bless({
                _pair_cdna => { CDNA => [pair(1, 30, 101, 130, 1), pair(31, 60, 201, 230, 1)] } },
                'Bio::EnsEMBL::Mapper') }, 'Bio::EnsEMBL::TranscriptMapper'),
            sorted_exons => [@exons],
        },
    }, 'Bio::EnsEMBL::Transcript';
}

sub noncoding_transcript {
    my (%a) = @_;
    my $slice = $a{slice};
    my @exons = (exon("$a{id}.e1", $a{start}, $a{end}, -1, -1, -1, $slice));
    return bless {
        dbID => $a{dbid}, stable_id => $a{id}, version => 1, start => $a{start}, end => $a{end}, strand => -1,
        biotype => 'lncRNA', source => 'test', slice => $slice, _gene_stable_id => $a{gene},
        ($a{xref} ? (display_xref => bless({ display_id => $a{xref} }, 'Bio::EnsEMBL::DBEntry')) : ()),
        _trans_exon_array => \@exons, attributes => [],
        _variation_effect_feature_cache => {
            spliced_seq => 'C' x ($a{end} - $a{start} + 1), codon_table => $a{codon_table} // 1,
            mapper => bless({ exon_coord_mapper => bless({
                _pair_cdna => { CDNA => [pair(1, $a{end} - $a{start} + 1, $a{start}, $a{end}, -1)] } },
                'Bio::EnsEMBL::Mapper') }, 'Bio::EnsEMBL::TranscriptMapper'),
        },
    }, 'Bio::EnsEMBL::Transcript';
}

remove_tree(glob("$root/good"), glob("$root/bad_*"));

my $chromosome = coord_system('chromosome', 1);
my $s1 = slice('1', 2_000_000, $chromosome, 0);
my $mt = slice('MT', 16_569, $chromosome, 1);

my $nm = coding_transcript(dbid => 1, id => 'NM_000001.1', gene => 'G1', slice => $s1, source_cache => 'RefSeq',
                           attributes => [attribute('_rna_edit', '15 15 G')],
                           seq_edits => [bless({ code => '_selenocysteine', start => 5, end => 5, alt_seq => 'U' },
                                               'Bio::EnsEMBL::SeqEdit')]);
my $enst = coding_transcript(dbid => 2, id => 'ENST00000000002', gene => 'ENSG2', slice => $s1,
                             source_cache => 'Ensembl');
my $xref = noncoding_transcript(dbid => 3, id => '12345', gene => 'G3', start => 999_901, end => 1_000_100,
                                slice => $s1, xref => 'NR_000003.1');
my $plain = noncoding_transcript(dbid => 4, id => 'ENST00000000004', gene => 'ENSG4', start => 1_500_000,
                                 end => 1_500_100, slice => $s1);
my $nostable = noncoding_transcript(dbid => 5, id => '', gene => 'G5', start => 300, end => 400, slice => $s1);
my $mt_symbol = noncoding_transcript(dbid => 6, id => 'rna-ND1', gene => 'ND1', start => 3307, end => 4262,
                                     slice => $mt, codon_table => 2);
my $mt_lower = noncoding_transcript(dbid => 7, id => 'trnL', gene => 'TL', start => 3230, end => 3304,
                                    slice => $mt, codon_table => 2);
my $mt_digits = noncoding_transcript(dbid => 8, id => '4535', gene => 'G8', start => 4000, end => 4100,
                                     slice => $mt, codon_table => 2);

my $good = "$root/good/1_TEST";
write_text("$good/info.txt", "species\ttest\nassembly\tTEST\nserialiser_type\tstorable\n");
# The transcript that crosses 1,000,000 is stored in both windows, as VEP does.
write_gz("$good/1/1-1000000.gz", image({ '1' => [$nm, $enst, $nostable, $xref] }));
write_gz("$good/1/1000001-2000000.gz", image({ '1' => [$xref, $plain] }));
write_gz("$good/MT/1-1000000.gz", image({ 'MT' => [$mt_symbol, $mt_lower, $mt_digits] }));
write_text("$good/1/all_vars.txt", "not a region file\n");

my $image = image({ '1' => [$plain] });
my $header = substr($image, 0, 6);
my $bad = sub {
    my ($name, $bytes, $info) = @_;
    write_gz("$root/bad_$name/1_TEST/1/1-1000000.gz", $bytes);
    write_text("$root/bad_$name/1_TEST/info.txt", $info) if defined $info;
};
$bad->('truncated', substr($image, 0, length($image) - 20));
$bad->('magic', 'xst0' . substr($image, 4));
$bad->('backref', $header . pack('C N', 3, 1) . pack('C N', 0, 99) . pack('N', 1) . '1');
$bad->('oversize', $header . pack('C N', 1, 0x7fffffff) . 'AAAA');
$bad->('hash_count', $header . pack('C N', 3, 0x7fffffff) . pack('C', 5));
$bad->('array_count', $header . pack('C N', 2, 0x7fffffff) . pack('C', 5));
$bad->('opcode', $header . pack('C', 26) . 'x');
$bad->('unknown_opcode', $header . pack('C', 0x60));
$bad->('deep', $header . (pack('C', 4) x 300) . pack('C', 5));
$bad->('trailing', $image . 'extra');
$bad->('native', 'pst0' . freeze({ '1' => [$plain] }));
$bad->('sereal_file', "=\xF3rl\x04\x00" . ('x' x 16));
$bad->('sereal_info', $image, "serialiser_type\tsereal\n");
$bad->('not_hash', image([1, 2]));
$bad->('wrong_region', image({ '2' => [$plain] }));
$bad->('integer', image({ '1' => [{ %$plain, start => '12x' }] }));
$bad->('utf8', $header . pack('C N', 3, 1) . pack('C N', 2, 1)
       . pack('C N', 3, 2) . pack('C C', 10, 2) . "\xC3\x28" . pack('N', 9) . 'stable_id'
       . pack('C', 8) . pack('C', 129) . pack('N', 4) . 'dbID' . pack('N', 1) . '1');
$bad->('repeat', image({ '1' => [$plain, { %$plain, end => 1_500_200 }] }));
