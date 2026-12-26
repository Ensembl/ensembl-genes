use strict;
use warnings;
use Test::More;
use FindBin;
use File::Spec;

my $source = File::Spec->catfile(
  $FindBin::Bin, '..', '..', 'src', 'perl', 'ensembl', 'genes',
  'generate_species_homepage_stats.pl'
);
open my $fh, '<', $source or die "Cannot read $source: $!";
local $/;
my $content = <$fh>;
close $fh;
my ($helper) = $content =~ /^(sub assembly_stats_name_candidates \{.*?^\})/ms;
ok(defined $helper, 'actual archive-name fallback helper exists');
BAIL_OUT('Cannot load missing helper') unless defined $helper;
my $loaded = eval "$helper\n1;";
ok($loaded, 'production helper compiles') or diag($@);
BAIL_OUT('Cannot run helper') unless $loaded;

is_deeply(
  [assembly_stats_name_candidates('JCVI-cmg-v1.0')],
  ['JCVI-cmg-v1.0', 'JCVI_cmg_v1.0'],
  'Cryptosporidium archive fallback preserves original and tries underscored name'
);
is_deeply(
  [assembly_stats_name_candidates('GRCm39')],
  ['GRCm39'],
  'assembly names without hyphens are unchanged'
);
is_deeply(
  [assembly_stats_name_candidates('ASM-A-B.1')],
  ['ASM-A-B.1', 'ASM_A_B.1'],
  'multiple hyphens are normalized only in alternative candidate'
);
like($content, qr/assembly_stats_name_candidates\(\$assembly_name\)/,
    'downloader uses the candidate list');

my ($fetch) = $content =~ /^(sub fetch_assembly_stats \{.*?^\})/ms;
eval "$fetch\n1;" or BAIL_OUT($@);
unlike($content, qr/assembly\.alt_accession/, 'primary accession retained');

my $ref = 'GCF_000151265.4';
my $gb = 'GCA_000151265.1';
my $parent = 'https://example.org/GCF/000/151/265/';
my $row = "all\tall\tall\tall\ttotal-length\t100\n";
my $stats = "# GenBank assembly accession: $gb\n# RefSeq assembly accession: $ref\n$row";
my @urls;
is(fetch_assembly_stats('https://example.org', $ref, 'Micromonas pusilla', sub {
  push @urls, shift;
  return $stats;
}), $stats, 'accept matching RefSeq report');
my $stem = $ref . '_Micromonas_pusilla';
is_deeply(\@urls, ["$parent$stem/${stem}_assembly_stats.txt"],
          'normalized directory and filename with RefSeq version');

@urls = ();
is(fetch_assembly_stats('https://example.org', $ref, 'old', sub {
  my ($url) = @_;
  push @urls, $url;
  return qq{<a href="GCF_000151265.40_wrong/"><a href="${ref}_archive/">} if $url eq $parent;
  return $url =~ /archive/ ? $stats : undef;
}), $stats, 'index resolves metadata mismatch');
is_deeply(\@urls, ["$parent${ref}_old/${ref}_old_assembly_stats.txt", $parent,
                   "$parent${ref}_archive/${ref}_archive_assembly_stats.txt"],
          'only exact version selected');

for my $bad ("# Assembly accession: $gb\n$row", "# Assembly accession: ${ref}0\n$row",
             "# Assembly accession: $ref\n", "<html>error</html>", undef) {
  eval { fetch_assembly_stats('https://example.org', $ref, 'test', sub { $bad }) };
  like($@, qr/No verified assembly statistics/, 'reject unverified or missing response');
}
my $genbank = "# Assembly accession: $gb\n$row";
is(fetch_assembly_stats('https://example.org', $gb, 'test', sub { $genbank }),
   $genbank, 'GenBank primary remains supported');
done_testing();
