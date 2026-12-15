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

done_testing();
