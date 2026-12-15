use strict;
use warnings;
use Test::More;
use FindBin;
use File::Spec;

# The production script has startup dependencies and executes its main logic on
# load. Evaluate just the named helper so tests exercise its actual source.
my $source = File::Spec->catfile(
  $FindBin::Bin, '..', '..', 'src', 'perl', 'ensembl', 'genes',
  'generate_species_homepage_stats.pl'
);
open my $fh, '<', $source or die "Cannot open $source: $!";
local $/;
my $contents = <$fh>;
close $fh;
my ($helper) = $contents =~ /^(sub infer_missing_contig_n50 \{.*?^\})/ms;
ok(defined $helper, 'fallback helper exists in production source');
BAIL_OUT('Cannot test missing helper') unless defined $helper;
my $loaded = eval "$helper\n1;";
ok($loaded, 'actual production helper compiles') or diag($@);
BAIL_OUT('Cannot run helper') unless $loaded;

sub report {
  return {
    'contig-N50'       => '',
    'scaffold-N50'     => '1091540',
    'scaffold-count'   => '36',
    'component-count'  => '36',
    'total-gap-length' => '0',
    'spanned-gaps'     => '0',
    'unspanned-gaps'   => '0',
    @_,
  };
}

my $gapless = report();
is(infer_missing_contig_n50($gapless), 1, 'gapless one-component scaffolds use fallback');
is($gapless->{'contig-N50'}, '1091540', 'N50 copied exactly');

for my $case (
  ['total gap length nonzero', 'total-gap-length', '1'],
  ['spanned gaps nonzero', 'spanned-gaps', '1'],
  ['unspanned gaps nonzero', 'unspanned-gaps', '1'],
  ['more components than scaffolds', 'component-count', '37'],
  ['missing gap information', 'total-gap-length', ''],
  ['missing scaffold N50', 'scaffold-N50', ''],
  ['missing scaffold count', 'scaffold-count', ''],
  ['invalid scaffold N50', 'scaffold-N50', 'N/A'],
) {
  my ($name, $key, $value) = @$case;
  my $stats = report($key => $value);
  is(infer_missing_contig_n50($stats), 0, "no fallback: $name");
  is($stats->{'contig-N50'}, '', "missing contig N50 remains missing: $name");
}

my $already_set = report('contig-N50' => '999');
is(infer_missing_contig_n50($already_set), 0, 'reported contig N50 is authoritative');
is($already_set->{'contig-N50'}, '999', 'reported contig N50 is preserved');

done_testing();
