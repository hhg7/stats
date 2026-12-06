#!/usr/bin/env perl
# How Stats::LikeR's XS functions scale with the size of their input: write the
# fixtures, take the measurements, draw the curves.
#
# Where benchmark.pl asks "how long does each function take on one 10,000-row
# frame", this asks "what shape is that curve".  The same call is timed at a
# ladder of sizes an order of magnitude apart, seven times at each size, and the
# result is drawn against the same measurements from scale.py and scale.R.  Read
# on a log-log axis, the slope of the line is the exponent: flat is O(1), 45
# degrees is O(n), steeper is worse.
#
# Three stages.  With no switch all three run, in this order; name one or more
# to run only those.
#
#     --data      write the fixtures the I/O panels read
#     --measure   time and weigh Stats::LikeR,
#                 and List::Util where it overlaps -> perl_scaling.tsv
#     --plot      draw the three .tsv files         -> svg/scaling.*.svg
#
# Every measurement is two numbers, not one: the seconds the call took, and the
# bytes of resident memory it held at its high-water mark.  They are drawn as
# two images per figure -- svg/scaling.vector.svg against seconds and
# svg/scaling.vector.ram.svg against bytes -- carrying the same panels, the same
# ladder and the same runs, so every curve in one has its counterpart in the
# same position in the other.
#
# The second axis is worth the trouble because a function can be flat in one and
# linear in the other, and it is memory rather than time that decides whether a
# call is usable at a million rows: sum() walks the whole vector for the price
# of one scalar, while seq() barely computes anything and pays for all of it in
# the list it returns.
#
# Python and R are measured by their own programs, so a full run is:
#
#     perl plot.scaling.pl --data                  # once, writes the fixtures
#     perl -Iblib/arch -Iblib/lib \
#          plot.scaling.pl --measure               # -> perl_scaling.tsv
#     python3 scale.py                             # -> python_scaling.tsv
#     Rscript scale.R                              # -> r_scaling.tsv
#     perl plot.scaling.pl --plot                  # -> svg/scaling.*.svg
#
# --measure writes any fixture that is missing before it starts, so --data is
# only worth naming on its own when scale.py or scale.R will run first: those
# two stop with instructions rather than inventing their own copy of the data.
#
# Environment:
#
#     SCALE_DIR    where the fixtures live (/tmp/likeR.scaling)
#     SCALE_RUNS   runs per (function, size); default 7
#     SCALE_CAP    seconds; once one run of a function takes longer than this,
#                  that function is not tried at any larger size.  Default 4.
#     SCALE_MAX_N  hard ceiling on the row count, for a quick partial run
#     SCALE_TARGET seconds a single measurement should span; a call faster than
#                  this is repeated until it does.  Default 0.002.
#     SCALE_CPU    the CPU --measure pins itself to; default 0, "none" to let
#                  the scheduler place it.
#
# On a hybrid CPU -- Intel's P-core/E-core parts, and the big.LITTLE ARM
# designs -- a forked child landing on an E-core reads 1.5 to 2 times slower
# than the identical loop on a P-core, which is a wider band than most of the
# differences these plots are drawn to show.  It is worst in --measure, because
# the fork per run gives the scheduler a fresh chance to place the work
# somewhere else every time, so --measure now pins itself to one CPU rather
# than asking to be started under "taskset"; see pin_to_one_cpu() below.
#
# scale.py and scale.R pin themselves the same way, and all three default to
# CPU 0, so the three languages land on the same core without anyone having to
# remember.  SCALE_CPU moves it, and has to be given the same value in all
# three.
#
# Beyond Stats::LikeR itself, --data and --measure need only core modules, and
# List::Compare if its line in the sets panels is wanted; --plot also needs
# Matplotlib::Simple.
#
# What is being compared, and what is not:
#
#   * Every panel asks the three languages for the *same result* by each one's
#     idiomatic route, which is the rule benchmark.pl already follows.  Where
#     that is impossible the panel is simply missing that language rather than
#     being filled with something else: R has no skew(), no kurtosis() and no
#     row-record frame to build, so it does not appear in those four panels.
#   * sum, min and max also carry a fourth line, List::Util's, because that is
#     what a Perl programmer reaches for without Stats::LikeR and is the
#     baseline the module has to beat on its own side.  Its rows go into
#     perl_scaling.tsv with "List::Util" in the language column.  They carry a
#     fifth as well, Stats::LikeR called on a flat list -- min(@$x) where the
#     main line is min($x) -- because those three accept either form, and the
#     list form is the one that compares like for like with List::Util.  Its
#     rows say "Stats::LikeR (list)" in the language column.
#   * The set operations -- get_union, intersection, Lonly, Ronly,
#     is_equivalent -- are drawn in an image of their own, scaling.sets.svg,
#     against List::Compare's counterparts, for the same reason.  Their rows
#     say "List::Compare" in the language column, with that distribution's
#     $VERSION, and the legend carries it.  scale.py and scale.R do not measure
#     this figure.  List::Compare is the one non-core module --measure uses;
#     without it the figure has only Stats::LikeR's line.
#   * filter and transpose are timed on all four frame shapes -- AoA, AoH,
#     HoA and HoH -- each a line of its own in the one panel, so the panel
#     shows what the shape costs.  The main Stats::LikeR line is the shape
#     pandas and numpy hold (HoA for filter, AoA for transpose); the other
#     three say "Stats::LikeR (AoH)" and so on in the language column.
#   * Every row records the version of what produced it -- Stats::LikeR's,
#     List::Util's or List::Compare's $VERSION, Python's platform.python_version(), R's
#     major.minor -- and the legends carry it, so an image says what was
#     tested without anyone having to remember when it was drawn.  Python is
#     the exception: its legend names the python3 on PATH when --plot runs,
#     and --plot says so when that differs from the recorded version.
#   * The read_table and write_table panels all read the byte-identical files
#     --data wrote, so no reader is handed a quoting or type-guessing job the
#     others were spared.
#   * Absolute heights are worth less than slopes here.  A panel where one line
#     sits below another by a constant factor over four decades is telling you
#     about per-element cost; a panel where the lines converge or cross is
#     telling you about fixed overhead, which is the more interesting finding
#     and the one a single-size benchmark cannot show.
use 5.044;
no source::encoding;
use warnings FATAL => 'all';
use File::Path ();
use File::Spec ();
use Getopt::Long ();
use IO::Compress::Zip ();
use List::Util ();
use POSIX ();
use Scalar::Util ();
use Time::HiRes ();
use Stats::LikeR qw(:all);

# Matplotlib::Simple is loaded by the --plot stage rather than here; see the
# note beside the require in plot_all().

# 0. Stages and settings
my $usage = <<"USAGE";
usage: perl [-Iblib/arch -Iblib/lib] $0 [--data] [--measure] [--plot]

  --data      write the read_table/write_table fixtures into \$SCALE_DIR
  --measure   time and weigh Stats::LikeR      -> perl_scaling.tsv
  --plot      draw perl/python/r_scaling.tsv   -> svg/scaling.*.svg

With no switch, all three run in that order.  See the comment at the top of
this file for the environment variables and for how scale.py and scale.R fit
in.
USAGE

my ($do_data, $do_measure, $do_plot, $want_help, $do_weigh) = (0, 0, 0, 0, 0);
Getopt::Long::GetOptions(
	'data!'    => \$do_data,
	'measure!' => \$do_measure,
	'plot!'    => \$do_plot,
	'help|h'   => \$want_help,
	# --measure re-runs this file with --weigh to take one memory reading in a
	# process of its own; see weigh_one().  Not in $usage: it is not a stage
	# anyone runs by hand, and its four arguments are positional.
	'weigh'    => \$do_weigh,
) or die $usage;
if ($want_help) {
	print $usage;
	exit 0;
}
# A stage named without its dashes ("plot" for "--plot") is left in @ARGV by
# Getopt::Long, and with no switch set the default below would then start all
# three stages -- hours of --measure for someone who asked for a plot.  Only
# --weigh takes positional arguments.
die "unexpected argument(s): @ARGV\n$usage" if @ARGV && !$do_weigh;
($do_data, $do_measure, $do_plot) = (1, 1, 1)
	unless $do_data || $do_measure || $do_plot || $do_weigh;

my $dir      = $ENV{SCALE_DIR}  || '/tmp/likeR.scaling';
my $runs     = $ENV{SCALE_RUNS} || 7;
my $cap      = defined $ENV{SCALE_CAP} ? $ENV{SCALE_CAP} : 4;
my $max_n    = $ENV{SCALE_MAX_N} || 0;
my $target   = defined $ENV{SCALE_TARGET} ? $ENV{SCALE_TARGET} : 0.002;
my $max_reps = 10_000;

# 1. Size ladders
# ---------------------------------------------------------------------------
# Half-decade steps, so seven points span three decades and the log-log slope
# is estimated from evenly spaced x.  scale.py and scale.R carry the same three
# lists; change one, change all three.
my @vec_n   = (1_000, 3_000, 10_000, 30_000, 100_000, 300_000, 1_000_000);
my @io_n    = (1_000, 3_000, 10_000, 30_000, 100_000, 300_000);
my @frame_n = (1_000, 3_000, 10_000, 30_000, 100_000, 300_000);

# The size of the input weigh_one() makes its warm-up call on; see the comment
# above it for what that call is paying for.  It has to be far enough below the
# smallest rung of the ladder that what it leaves behind cannot cover the call
# being weighed, and at a tenth of 1,000 it covers a tenth of it.
my $warm_n = 100;

# The fixture row counts are @io_n before SCALE_MAX_N is applied, plus the
# warm-up size, and stay that way: the files are shared with scale.py and
# scale.R, which have their own ladders and their own idea of a partial run, so
# a truncated --measure must not leave them a truncated corpus.  The extra
# 100-row set is only read here; nothing in the other two looks for it.
my @fixture_n = ($warm_n, @io_n);

if ($max_n) {
	@vec_n   = grep { $_ <= $max_n } @vec_n;
	@io_n    = grep { $_ <= $max_n } @io_n;
	@frame_n = grep { $_ <= $max_n } @frame_n;
}

# 2. The fixtures
# ---------------------------------------------------------------------------
# The three languages must read *byte-identical* files, otherwise the
# read_table panels compare three different parsing jobs, so exactly one
# program writes them and the other two only read.
#
# Four shapes are written at every row count in @fixture_n:
#
#   num.<n>.csv   a,b,c,d              four numeric columns, nothing to quote
#   mix.<n>.csv   id,x,y,cat1,cat2     an integer, two numerics, two strings
#   mix.<n>.tsv   the same table, tab separated
#   mix.<n>.xlsx  the same table again, as a spreadsheet
#
# Numbers are printed with a fixed "%.6f", and no field ever contains the
# separator or a quote, so every reader sees the same characters and none of
# them is dragged into a quoting slow path the others avoid.
#
# Nothing in this stage calls Stats::LikeR: the fixtures describe the job, not
# the module under test, and writing them through the code being timed would
# make the corpus move whenever that code did.  That rule is what decides how
# the .xlsx is written.  write_table() can write one, but write_table's .xlsx
# output is itself one of the panels below, so a fixture written that way would
# move the read_table (xlsx) curve every time the writer changed -- and the two
# would stop being independent measurements.  So the .xlsx is assembled here
# instead, from core IO::Compress::Zip, as the five-member package
# xlsx_writer() describes.  Verified read by all three: Stats::LikeR's
# read_table, pandas' read_excel (openpyxl) and R's readxl::read_excel.
#
# The pseudo-random numbers come from an xorshift64 written out longhand rather
# than from perl's rand(), so the fixtures are reproducible on any perl and any
# platform: drand48 and the various rand() implementations do not agree, and a
# file whose contents depend on the build is not a fixture.
#
# The state is kept as two 32-bit halves so this works unchanged on a perl
# without 64-bit integers, which is the one thing a plain "$s ^= $s << 13"
# would quietly get wrong.
my ($hi, $lo) = (0x12345678, 0x9ABCDEF0);

sub xorshift {
	# s ^= s << 13
	my $h = (($hi << 13) | ($lo >> 19)) & 0xFFFFFFFF;
	my $l = ($lo << 13) & 0xFFFFFFFF;
	($hi, $lo) = ($hi ^ $h, $lo ^ $l);
	# s ^= s >> 7
	$h = $hi >> 7;
	$l = (($lo >> 7) | ($hi << 25)) & 0xFFFFFFFF;
	($hi, $lo) = ($hi ^ $h, $lo ^ $l);
	# s ^= s << 17
	$h = (($hi << 17) | ($lo >> 15)) & 0xFFFFFFFF;
	$l = ($lo << 17) & 0xFFFFFFFF;
	($hi, $lo) = ($hi ^ $h, $lo ^ $l);
	return ($hi, $lo);
}

# a uniform in (0, 1), from the top 32 bits
sub unif {
	my ($h) = xorshift();
	return ($h + 0.5) / 4_294_967_296.0;
}

# one standard normal per call; the second Box-Muller value is cached
my $spare;
sub norm {
	if (defined $spare) {
		my $s = $spare;
		undef $spare;
		return $s;
	}
	my $u = unif();
	my $v = unif();
	my $r = sqrt(-2 * log($u));
	$spare = $r * sin(2 * 3.14159265358979323846 * $v);
	return $r * cos(2 * 3.14159265358979323846 * $v);
}

# The four files one row count needs, in the order the panels use them.
sub fixture_files {
	my ($n) = @_;
	return (
		File::Spec->catfile($dir, "num.$n.csv"),
		File::Spec->catfile($dir, "mix.$n.csv"),
		File::Spec->catfile($dir, "mix.$n.tsv"),
		File::Spec->catfile($dir, "mix.$n.xlsx"),
	);
}

# --- the .xlsx fixture ---------------------------------------------------
# An .xlsx is a zip of XML parts, and the five below are the whole of a
# single-sheet workbook: the content-type map, the package relationships, the
# workbook and its relationships, and the sheet.  It is the same set
# Stats::LikeR's own writer emits, minus its docProps/core.xml -- that part
# carries a timestamp and the writing program's name, neither of which belongs
# in a fixture.
#
# Everything here is written by hand rather than through a spreadsheet module
# for the reason given at the top of this section: the fixture may not come out
# of the code being timed.  Nothing about it is clever; the point is that all
# three readers see one file.
#
# Strings are inline (t="inlineStr"), not shared-string indices.  Both are
# ordinary xlsx and every reader takes either, and inline strings keep this a
# single streaming pass: a sharedStrings.xml has to know every distinct string
# before the first row can be written, which for 300,000 rows means holding the
# table in memory to write a file that is only being written so it can be read.
my $XLSX_EPOCH = 946_684_800;	# 2000-01-01 UTC

# The zip's per-member timestamp is a DOS time, which is local:
# IO::Compress::Zip converts Time through localtime(), so the same epoch written
# under TZ=UTC and TZ=America/Chicago differs at byte 12 of the file.
# write_fixtures() therefore runs under TZ=UTC, which makes the .xlsx as
# reproducible byte for byte as the .csv and .tsv.
my @xlsx_parts = (
	'[Content_Types].xml' =>
		'<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
	  . '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
	  . '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
	  . '<Default Extension="xml" ContentType="application/xml"/>'
	  . '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
	  . '<Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
	  . '</Types>',
	'_rels/.rels' =>
		'<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
	  . '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
	  . '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'
	  . '</Relationships>',
	'xl/workbook.xml' =>
		'<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
	  . '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"'
	  . ' xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
	  . '<sheets><sheet name="Sheet1" sheetId="1" r:id="rId1"/></sheets></workbook>',
	'xl/_rels/workbook.xml.rels' =>
		'<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
	  . '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
	  . '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>'
	  . '</Relationships>',
);

# A1, B1, ... -- the fixture is five columns wide, so a handful is plenty.
my @xlsx_col = ('A' .. 'Z');

# Open $path, write the four fixed parts and the sheet's preamble, and hand
# back the zip stream.  The caller writes rows into it with xlsx_row() and ends
# with xlsx_close(); the sheet is streamed rather than assembled, so writing
# 300,000 rows costs no more memory than writing one.
sub xlsx_writer {
	my ($path) = @_;
	my $zip;
	for (my $i = 0; $i < @xlsx_parts; $i += 2) {
		my ($name, $body) = @xlsx_parts[ $i, $i + 1 ];
		if ($zip) {
			$zip->newStream(Name => $name, Time => $XLSX_EPOCH, ExtAttr => 0)
				or die "cannot write \"$name\" in \"$path\": "
				     . "$IO::Compress::Zip::ZipError\n";
		} else {
			$zip = IO::Compress::Zip->new($path, Name => $name,
				Time => $XLSX_EPOCH, ExtAttr => 0)
				or die "cannot write \"$path\": "
				     . "$IO::Compress::Zip::ZipError\n";
		}
		print {$zip} $body or die "cannot write \"$name\": $!\n";
	}
	$zip->newStream(Name => 'xl/worksheets/sheet1.xml',
		Time => $XLSX_EPOCH, ExtAttr => 0)
		or die "cannot write the worksheet in \"$path\": "
		     . "$IO::Compress::Zip::ZipError\n";
	print {$zip} '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
	  . '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
	  . '<sheetData>';
	return $zip;
}

# One row, 1-based like the spreadsheet.  $str says, per column, whether the
# cell is text: a number goes in bare and a string goes in as an inline string,
# which is the difference every reader keys the column's type off.  Nothing in
# this fixture needs XML escaping -- the values are digits, "." and the
# single letters A/B/C and X/Y -- and the generator below is the only caller.
sub xlsx_row {
	my ($zip, $r, $str, $vals) = @_;
	my $out = qq{<row r="$r">};
	for my $c (0 .. $#$vals) {
		my $ref = $xlsx_col[$c] . $r;
		$out .= $str->[$c]
			? qq{<c r="$ref" t="inlineStr"><is><t>$vals->[$c]</t></is></c>}
			: qq{<c r="$ref"><v>$vals->[$c]</v></c>};
	}
	print {$zip} $out, '</row>' or die "cannot write row $r: $!\n";
	return;
}

sub xlsx_close {
	my ($zip, $path) = @_;
	print {$zip} '</sheetData></worksheet>' or die "cannot write \"$path\": $!\n";
	$zip->close or die "cannot close \"$path\": $!\n";
	return;
}

sub write_fixtures {
	File::Path::make_path($dir) unless -d $dir;

	# The .xlsx timestamps are local time; see the comment above @xlsx_parts.
	# local restores TZ for the --weigh children started later, but libc keeps
	# UTC until the next tzset(), which is harmless because nothing after this
	# point formats a local time.
	local $ENV{TZ} = 'UTC';
	POSIX::tzset();

	my @cat1 = qw(A B C);
	my @cat2 = qw(X Y);

	foreach my $n (@fixture_n) {
		my ($num, $csv, $tsv, $xlsx) = fixture_files($n);

		# --- num.<n>.csv: four numeric columns
		open my $fh, '>', $num or die "cannot write \"$num\": $!\n";
		print {$fh} "a,b,c,d\n";
		for my $i (1 .. $n) {
			printf {$fh} "%.6f,%.6f,%.6f,%.6f\n",
				norm(), norm() * 2 + 5, unif() * 100, norm() * 0.5 - 3;
		}
		close $fh or die "cannot close \"$num\": $!\n";

		# --- mix.<n>.{csv,tsv,xlsx}: one table, three containers ----------
		# All three are written from one pass so they are the same table and
		# not three independent draws.  The .xlsx carries the values as the
		# same text the .csv does -- "%.6f" for the two numerics, the integer
		# bare -- so a reader that parses both is parsing identical numbers and
		# only the container differs.
		open my $c, '>', $csv or die "cannot write \"$csv\": $!\n";
		open my $t, '>', $tsv or die "cannot write \"$tsv\": $!\n";
		my $z = xlsx_writer($xlsx);
		# id, x, y are numbers; cat1, cat2 are text.  The header is all text.
		my @is_str = (0, 0, 0, 1, 1);
		print {$c} "id,x,y,cat1,cat2\n";
		print {$t} "id\tx\ty\tcat1\tcat2\n";
		xlsx_row($z, 1, [ (1) x 5 ], [qw(id x y cat1 cat2)]);
		for my $i (1 .. $n) {
			my $x  = norm();
			my $y  = norm() * 2 + 5;
			my $c1 = $cat1[ int(unif() * 3) ];
			my $c2 = $cat2[ int(unif() * 2) ];
			my ($xs, $ys) = (sprintf('%.6f', $x), sprintf('%.6f', $y));
			printf {$c} "%d,%s,%s,%s,%s\n",   $i, $xs, $ys, $c1, $c2;
			printf {$t} "%d\t%s\t%s\t%s\t%s\n", $i, $xs, $ys, $c1, $c2;
			xlsx_row($z, $i + 1, \@is_str, [ $i, $xs, $ys, $c1, $c2 ]);
		}
		close $c or die "cannot close \"$csv\": $!\n";
		close $t or die "cannot close \"$tsv\": $!\n";
		xlsx_close($z, $xlsx);

		printf "%8d rows: %s, %s, %s, %s\n", $n, $num, $csv, $tsv, $xlsx;
	}

	printf "Fixtures written to %s\n", $dir;
}

# 3. Input builders
# ---------------------------------------------------------------------------
# One builder per figure, called once per size.  Whatever it returns is handed
# to every benchmark in that figure, and is built in the parent so that the
# forked children below all measure the same object rather than each paying to
# construct it.
my %build = (
	vector => sub {
		my ($n) = @_;
		srand(42);
		return {
			x     => rnorm(n => $n, mean => 0, sd => 1),
			y     => rnorm(n => $n, mean => 5, sd => 2),
			label => rbinom(n => $n, prob => 0.5, size => 1),
			n     => $n,
		};
	},
	# Two lists of $n integers each: @a drawn from [0, n) and @b from
	# [n/2, 3n/2).  Each list then holds about 0.63n distinct values, a third
	# of which the other list shares (6,017 of them at n = 30,000), and the
	# other 0.37n of its entries repeat a value already in it, which is the
	# collapsing every one of these functions has to do.  The values are
	# integers because both libraries compare by string form, and an integer
	# has only one.  'ra' is @a reversed: an equivalence test on two lists that
	# differ fails at the first value missing from the other, so is_equivalent
	# is handed two lists that hold the same set, and has to read both to the
	# end, as it would to say yes.
	sets => sub {
		my ($n) = @_;
		srand(42);
		my @a = map { int rand $n } 1 .. $n;
		my @b = map { int($n / 2) + int rand $n } 1 .. $n;
		return { a => \@a, b => \@b, ra => [ reverse @a ], n => $n };
	},
	io => sub {
		my ($n) = @_;
		my ($num_csv, $mix_csv, $mix_tsv, $mix_xlsx) = fixture_files($n);
		my %f = (
			num_csv  => $num_csv,
			mix_csv  => $mix_csv,
			mix_tsv  => $mix_tsv,
			mix_xlsx => $mix_xlsx,
			out      => File::Spec->catfile($dir, "out.perl.$$.tmp"),
			# a separate target: write_table picks the writer off the
			# extension, so the .xlsx panel needs a name ending in .xlsx
			out_xlsx => File::Spec->catfile($dir, "out.perl.$$.xlsx"),
		);
		# The frames handed to write_table are read in, not synthesized, so the
		# three languages all write out the same table.  hoa is the columnar
		# shape pandas and R hold natively; aoa is the shape write_table docs
		# lead with.
		$f{hoa} = read_table($f{mix_csv}, 'output_type' => 'hoa');
		my @cols = qw(id x y cat1 cat2);
		$f{aoa} = [ \@cols,
			map { my $i = $_; [ map { $f{hoa}{$_}[$i] } @cols ] }
			0 .. $#{ $f{hoa}{id} } ];
		return \%f;
	},
	frame => sub {
		my ($n) = @_;
		srand(42);
		my $df = {
			x      => rnorm(n => $n, mean => 0, sd => 1),
			y      => rnorm(n => $n, mean => 5, sd => 2),
			cat1   => [ map { (qw(A B C))[ int rand 3 ] } 1 .. $n ],
			cat2   => [ map { (qw(X Y))[ int rand 2 ] } 1 .. $n ],
			binary => rbinom(n => $n, prob => 0.5, size => 1),
		};
		# merge needs a key column: a Stats::LikeR frame has neither row.names
		# nor an index, so all three scripts join on an explicit id, as
		# benchmark.pl does.
		my $df_id = { %$df, id => [ 1 .. $n ] };
		my @cols  = qw(x y cat1 cat2 binary);
		# filter is timed on $df in each of the four shapes.  The AoA has no
		# header row -- filter, like agg and csort, names an AoA's columns by
		# position, so x is col(0) -- and the HoH is keyed by row name.  The
		# HoH shares the AoH's row hashes rather than copying them, which is
		# safe because neither filter nor transpose writes to its input.
		my $aoh = [ map { my $i = $_; +{ map { $_ => $df->{$_}[$i] } @cols } }
		            0 .. $n - 1 ];
		# The transpose input is the three numeric columns only, because
		# numpy's counterpart is a numeric matrix and R's is as.matrix(); a
		# five-column AoA with strings in it would be a wider job than either.
		# It too comes in all four shapes; the AoA has no header row, because
		# a matrix has none, and the HoA shares $df's column arrays.
		my @num = qw(x y binary);
		my $m_aoh = [ map { my $i = $_; +{ map { $_ => $df->{$_}[$i] } @num } }
		              0 .. $n - 1 ];
		return {
			df    => $df,
			df_id => $df_id,
			aoh   => $aoh,
			aoa   => [ map { my $i = $_; [ map { $df->{$_}[$i] } @cols ] }
			           0 .. $n - 1 ],
			hoh   => { map { ("r$_" => $aoh->[$_]) } 0 .. $n - 1 },
			m_aoa => [ map { my $i = $_; [ map { $df->{$_}[$i] } @num ] }
			           0 .. $n - 1 ],
			m_aoh => $m_aoh,
			m_hoa => { map { $_ => $df->{$_} } @num },
			m_hoh => { map { ("r$_" => $m_aoh->[$_]) } 0 .. $n - 1 },
			n     => $n,
		};
	},
);

# 4. The benchmarks
# ---------------------------------------------------------------------------
# figure  which output image the panel belongs to, and which size ladder and
#         builder it uses
# name    the panel title, and the key scale.py and scale.R must agree with
# call    what was actually called, recorded in the file for the reader
# code    the timed body, handed the builder's return value
# group   whose line it is: 'Stats::LikeR' unless given, which every entry but
#         the List::Util and 'Stats::LikeR (list)' ones leaves it
my @benchmarks = (
	# --- reductions over one numeric vector --------------------------------
	{ figure => 'vector', name => 'sum',      call => 'sum($x)',
	  code => sub { sum($_[0]{x}) } },
	{ figure => 'vector', name => 'min',      call => 'min($x)',
	  code => sub { min($_[0]{x}) } },
	{ figure => 'vector', name => 'max',      call => 'max($x)',
	  code => sub { max($_[0]{x}) } },
	# List::Util takes a list, not an array reference, so the dereference is
	# part of its call and is timed with it: that is what calling it on the
	# same array costs.  Called by full name because Stats::LikeR exports its
	# own sum, min and max into this package.
	{ figure => 'vector', name => 'sum',      call => 'List::Util::sum(@$x)',
	  group  => 'List::Util',
	  code => sub { List::Util::sum(@{ $_[0]{x} }) } },
	{ figure => 'vector', name => 'min',      call => 'List::Util::min(@$x)',
	  group  => 'List::Util',
	  code => sub { List::Util::min(@{ $_[0]{x} }) } },
	{ figure => 'vector', name => 'max',      call => 'List::Util::max(@$x)',
	  group  => 'List::Util',
	  code => sub { List::Util::max(@{ $_[0]{x} }) } },
	# Stats::LikeR's sum, min and max also take a flat list, as List::Util's
	# do, so they are timed that way as well: the gap between this line and
	# the array-reference one above is what flattening the array onto the
	# stack costs, and the gap to List::Util's is the reduction alone.
	{ figure => 'vector', name => 'sum',      call => 'sum(@$x)',
	  group  => 'Stats::LikeR (list)',
	  code => sub { sum(@{ $_[0]{x} }) } },
	{ figure => 'vector', name => 'min',      call => 'min(@$x)',
	  group  => 'Stats::LikeR (list)',
	  code => sub { min(@{ $_[0]{x} }) } },
	{ figure => 'vector', name => 'max',      call => 'max(@$x)',
	  group  => 'Stats::LikeR (list)',
	  code => sub { max(@{ $_[0]{x} }) } },
	{ figure => 'vector', name => 'mean',     call => 'mean($x)',
	  code => sub { mean($_[0]{x}) } },
	{ figure => 'vector', name => 'median',   call => 'median($x)',
	  code => sub { median($_[0]{x}) } },
	{ figure => 'vector', name => 'sd',       call => 'sd($x)',
	  code => sub { sd($_[0]{x}) } },
	{ figure => 'vector', name => 'var',      call => 'var($x)',
	  code => sub { var($_[0]{x}) } },
	{ figure => 'vector', name => 'quantile', call => 'quantile(x => $x, probs => [.25,.5,.75])',
	  code => sub { quantile(x => $_[0]{x}, probs => [ 0.25, 0.5, 0.75 ]) } },
	{ figure => 'vector', name => 'cor',      call => 'cor($x, $y)',
	  code => sub { cor($_[0]{x}, $_[0]{y}) } },
	{ figure => 'vector', name => 'cov',      call => 'cov($x, $y)',
	  code => sub { cov($_[0]{x}, $_[0]{y}) } },
	# skew and kurtosis have no base-R equivalent (only e1071/moments, whose
	# type= conventions differ), so those two panels have two lines, not three.
	{ figure => 'vector', name => 'skew',     call => 'skew($x)',
	  code => sub { skew($_[0]{x}) } },
	{ figure => 'vector', name => 'kurtosis', call => 'kurtosis($x)',
	  code => sub { kurtosis($_[0]{x}) } },

	# --- transforms that return something the size of their input ----------
	{ figure => 'transform', name => 'rank',   call => 'rank($x)',
	  code => sub { my @r = rank($_[0]{x}); return \@r } },
	{ figure => 'transform', name => 'uniq',   call => 'uniq($x)',
	  code => sub { my @u = uniq($_[0]{x}); return \@u } },
	{ figure => 'transform', name => 'scale',  call => 'scale($x)',
	  code => sub { my @s = scale($_[0]{x}); return \@s } },
	{ figure => 'transform', name => 'sample', call => 'sample($x, n/10)',
	  code => sub { sample($_[0]{x}, int($_[0]{n} / 10) + 1) } },
	{ figure => 'transform', name => 'seq',    call => 'seq(1, n)',
	  code => sub { my @s = seq(1, $_[0]{n}); return \@s } },
	{ figure => 'transform', name => 'auc',    call => 'auc($y, $label)',
	  code => sub { auc($_[0]{y}, $_[0]{label}) } },

	# --- set operations on two lists, against List::Compare -----------------
	# Each Stats::LikeR function is the one its POD names as the counterpart of
	# a List::Compare method, and List::Compare is called through its
	# Functional interface, which computes only the set asked for; the
	# object interface's constructor works out every set at once, which would
	# time five jobs in each panel.  '-u' turns off List::Compare's default
	# sort of the result, which Stats::LikeR does not do -- it returns
	# first-appearance order, and List::Compare unsorted returns hash order.
	# Every result is assigned to an array because the timing loop calls in
	# void context, and Lonly() and its siblings return only a count outside
	# list context.  Python and R are not measured here, so these panels carry
	# two lines.
	{ figure => 'sets', name => 'union',         call => 'get_union($a, $b)',
	  code => sub { my @r = get_union($_[0]{a}, $_[0]{b}); return \@r } },
	{ figure => 'sets', name => 'intersection',  call => 'intersection($a, $b)',
	  code => sub { my @r = intersection($_[0]{a}, $_[0]{b}); return \@r } },
	{ figure => 'sets', name => 'Lonly',         call => 'Lonly($a, $b)',
	  code => sub { my @r = Lonly($_[0]{a}, $_[0]{b}); return \@r } },
	{ figure => 'sets', name => 'Ronly',         call => 'Ronly($a, $b)',
	  code => sub { my @r = Ronly($_[0]{a}, $_[0]{b}); return \@r } },
	{ figure => 'sets', name => 'is_equivalent', call => 'is_equivalent($a, reverse $a)',
	  code => sub { is_equivalent($_[0]{a}, $_[0]{ra}) } },
	{ figure => 'sets', name => 'union',
	  call   => "List::Compare::Functional::get_union('-u', [\$a, \$b])",
	  group  => 'List::Compare',
	  code   => sub { my @r = List::Compare::Functional::get_union('-u',
	                      [ $_[0]{a}, $_[0]{b} ]); return \@r } },
	{ figure => 'sets', name => 'intersection',
	  call   => "List::Compare::Functional::get_intersection('-u', [\$a, \$b])",
	  group  => 'List::Compare',
	  code   => sub { my @r = List::Compare::Functional::get_intersection('-u',
	                      [ $_[0]{a}, $_[0]{b} ]); return \@r } },
	{ figure => 'sets', name => 'Lonly',
	  call   => "List::Compare::Functional::get_unique('-u', [\$a, \$b])",
	  group  => 'List::Compare',
	  code   => sub { my @r = List::Compare::Functional::get_unique('-u',
	                      [ $_[0]{a}, $_[0]{b} ]); return \@r } },
	{ figure => 'sets', name => 'Ronly',
	  call   => "List::Compare::Functional::get_complement('-u', [\$a, \$b])",
	  group  => 'List::Compare',
	  code   => sub { my @r = List::Compare::Functional::get_complement('-u',
	                      [ $_[0]{a}, $_[0]{b} ]); return \@r } },
	{ figure => 'sets', name => 'is_equivalent',
	  call   => "List::Compare::Functional::is_LequivalentR([\$a, reverse \$a])",
	  group  => 'List::Compare',
	  code   => sub { List::Compare::Functional::is_LequivalentR(
	                      [ $_[0]{a}, $_[0]{ra} ]) } },

	# --- read_table and write_table, over four inputs each -----------------
	# read_table's default output_type is 'aoh', one hash per row; 'hoa' is the
	# columnar shape a DataFrame and a data.frame already are.  Both are timed
	# on the same file so the difference between the two panels is the cost of
	# the shape and nothing else.
	{ figure => 'io', name => 'read_table (csv, numeric)',
	  call => "read_table('num.csv')",
	  code => sub { read_table($_[0]{num_csv}) } },
	{ figure => 'io', name => 'read_table (csv, mixed)',
	  call => "read_table('mix.csv')",
	  code => sub { read_table($_[0]{mix_csv}) } },
	{ figure => 'io', name => 'read_table (tsv, mixed)',
	  call => "read_table('mix.tsv')",
	  code => sub { read_table($_[0]{mix_tsv}) } },
	{ figure => 'io', name => 'read_table (csv, hoa)',
	  call => "read_table('mix.csv', 'output_type' => 'hoa')",
	  code => sub { read_table($_[0]{mix_csv}, 'output_type' => 'hoa') } },
	# The same table as the three panels above, out of a spreadsheet instead of
	# a text file, so what this panel shows against them is what the container
	# costs.  All three languages reach for a different implementation here --
	# read_table unzips and scans the sheet XML itself, pandas goes through
	# openpyxl, R through readxl's C++ parser -- which is the point: there is
	# no "the xlsx reader", and a module that ships one is competing with
	# whichever the other two ecosystems settled on.
	{ figure => 'io', name => 'read_table (xlsx)',
	  call => "read_table('mix.xlsx')",
	  code => sub { read_table($_[0]{mix_xlsx}) } },
	{ figure => 'io', name => 'write_table (csv, hoa)',
	  call => "write_table(\$hoa, file, 'row_names' => 0)",
	  code => sub { write_table($_[0]{hoa}, $_[0]{out}, 'row_names' => 0) } },
	{ figure => 'io', name => 'write_table (tsv, hoa)',
	  call => "write_table(\$hoa, file, sep => \"\\t\", 'row_names' => 0)",
	  code => sub { write_table($_[0]{hoa}, $_[0]{out}, sep => "\t",
	                            'row_names' => 0) } },
	{ figure => 'io', name => 'write_table (csv, aoa)',
	  call => "write_table(\$aoa, file, 'row_names' => 0)",
	  code => sub { write_table($_[0]{aoa}, $_[0]{out}, 'row_names' => 0) } },
	{ figure => 'io', name => 'write_table (csv, row.names)',
	  call => "write_table(\$hoa, file, 'row_names' => 1)",
	  code => sub { write_table($_[0]{hoa}, $_[0]{out}, 'row_names' => 1) } },
	# write_table picks the writer off the extension, so this is the same call
	# as the first write panel with a different file name.  R is absent from
	# this one: base R cannot write an .xlsx and neither can readxl, which is a
	# reader by design, so scale.R has nothing idiomatic to offer -- see the
	# note beside the read panel in that file.
	{ figure => 'io', name => 'write_table (xlsx, hoa)',
	  call => "write_table(\$hoa, file.xlsx, 'row_names' => 0)",
	  code => sub { write_table($_[0]{hoa}, $_[0]{out_xlsx}, 'row_names' => 0) } },

	# --- whole-frame operations --------------------------------------------
	# filter and transpose are each timed on all four frame shapes, one line
	# per shape in the same panel.  The plain 'Stats::LikeR' line is the shape
	# the other languages hold: a HoA for filter, as every other panel in this
	# figure uses and a DataFrame is, and an AoA for transpose, as a numpy
	# matrix is.  transpose returns a HoH for an AoH or a HoA (README
	# "transpose"), which is still the same cells moved.
	{ figure => 'frame', name => 'filter', call => 'filter($df, col(\'x\') > 0)',
	  code => sub { filter($_[0]{df}, col('x') > 0) } },
	{ figure => 'frame', name => 'filter', call => 'filter($aoa, col(0) > 0)',
	  group  => 'Stats::LikeR (AoA)',
	  code => sub { filter($_[0]{aoa}, col(0) > 0) } },
	{ figure => 'frame', name => 'filter', call => 'filter($aoh, col(\'x\') > 0)',
	  group  => 'Stats::LikeR (AoH)',
	  code => sub { filter($_[0]{aoh}, col('x') > 0) } },
	{ figure => 'frame', name => 'filter', call => 'filter($hoh, col(\'x\') > 0)',
	  group  => 'Stats::LikeR (HoH)',
	  code => sub { filter($_[0]{hoh}, col('x') > 0) } },
	# select_cols on a HoA hands back the same array references rather than
	# copying them, so this panel is flat: it measures picking two keys out of
	# a hash and nothing else.  scale.py's counterpart is therefore the pandas
	# view, not a .copy(); R has no view to offer and its subset materializes,
	# which is the difference the panel is there to show.
	{ figure => 'frame', name => 'select_cols', call => "select_cols(\$df, ['x','cat1'])",
	  code => sub { select_cols($_[0]{df}, [ 'x', 'cat1' ]) } },
	# group_by only splits, so the mean-per-group half is timed with it, which
	# is what dplyr's group_by %>% summarise and pandas' groupby().mean() do.
	# All three average one column, not every numeric one.
	{ figure => 'frame', name => 'group_by + mean', call => 'group_by + mean',
	  code => sub {
		my $groups = group_by($_[0]{df}, 'x', 'cat1');
		return { map { $_ => mean($groups->{$_}) } keys %$groups };
	  } },
	{ figure => 'frame', name => 'merge', call => "merge(\$df_id, \$df_id, how => 'inner', on => 'id')",
	  code => sub { merge($_[0]{df_id}, $_[0]{df_id}, how => 'inner', on => 'id') } },
	{ figure => 'frame', name => 'value_counts', call => "value_counts(\$df, 'cat1')",
	  code => sub { value_counts($_[0]{df}, 'cat1') } },
	{ figure => 'frame', name => 'drop_duplicates', call => 'drop_duplicates($df)',
	  code => sub { drop_duplicates($_[0]{df}) } },
	{ figure => 'frame', name => 'transpose', call => 'transpose($aoa)',
	  code => sub { transpose($_[0]{m_aoa}) } },
	{ figure => 'frame', name => 'transpose', call => 'transpose($aoh)',
	  group  => 'Stats::LikeR (AoH)',
	  code => sub { transpose($_[0]{m_aoh}) } },
	{ figure => 'frame', name => 'transpose', call => 'transpose($hoa)',
	  group  => 'Stats::LikeR (HoA)',
	  code => sub { transpose($_[0]{m_hoa}) } },
	{ figure => 'frame', name => 'transpose', call => 'transpose($hoh)',
	  group  => 'Stats::LikeR (HoH)',
	  code => sub { transpose($_[0]{m_hoh}) } },
	# aoh2hoa turns one hash per row into one array per column.  numpy and
	# pandas do this all the time (pd.DataFrame(records)); base R has no
	# row-record frame to convert from, so R is absent from this panel.
	{ figure => 'frame', name => 'aoh2hoa', call => 'aoh2hoa($aoh)',
	  code => sub { aoh2hoa($_[0]{aoh}) } },
);

$_->{group} //= 'Stats::LikeR' for @benchmarks;

# List::Compare is not core, unlike everything else --measure needs, so a perl
# without it measures the rest and says what it left out rather than refusing
# to start.
unless (eval { require List::Compare::Functional; 1 }) {
	@benchmarks = grep { $_->{group} ne 'List::Compare' } @benchmarks;
	print "List::Compare is not installed, so the sets panels have no "
	    . "List::Compare line\n" if $do_measure;
}

# What goes in the version column of each group's rows.
my %group_version = (
	'Stats::LikeR'        => $Stats::LikeR::VERSION,
	'Stats::LikeR (list)' => $Stats::LikeR::VERSION,
	(map { ("Stats::LikeR ($_)" => $Stats::LikeR::VERSION) } qw(AoA AoH HoA HoH)),
	'List::Util'         => $List::Util::VERSION,
	# Functional ships in the List::Compare distribution and carries its version
	'List::Compare'       => $List::Compare::Functional::VERSION,
);

# How a benchmark is named in the progress report and in the list of the ones
# the cap stopped: the panel name alone for Stats::LikeR, as it always was, and
# with its group in front otherwise, because "sum" is now two benchmarks.
sub bench_id {
	my ($b) = @_;
	return $b->{group} eq 'Stats::LikeR' ? $b->{name} : "$b->{group} $b->{name}";
}

# figure => group => name => the benchmark.  --weigh is handed all three on the
# command line and has no list to walk, and the names are unique within a
# figure and group because the plot joins the languages' files on them.
my %bench_by_name;
$bench_by_name{ $_->{figure} }{ $_->{group} }{ $_->{name} } = $_ for @benchmarks;

my %ladder = (vector => \@vec_n, transform => \@vec_n, sets => \@vec_n,
              io => \@io_n, frame => \@frame_n);
my %builder_for = (vector => 'vector', transform => 'vector', sets => 'sets',
                   io => 'io', frame => 'frame');

# The order the figures are measured in, and the order their images come out in.
my @figure_order = qw(vector transform sets io frame);

my %figure_title = (
	vector    => 'Reductions over one numeric vector',
	transform => 'Transforms that return as much as they are given',
	sets      => 'Set operations on two lists',
	io        => 'read_table and write_table',
	frame     => 'Whole-frame operations',
);

# 5. Execution engine
# ---------------------------------------------------------------------------
# The CPU the whole stage runs on, fixed before the first measurement.
#
# Saying "run this under taskset" in a comment is not the same as running it
# under taskset.  An unpinned rerun of an identical build read min() at 2.75 ms
# against 1.43 pinned, and mean() at 2.61 against 1.35 -- a factor of 1.9 on
# this 13th-generation Core i7, which is wider than nearly every difference
# these curves are drawn to show, and it lands on whichever functions happened
# to draw an E-core rather than on all of them evenly.  A reading that moves by
# 1.9x depending on where the scheduler put the fork is not a measurement.
#
# sched_setaffinity() is in neither POSIX nor any core module, and its syscall
# number differs by architecture, so this goes through taskset(1) -- the tool
# the header used to ask for by hand -- applied to this process's own pid.  Not
# a re-exec under taskset: that would lose the "-Iblib/arch -Iblib/lib" the
# caller put on the command line, which is how this script is always run
# against a build that is not installed.  The forked children inherit the
# affinity, which is the point; taskset is called once, not once per run.
#
# Every failure here is survivable and none of them stop the run:
#
#   * No /proc/self/status -- macOS, the BSDs, Windows -- means the affinity
#     cannot be read, let alone set, so the stage says so once and carries on.
#     There is no taskset on those platforms either.
#   * A taskset that is absent or refuses leaves the run on the CPUs it had,
#     with its complaint repeated verbatim.
#   * A process that is already pinned to a single CPU is left on it, so
#     "taskset -c 5 perl plot.scaling.pl --measure" keeps CPU 5 and this does
#     not overrule the operator.
#
# CPU 0 is the default because the P-cores are enumerated first on the hybrid
# parts, so it is a fast core on the machines where the choice matters at all,
# and because it is what the other two languages get told to use.
sub cpus_allowed {
	open my $fh, '<', '/proc/self/status' or return undef;
	while (my $line = <$fh>) {
		return $1 if $line =~ /^Cpus_allowed_list:\s*(\S+)/;
	}
	return undef;	#no such field: a kernel too old to report it
}

sub pin_to_one_cpu {
	my $want = defined $ENV{SCALE_CPU} ? $ENV{SCALE_CPU} : 0;
	if ($want eq 'none' || $want eq '') {
		print "SCALE_CPU=none: leaving the scheduler to place the measurements\n";
		return;
	}
	$want =~ /\A[0-9]+\z/
		or die "SCALE_CPU must be a CPU number or 'none', not '$want'\n";

	my $before = cpus_allowed();
	unless (defined $before) {
		print "cannot read this process's CPU affinity, so the measurements "
		    . "are not pinned; on a hybrid CPU, start this under the "
		    . "platform's affinity tool\n";
		return;
	}
	#a list with no comma and no dash is one CPU, so someone has already pinned us
	if ($before !~ /[,\-]/) {
		printf "already pinned to CPU %s; keeping it\n", $before;
		return;
	}

	my $said = qx{taskset -pc $want $$ 2>&1};
	$said = '' unless defined $said;
	my $after = cpus_allowed();
	if (defined $after && $after eq $want) {
		printf "pinned to CPU %s (was %s); scale.py and scale.R pin to the "
		     . "same CPU when given the same SCALE_CPU\n", $after, $before;
	} else {
		$said =~ s/\s+/ /g;
		$said =~ s/\s+\z//;
		printf STDERR "could not pin to CPU %s, staying on %s%s\n",
			$want, $before, length($said) ? ": $said" : '';
	}
}

# Each run happens in a forked child that does nothing else.  benchmark.pl
# forks so that its memory figures mean something; here it is for a different
# reason: a timed loop in one process lets an earlier run leave the later ones
# a grown arena, a warmed allocator and a partly numified input, and those
# effects grow with n, which is exactly the axis being measured.  A child that
# starts from the parent's untouched heap every time cannot do that.
#
# Inside the child the call is made once untimed before the clock starts.  That
# is not politeness towards the cache: a freshly forked process has a
# copy-on-write address space, and the first dozen writes perl makes -- its
# stack, the eval context, the first temporaries -- each take a page fault that
# copies 4 KiB.  Measured, that is a fixed ~50 microseconds sitting on top of
# every reading, which at n = 1,000 is ten times the call itself and would draw
# a Perl line that looks flat up to n = 10,000 for reasons that have nothing to
# do with Stats::LikeR.  The untimed call pays it, and what is then measured is
# the steady-state cost -- the same quantity scale.py and scale.R measure.
#
# Nothing here weighs anything.  Memory is read in weigh_one(), in a process of
# its own, for the reason set out above it.
#
# A call faster than $target is repeated until the pair of clock readings spans
# $target and the total divided by the count, because Time::HiRes resolves
# microseconds and seq() at n = 1,000 does not take one.
#
# The report comes back down a pipe of its own rather than down the child's
# STDOUT, and the child's STDOUT is sent to the bit bucket, because some of the
# functions being timed are chatty -- write_table announces the file it wrote.
# Sharing one channel would splice that announcement into the timing, and
# leaving it connected to the terminal would put a few hundred lines of noise
# in the middle of the progress report and charge the write for it.

# One field of /proc/self/status, in bytes.  'VmRSS' is the resident set now,
# 'VmHWM' the largest it has been since the last reset.
sub proc_bytes {
	my ($field) = @_;
	open my $fh, '<', '/proc/self/status' or return undef;
	while (my $line = <$fh>) {
		return $1 * 1024 if $line =~ /^\Q$field\E:\s+(\d+)\s+kB/;
	}
	return undef;	#no such field: a kernel too old to report it
}

# Set VmHWM back to the resident set as it is now, so that the next reading of
# it is the peak of what happens in between and not of the whole process's life.
# 5 is CLEAR_REFS_MM_HIWATER_RSS, which is the only one of the five values this
# file takes that has no side effect beyond that -- 1 through 4 clear the
# soft-dirty and referenced bits on every PTE, which would cost a fault per page
# on the next touch and land in the timing.  Linux 4.0 and later; where the
# write is refused the caller falls back to the plain resident set.
sub reset_peak_rss {
	open my $fh, '>', '/proc/self/clear_refs' or return 0;
	my $ok = print {$fh} "5\n";
	close $fh or return 0;
	return $ok ? 1 : 0;
}

sub measure {
	my ($code, $input) = @_;

	pipe(my $from_child, my $to_parent) or die "pipe failed: $!\n";

	my $pid = fork();
	die "fork failed: $!\n" unless defined $pid;

	if (!$pid) {                                  # the child
		close $from_child;
		select((select($to_parent), $| = 1)[0]);  # _exit does not flush
		open my $saved_out, '>&', \*STDOUT or POSIX::_exit(1);
		open STDOUT, '>', File::Spec->devnull() or POSIX::_exit(1);

		# Every call is inside the eval, not only the first.  A die outside it
		# would end this child with nothing sent down the pipe, so the parent
		# could only say the child died, and the reason would reach the terminal
		# without the function and size it belongs to.
		my ($secs, $reps) = (0, 1);
		my $ok = eval {
			# untimed: page faults, allocator, page cache, and a broken call
			$code->($input);

			# A second untimed call, this one clocked, sizes the repeat count.
			# The first cannot: it carries the fork's page faults, so it reads
			# five to ten times high and would choose far too few repeats.
			my $cal = Time::HiRes::time();
			$code->($input);
			my $one = Time::HiRes::time() - $cal;

			$reps = $one > 0 ? int($target / $one) + 1 : $max_reps;
			$reps = $max_reps if $reps > $max_reps;
			my $start = Time::HiRes::time();
			$code->($input) for 1 .. $reps;
			$secs = (Time::HiRes::time() - $start) / $reps;
			1;
		};
		my $err = $ok ? '' : $@;
		$err =~ s/\s+/ /g;

		open STDOUT, '>&', $saved_out or POSIX::_exit(1);
		print {$to_parent} join("\t", $secs, $reps, $err), "\n";
		POSIX::_exit(0);
	}

	close $to_parent;
	my $line = <$from_child>;
	close $from_child;
	waitpid $pid, 0;
	return (undef, undef, 'the child died without reporting') unless defined $line;

	chomp $line;
	my ($secs, $reps, $err) = split /\t/, $line, 3;
	return ($secs, $reps, (defined $err && length $err) ? $err : undef);
}

# ---------------------------------------------------------------------------
# 5a. Weighing one call, in a process of its own
# ---------------------------------------------------------------------------
# What the memory figure is: how far the resident set rose while one call ran.
# VmHWM is reset to the current VmRSS just before it and read again just after,
# so the window holds the call and nothing else -- not the fork, not the build,
# not the report.  It contains the memory the result holds, plus whatever the
# call allocated and freed along the way, plus the copy-on-write copies of any
# input the call writes to; reading a column as a number caches the conversion
# in the SV, which dirties its page.  It is page-granular, so a call that
# allocates less than a page reads as zero.
#
# It is the peak and not the difference between two resident sets, because a
# difference cannot see anything the call gave back before it returned, and
# glibc hands a block above its 128 KiB mmap threshold straight back to the
# kernel on free.  That is not a rounding error, it is most of the answer.  The
# same three calls read either way:
#
#     n            1,000      10,000     100,000    1,000,000
#     median rss    4096       77824       65536        65536
#            hwm    4096       77824      335872      7708672
#     cor    rss   12288      196608       65536        65536
#            hwm   12288      196608     1253376     15507456
#     rank   rss   49152      643072     4284416     44511232
#            hwm   49152      643072     5451776     61214720
#
# Below the threshold the two agree exactly.  Above it the difference flattens
# at 64 KiB and stays there over two more decades, so median() and cor() would
# be drawn as O(1) in memory when both copy their input.  The peak also makes
# this the same *kind* of quantity the other two languages report --
# tracemalloc's high-water mark in scale.py, gc()'s "max used" in scale.R.
#
# Why a whole process, and not the child measure() already forks.  A resident
# set only rises when a call makes the process ask the kernel for pages it does
# not have, so an allocation that fits in the heap the process is already
# holding does not register at all.  Perl hands freed memory back to its own
# arenas rather than to the OS, so a parent that has built and dropped one rung
# of the ladder leaves every child it forks afterwards enough slack to swallow
# the next.  The same rank() call, same size, weighed in a child of a parent
# that had just freed a large array and of one that had not:
#
#     n          parent tight   parent with freed heap
#     1,000            122880                        0
#     3,000                 0                        0
#     10,000                0                        0
#     30,000                0                        0
#
# The right-hand column is not a measurement of rank(), it is a measurement of
# what the ladder happened to free beforehand, and it is what drew rank() flat
# along the floor to n = 3,000 and then straight up to 786 kB at n = 10,000.
# Forcing every allocation through mmap (MALLOC_MMAP_THRESHOLD_=4096) does not
# rescue it: perl hands out SVs from arenas it allocates in chunks, so malloc
# never sees the individual allocations and n = 3,000 still read 0.
#
# A process that has just started has no slack, which is the left-hand column,
# so each reading is taken in one -- built fresh, one call, gone.  What that
# costs is the input built a second time, once per (function, size) rather than
# once per (figure, size), plus a perl startup with the module loaded.  Both
# measured here: startup 0.040 s, and the builders 0.000 s (vector, n = 1,000)
# to 0.590 s (frame, n = 300,000), which comes to about 20 s over the whole
# ladder against a stage that runs for hours.
#
# One reading per (function, size), not one per run: the runs exist to average
# a stopwatch, and this is not one.  scale.py and scale.R weigh once per cell
# for the same reason.
#
# The warm-up call is what the fresh process costs instead of a floor
# subtraction.  The first call into the module in a new address space faults in
# its code and its arenas -- 544,768 bytes on this build, the same figure at
# n = 1,000 and at n = 100,000, which is what gives it away as apparatus rather
# than algorithm.  A call on a hundred-element input pays it before the peak is
# reset, and leaves behind slack of its own that is two to four decades below
# what is weighed next.
sub weigh_one {
	my ($figure, $group, $name, $n) = @_;
	my $b = $bench_by_name{$figure} && $bench_by_name{$figure}{$group}
	     && $bench_by_name{$figure}{$group}{$name}
		or die "--weigh: no $group benchmark '$name' in figure '$figure'\n";

	# Everything up to the answer goes to the bit bucket: the parent reads this
	# process's STDOUT, and write_table announces the file it wrote.
	open my $saved_out, '>&', \*STDOUT or die "cannot save STDOUT: $!\n";
	open STDOUT, '>', File::Spec->devnull() or die "cannot open devnull: $!\n";

	my $builder = $build{ $builder_for{$figure} };
	my $warm    = $builder->($warm_n);
	my $input   = $builder->($n);

	eval { $b->{code}->($warm) };	#pays the module's first call in this process

	# The first proc_bytes() allocates the handle and its buffer and costs
	# ~300 KiB of its own, so it is spent before the peak is reset rather than
	# inside the window.
	proc_bytes('VmRSS');
	my $peak   = reset_peak_rss();
	my $before = proc_bytes('VmRSS');
	my $ok     = eval { $b->{code}->($input); 1 };
	my $after  = proc_bytes($peak ? 'VmHWM' : 'VmRSS');

	# The io builder names its write_table targets after $$, which here is this
	# process and not the measure stage whose cleanup removes them, so they go
	# now or they are left in $dir, one pair per weighing.
	if (ref $input eq 'HASH') {
		for my $out (grep { defined } @$input{qw(out out_xlsx)}) {
			unlink $out if -f $out;
		}
	}

	open STDOUT, '>&', $saved_out or die "cannot restore STDOUT: $!\n";
	# The parent records a failed weighing as NA, so the reason is said here or
	# nowhere.
	print STDERR "--weigh: $group $name at n=$n died: $@" unless $ok;
	print +($ok && defined $before && defined $after ? $after - $before : ''), "\n";
	return;
}

# The parent side: run this file again with --weigh and read back the one
# number it prints.  @INC is passed through as -I arguments because --measure
# is always run against a build that is not installed, and a re-exec that lost
# "-Iblib/arch -Iblib/lib" would weigh whatever Stats::LikeR is on the system.
# The list form of open keeps the shell out of it, which matters: half these
# names hold spaces and parentheses.
my @weigh_inc = map { "-I$_" } grep { !ref } @INC;

sub weigh_in_new_process {
	my ($figure, $group, $name, $n) = @_;
	my @cmd = ($^X, @weigh_inc, $0, '--weigh', $figure, $group, $name, $n);
	open my $fh, '-|', @cmd or do {
		warn "cannot weigh $group $name at n=$n: $!\n";
		return undef;
	};
	my $line = <$fh>;
	close $fh;
	return undef unless defined $line;
	chomp $line;
	return length $line ? $line : undef;
}

# ---------------------------------------------------------------------------
# 6. The --measure stage
# ---------------------------------------------------------------------------
my $perl_tsv = 'perl_scaling.tsv';

sub measure_all {
	my @results;
	my %too_slow; # bench_id => 1 once it exceeds $cap, or once it fails

	# Whether there is a resident set to read at all.  Where there is not --
	# macOS, the BSDs, Windows, a kernel too old to report the field -- no
	# weighing process is started, so the cost of asking is skipped along with
	# the answer and the column comes out NA throughout.  There is no floor to
	# subtract: weigh_one() puts nothing but the call itself inside the window.
	my $can_weigh = defined proc_bytes('VmRSS');
	print "cannot read this process's resident set, so the RAM column is NA "
	    . "throughout; /proc/self/status is what supplies it\n"
		unless $can_weigh;

	# Grouped by figure, then by size, so each input is built once and every
	# benchmark that wants it is measured before it is thrown away.  The
	# 1,000,000 element frames are large enough that holding two ladders' worth
	# at once is worth avoiding.
	my %by_figure;
	push @{ $by_figure{ $_->{figure} } }, $_ for @benchmarks;

	foreach my $figure (@figure_order) {
		my $list = $by_figure{$figure} or next;

		foreach my $n (@{ $ladder{$figure} }) {
			my @todo = grep { !$too_slow{ bench_id($_) } } @$list;
			next unless @todo;

			my $input = $build{ $builder_for{$figure} }->($n);
			foreach my $b (@todo) {
				my $id = bench_id($b);
				my ($slowest, $reps_used, $failed) = (0, 0, 0);
				for my $run (0 .. $runs - 1) {
					my ($secs, $reps, $err) = measure($b->{code}, $input);
					if (defined $err) {
						# Report it once and stop trying this function at every
						# larger size too: a call that dies at n = 1,000 is not
						# going to start working at n = 1,000,000.
						printf STDERR "%s at n=%d: %s\n", $id, $n, $err;
						$too_slow{$id} = 1;
						$failed = 1;
						# The runs before this one are already in @results
						# without their bytes column, which would leave the .tsv
						# ragged; a cell where the call died is not a
						# measurement, so they go.
						splice @results, -$run if $run;
						last;
					}
					$slowest   = $secs if $secs > $slowest;
					$reps_used = $reps;
					push @results, [ $figure, $b->{name}, $b->{call}, $n, $run,
					                 $secs ];
				}
				next if $failed;

				# One weighing for the whole cell, in a process of its own, and
				# the same figure goes on each of the runs' rows: the column
				# has to line up with the seconds column row for row, and it is
				# the same call at the same size each time.  The language and
				# version columns go on with it, after the bytes, which is
				# where they sit in the header.
				my $bytes = $can_weigh
					? weigh_in_new_process($figure, $b->{group}, $b->{name}, $n)
					: undef;
				push @$_, (defined $bytes ? $bytes : 'NA'), $b->{group},
					$group_version{ $b->{group} }
					for @results[ -$runs .. -1 ];

				printf "%-9s %-30s n=%-8d %.6f s %9s%s\n", $figure, $id,
					$n, $slowest,
					defined $bytes ? human_bytes($bytes) : '',
					$reps_used > 1 ? " (x$reps_used)" : '';
				$too_slow{$id} = 1 if $slowest > $cap;
			}
			undef $input;
		}
	}

	# Anything the cap stopped is worth saying out loud: a curve that ends early
	# is not the same as a curve that was never measured, and the plot cannot
	# tell you which one you are looking at.
	if (%too_slow) {
		printf "Stopped early (a run exceeded %g s, or it failed): %s\n",
			$cap, join(', ', sort keys %too_slow);
	}

	# clean up the write_table targets
	for my $out (File::Spec->catfile($dir, "out.perl.$$.tmp"),
	             File::Spec->catfile($dir, "out.perl.$$.xlsx")) {
		unlink $out if -f $out;
	}

	# 'bytes' is how far the resident set rose above its baseline during one
	# call, as weigh_one() takes it, and 'NA' where this platform has no
	# /proc/self/status to read it from.  scale.py and scale.R write the same
	# first seven columns, each weighing the call the way its own language can
	# -- tracemalloc's peak and gc()'s max-used -- so the RAM panels compare the
	# three the way the benchmark.* trio already does.  Their eighth is the
	# version; this file has one more before it, 'language', because it is the
	# only one of the three that holds more than one group's lines.
	write_table(
		[ [ 'figure', 'function', 'call', 'n', 'run', 'seconds', 'bytes',
		    'language', 'version' ],
		  @results ],
		$perl_tsv,
		sep         => "\t",
		'row_names' => 0,
	);
	printf "Done. %d measurements written to %s\n", scalar @results, $perl_tsv;
}

# ---------------------------------------------------------------------------
# 7. Axis labelling and curve fitting
# ---------------------------------------------------------------------------
# Both axes carry log10 values and are relabelled with the units they stand
# for, so a reader never has to do the arithmetic.
sub log10 { return log($_[0]) / log(10) }

# 1000 -> 1k, 1e6 -> 1M: the row counts are round numbers, and "1M" is easier
# to land on than "1e+06".
sub count_label {
	my ($e) = @_;
	return sprintf('%gM', 10 ** ($e - 6)) if $e >= 6;
	return sprintf('%gk', 10 ** ($e - 3)) if $e >= 3;
	return sprintf('%g', 10 ** $e);
}

# -6 -> 1us, -3 -> 1ms, 0 -> 1s.  ASCII only: these strings are pasted into a
# generated python file whose encoding is not ours to assume, and "us" costs
# nothing that a mu would buy.
sub time_label {
	my ($e) = @_;
	return sprintf('%gs',  10 ** $e)        if $e >= 0;
	return sprintf('%gms', 10 ** ($e + 3))  if $e >= -3;
	return sprintf('%gus', 10 ** ($e + 6))  if $e >= -6;
	return sprintf('%gns', 10 ** ($e + 9));
}

# 0 -> 1B, 3 -> 1kB, 6 -> 1MB.  Decimal prefixes, not binary ones: the axis is
# ruled in decades of ten, so the tick at 6 stands for 10**6 bytes and calling
# it "1MiB" would be off by five per cent.  Below a byte there is nothing
# sensible to name, and nothing to name it for -- the readings are page
# granular -- so those ticks keep their power of ten.
sub byte_label {
	my ($e) = @_;
	return sprintf('%gGB', 10 ** ($e - 9)) if $e >= 9;
	return sprintf('%gMB', 10 ** ($e - 6)) if $e >= 6;
	return sprintf('%gkB', 10 ** ($e - 3)) if $e >= 3;
	return sprintf('%gB',  10 ** $e)       if $e >= 0;
	return sprintf('1e%dB', $e);
}

# The same units for the progress report, which prints a count rather than an
# exponent: "4.00 MB", and a bare "0 B" for a call whose peak never rose a whole
# page above where it started -- the granularity the reading comes at.
sub human_bytes {
	my ($b) = @_;
	return sprintf('%.2f GB', $b / 1e9) if $b >= 1e9;
	return sprintf('%.2f MB', $b / 1e6) if $b >= 1e6;
	return sprintf('%.2f kB', $b / 1e3) if $b >= 1e3;
	return sprintf('%d B', $b);
}

# Matplotlib::Simple quotes a title for you only when it holds no comma and no
# apostrophe, and half of these titles hold both -- "read_table (csv, mixed)".
# Quote them here rather than relying on that.
sub pyq {
	my ($s) = @_;
	$s =~ s/'/\\'/g;
	return "'$s'";
}

# Ordinary least squares of log10(seconds) on log10(n), over the mean of the
# runs at each size.  Two of them are reported: over every size, and over the
# largest three, because the small-n end of most of these curves is flat -- it
# is measuring per-call overhead, not the algorithm -- and averaging that in
# understates the exponent.  The tail is the one to quote.
sub fit_slope {
	my ($points) = @_;                      # [ [log10 n, log10 seconds], ... ]
	return undef if @$points < 2;
	my ($sx, $sy, $sxx, $sxy) = (0, 0, 0, 0);
	foreach my $p (@$points) {
		$sx  += $p->[0];
		$sy  += $p->[1];
		$sxx += $p->[0] * $p->[0];
		$sxy += $p->[0] * $p->[1];
	}
	my $k    = scalar @$points;
	my $den  = $k * $sxx - $sx * $sx;
	return undef if $den == 0;
	return ($k * $sxy - $sx * $sy) / $den;
}

# ---------------------------------------------------------------------------
# 8. The --plot stage
# ---------------------------------------------------------------------------
# One image per figure -- scaling.vector.svg, scaling.transform.svg,
# scaling.sets.svg, scaling.io.svg, scaling.frame.svg, all under $svg_dir -- and
# one panel per function inside it, with Stats::LikeR, Python and R drawn
# together, and List::Util and Stats::LikeR's flat-list form as well in the
# three panels they have a counterpart for.  scaling.sets.svg is Stats::LikeR
# against List::Compare alone.  Each legend entry carries the version
# its rows were measured under.
#
# The panels are Matplotlib::Simple's "wide" plot type, which is what these
# measurements want: every one of the seven runs is drawn as a faint line, the
# mean of the runs as a solid one, and one standard deviation either side as a
# translucent ribbon.  Seven lines per language per panel would be a thicket,
# and the mean alone would hide the run-to-run spread -- which on a hybrid
# P-core/E-core CPU is a factor of two and is the first thing you need to see
# before believing any small difference between two languages.
#
# Both axes are logged by hand rather than with set_xscale('log'), for two
# reasons that both come from how "wide" builds its ribbon.  It interpolates
# each run onto 101 points spaced evenly across the group's x range: on a raw
# n axis running to a million, that leaves about one point in the whole first
# decade, so the left-hand third of a log-scaled panel would be a straight
# guess between two samples.  And it takes the mean and standard deviation of
# the raw y, so a ribbon around a 4-microsecond mean reaches below zero and
# falls off the bottom of a log axis entirely.  Feeding it log10 values makes
# the interpolation grid uniform in the space the picture is actually drawn in,
# and makes the ribbon a multiplicative band, which is the right shape for a
# spread that is proportional rather than absolute.  The ticks are then
# relabelled with real units, so nothing about the axis reads as a logarithm.
#
# What to look for: the slope is the exponent.  A flat line is O(1), 45 degrees
# is O(n), steeper than that is worse than linear, and a line that bends upward
# at the right-hand end is an algorithm changing behaviour once the data stops
# fitting in cache.  A constant vertical gap between two languages is per-call
# overhead if it closes as n grows, and per-element cost if it does not.  Each
# panel says how many times faster or slower, or lighter or heavier,
# Stats::LikeR is than each other line at the largest size both reached; see
# ratio_notes().  The fitted exponents are printed at the end and written to
# scaling.slopes.tsv.

# The three files.  A file that is not there is skipped with a warning rather
# than being fatal: one language's curves are still worth looking at.  'group'
# is the line every row of the file belongs to unless the file has a language
# column to say otherwise, which perl_scaling.tsv does and the other two do not.
my $svg_dir = 'svg';	# every image goes here; the .tsv files stay beside this script

my @sources = (
	{ file => $perl_tsv,            group => 'Stats::LikeR' },
	{ file => 'python_scaling.tsv', group => 'Python'       },
	{ file => 'r_scaling.tsv',      group => 'R'            },
);

# Every line a panel can carry, in the order they are named in a title.
my @groups = (
	{ group => 'Stats::LikeR',        color => 'blue'        },
	{ group => 'Stats::LikeR (list)', color => 'deepskyblue' },
	# the frame shapes filter and transpose are also timed on
	{ group => 'Stats::LikeR (AoA)',  color => 'navy'           },
	{ group => 'Stats::LikeR (AoH)',  color => 'darkcyan'       },
	{ group => 'Stats::LikeR (HoA)',  color => 'cornflowerblue' },
	{ group => 'Stats::LikeR (HoH)',  color => 'slategray'      },
	{ group => 'List::Util',          color => 'purple'      },
	{ group => 'List::Compare',       color => 'darkorange'  },
	{ group => 'Python',       color => 'green'  },
	{ group => 'R',            color => 'red'    },
);
my %group_color = map { $_->{group} => $_->{color} } @groups;

# What the two images per figure measure.  Both are drawn from the same rows of
# the same .tsv files -- the same figures, panels, languages, runs and sizes --
# and differ only in which column supplies y, so a curve in one has its
# counterpart in the same panel of the other.
#
# 'floor' is the smallest y the axis can show.  Nothing is quantised away in
# the timing, so a non-positive reading there is a bug and is dropped; the
# resident set is reported in whole pages, so a call that allocates less than
# one reads as zero, which is a statement about the resolution rather than a
# claim that nothing was allocated.  Those are drawn at one page and counted,
# so that a line lying flat along the bottom of a RAM panel is recognisably at
# the floor rather than measured there.
my $page_bytes = eval { POSIX::sysconf(POSIX::_SC_PAGESIZE()) } || 4096;

my @quantities = (
	{ key      => 'seconds',
	  suffix   => '',                      # scaling.vector.svg
	  measures => 'seconds per call',
	  ylabel   => 'seconds per call',
	  tick     => \&time_label,
	  better   => 'faster',                # the ratio note when LikeR is lower
	  worse    => 'slower',                # ... and when it is higher
	  floor    => 0 },
	{ key      => 'bytes',
	  suffix   => '.ram',                  # scaling.vector.ram.svg
	  measures => 'resident memory per call',
	  ylabel   => 'bytes per call',
	  tick     => \&byte_label,
	  better   => 'less RAM',
	  worse    => 'more RAM',
	  floor    => $page_bytes },
);

# How many times faster or slower (or lighter or heavier) Stats::LikeR is than
# each other line in one panel, as [ color, text ] pairs in @groups order.
#
# The comparison is at the largest size both lines measured, not averaged
# over the ladder: the small-n end is per-call overhead, and the large end is
# what a user with real data meets, which is the same reason the "tail" slope
# is the one to quote.  The size is in the note, since R or Python may have hit
# SCALE_CAP below the top of the ladder and then the size differs by line.
#
# A mean at the floor is a resolution limit, not a reading, so a ratio with a
# floored side is a bound and says so with ">"; both at the floor says nothing
# about which is smaller, and is reported as that.  Stats::LikeR's own
# flat-list form is not another package, and is left out.
sub ratio_notes {
	my ($mean, $q) = @_;
	my $mine = $mean->{'Stats::LikeR'} or return [];
	my @notes;
	foreach my $g (@groups) {
		my $group = $g->{group};
		next if $group =~ /^Stats::LikeR/;
		my $theirs = $mean->{$group} or next;
		my ($n) = sort { $b <=> $a } grep { exists $mine->{$_} } keys %$theirs;
		next unless defined $n;
		my ($ours, $other) = ($mine->{$n}, $theirs->{$n});
		next unless $ours > 0 && $other > 0;
		# From $n itself, not count_label(log10($n)): log10(1e6) is
		# 5.999999999999999, which count_label prints as "1000k".
		my $at = $n >= 1e6 ? sprintf('%gM', $n / 1e6)
		       : $n >= 1e3 ? sprintf('%gk', $n / 1e3)
		       :             sprintf('%g',  $n);
		my ($ours_floor, $other_floor) =
			map { $q->{floor} > 0 && $_ <= $q->{floor} } $ours, $other;
		my $text;
		if ($ours_floor && $other_floor) {
			$text = "Stats::LikeR and $group both under a page at $at";
		} else {
			my $r     = $other / $ours;	# > 1: Stats::LikeR is the lower line
			my $times = $r >= 1 ? $r : 1 / $r;
			my $word  = $r >= 1 ? $q->{better} : $q->{worse};
			# Within 10% either way is inside the run-to-run spread these
			# ribbons show, so it is not called a win.
			if ($times < 1.1) {
				$text = "about the same as $group at $at";
			} else {
				my $bound = ($ours_floor || $other_floor) ? '>' : '';
				# Two significant figures: the runs spread by more than that,
				# so "11441x" would claim a precision the plot does not have.
				my $mag = 10 ** (POSIX::floor(log10($times)) - 1);
				my $shown = $times < 10 ? sprintf('%.1f', $times)
				          : sprintf('%.0f', $mag * sprintf('%.0f', $times / $mag));
				$text = sprintf '%s%sx %s than %s at %s', $bound, $shown,
					$word, $group, $at;
			}
		}
		push @notes, [ $g->{color}, $text ];
	}
	return \@notes;
}

# One image: every panel of one figure, for one quantity.  Everything that
# differs between the seconds and the RAM version of a figure is in $q; the
# rest of this is the same picture drawn twice.
#
#   $series->{$figure}{$function}{$group}{$run} = [ [n, y], ... ]
#
# $label maps a group to what its legend entry says, which is the group with
# the version it was measured at.  Slope rows are pushed onto $slope_rows
# rather than returned, so that the two calls fill one table.
sub draw_figure_set {
	my ($series, $panel_order, $label, $q, $slope_rows) = @_;

	my $floored = 0;	#readings drawn at the floor rather than where measured
	my %label_color = map { $label->{ $_->{group} } => $_->{color} } @groups;

	foreach my $figure (@figure_order) {
		next unless $series->{$figure};

		my (@plots, $lo_x, $hi_x, $lo_y, $hi_y, %group_seen);

		foreach my $fn (@{ $panel_order->{$figure} }) {
			my %data;
			my %mean;	# $mean{$group}{$n}: mean over runs, floor applied

			foreach my $group (map { $_->{group} } @groups) {
				my $group_runs = $series->{$figure}{$fn}{$group} or next;

				# One faint line per run: the x of that line is the size ladder
				# and the y is that run's reading at each size.
				foreach my $run (sort { $a <=> $b } keys %$group_runs) {
					my @pts = sort { $a->[0] <=> $b->[0] } @{ $group_runs->{$run} };
					next unless @pts;
					my (@x, @y);
					foreach my $p (@pts) {
						my $v = $p->[1];
						if ($v < $q->{floor}) {
							# On the seconds axis $floor is zero, so this is
							# only reached by a reading of exactly zero -- none
							# has ever been seen, the repeat loop in the three
							# scripts exists so that no reading sits at the
							# clock's resolution, but one would take the whole
							# panel with it.  On the bytes axis it is the
							# ordinary case at small n.
							next if $q->{floor} <= 0;
							$v = $q->{floor};
							$floored++;
						}
						push @x, log10($p->[0]);
						push @y, log10($v);
					}
					next unless @x;
					# keyed by the legend text, because that is what "wide"
					# labels each group with
					push @{ $data{ $label->{$group} } }, [ \@x, \@y ];
					$group_seen{$group} = 1;

					for my $v (@x) {
						$lo_x = $v if !defined $lo_x || $v < $lo_x;
						$hi_x = $v if !defined $hi_x || $v > $hi_x;
					}
					for my $v (@y) {
						$lo_y = $v if !defined $lo_y || $v < $lo_y;
						$hi_y = $v if !defined $hi_y || $v > $hi_y;
					}
				}

				# the exponent, from the mean over runs at each size.  The same
				# floor applies: a function that allocates nothing at any size
				# has a flat memory curve, and fitting the clamped readings says
				# so with a slope of zero, where dropping them would leave
				# nothing to fit and report the function as unmeasured.
				my (%sum, %count);
				foreach my $run (keys %$group_runs) {
					foreach my $p (@{ $group_runs->{$run} }) {
						my $v = $p->[1];
						$v = $q->{floor} if $v < $q->{floor};
						$sum{ $p->[0] }   += $v;
						$count{ $p->[0] } += 1;
					}
				}
				$mean{$group}{$_} = $sum{$_} / $count{$_} for keys %sum;
				my @means = map { [ log10($_), log10($sum{$_} / $count{$_}) ] }
				            grep { $sum{$_} > 0 }
				            sort { $a <=> $b } keys %sum;
				next unless @means;
				my @tail = @means > 3 ? @means[ -3 .. -1 ] : @means;
				my $all  = fit_slope(\@means);
				my $tail = fit_slope(\@tail);
				push @$slope_rows, [
					$figure, $fn, $group, $q->{key}, scalar @means,
					defined $all  ? sprintf('%.3f', $all)  : 'NA',
					defined $tail ? sprintf('%.3f', $tail) : 'NA',
				];
			}

			next unless %data;
			push @plots, {
				'plot_type' => 'wide',
				data        => \%data,
				color       => { map { $_ => $label_color{$_} } keys %data },
				title       => pyq($fn),
				ratios      => ratio_notes(\%mean, $q),
			};
		}

		next unless @plots;

		# Ticks: whole decades only, on both axes, bracketing the data.
		# Positions and labels go in one set_xticks(ticks, labels) call rather
		# than in set_xticks followed by set_xticklabels, because
		# Matplotlib::Simple emits its axes methods in the order they appear in
		# its own @ax_methods list -- where set_xticklabels comes first -- and
		# labelling before the locator is set is how you get a tick labelled 100
		# on an axis that starts at 1000.  The nudge is not cosmetic:
		# log(1000)/log(10) is 2.9999999999999996, so a bare floor() puts a tick
		# labelled "100" on an axis whose smallest sample is a thousand rows.
		my $eps = 1e-9;
		my @xt = (POSIX::floor($lo_x + $eps) .. POSIX::ceil($hi_x - $eps));
		my @yt = (POSIX::floor($lo_y + $eps) .. POSIX::ceil($hi_y - $eps));
		my $xticks = '[' . join(',', @xt) . '], ['
			. join(',', map { pyq(count_label($_)) } @xt) . ']';
		my $yticks = '[' . join(',', @yt) . '], ['
			. join(',', map { pyq($q->{tick}->($_)) } @yt) . ']';

		# Only the outermost panels get axis labels; four columns of "rows" and
		# four of whatever this quantity is called is noise, and the ticks already
		# say what the units are.
		my $ncols = @plots >= 8 ? 4 : (@plots >= 3 ? 3 : scalar @plots);
		for my $i (0 .. $#plots) {
			$plots[$i]{set_xticks} = $xticks;
			$plots[$i]{set_yticks} = $yticks;
			$plots[$i]{xlabel} = pyq('rows / elements')
				if $i >= @plots - $ncols;
			$plots[$i]{ylabel} = pyq($q->{ylabel})
				if $i % $ncols == 0;
			# One legend is enough for a whole figure, and "wide" draws its own
			# in every panel it is left on for.
			$plots[$i]{'show_legend'} = 0 if $i > 0;
			# "best" would put it in the top-left corner the ratio notes below
			# take, which on log-log axes is where rising curves leave room.
			$plots[$i]{legend} = "loc='lower right'" if $i == 0;

			# The ratio notes, one line per comparison in that line's color,
			# stacked down from the top-left corner, which is where an O(n)
			# curve on log-log axes leaves room.  Placed in data coordinates
			# because Matplotlib::Simple writes "axN.text(...)" with no way to
			# name axN's own transAxes; set_yticks spans the data, so the tick
			# range is the panel's corner.  Every panel of a figure shares the
			# ticks and the size, so one step in log units is one line height
			# everywhere in it.
			my $notes = delete $plots[$i]{ratios};
			next unless @$notes;
			my $xspan = ($xt[-1] - $xt[0]) || 1;
			my $yspan = ($yt[-1] - $yt[0]) || 1;
			my $step  = $yspan * 0.085;	# measured: clears 7.5 pt text at scaley 1.6
			$plots[$i]{text} = [ map {
				sprintf "%s, %s, %s, color='%s', ha='left', va='top', "
				      . "fontsize=7.5, bbox=dict(facecolor='white', alpha=0.75, "
				      . "edgecolor='none', pad=0.5)",
					$xt[0] + 0.03 * $xspan,
					$yt[-1] - 0.03 * $yspan - $_ * $step,
					pyq($notes->[$_][1]), $notes->[$_][0];
			} 0 .. $#$notes ];
		}
		# The languages are named from the ones this figure actually drew rather
		# than from @groups, because a .tsv written before the bytes column
		# existed contributes to the seconds image and not to the RAM one, and a
		# title promising three comparisons over two lines is a lie the reader
		# has no way to check.
		my @langs = grep { $group_seen{$_} } map { $_->{group} } @groups;
		$plots[0]{suptitle} = pyq(sprintf '%s -- %s, %s',
			$figure_title{$figure}, $q->{measures}, join(' vs ', @langs));

		my $out = File::Spec->catfile($svg_dir, "scaling.$figure$q->{suffix}.svg");
		Matplotlib::Simple::plt(
			'output_file' => $out,
			ncols         => $ncols,
			scalex        => 2.4,
			scaley        => 1.6,
			p             => \@plots,
		);
		printf "%s: %d panels\n", $out, scalar @plots;
	}

	printf "%d %s readings were at or below %s and are drawn there\n",
		$floored, $q->{key}, human_bytes($q->{floor}) if $floored;
}

# The version of the python3 on PATH, as platform.python_version() gives it --
# the same call scale.py writes into its version column -- or undef if there is
# no python3 or it will not say.  List-form pipe open, so no shell is involved.
sub current_python_version {
	my $kid;
	{
		no warnings 'exec';	# a missing python3 is reported by the caller, not as a fatal warning
		open $kid, '-|', 'python3', '-c',
			'import platform; print(platform.python_version())'
			or return undef;
	}
	my $v = <$kid>;
	close $kid or return undef;
	return undef unless defined $v;
	chomp $v;
	return $v =~ /^\d+(?:\.\d+)+\S*$/ ? $v : undef;
}

sub plot_all {
	# require does not run import(), so plt is never installed into main and is
	# called below by its full name.  That is the point: a "use" at the top of
	# the file would make --measure -- the stage that takes hours -- fail at
	# startup on a machine with no plotting stack.
	require Matplotlib::Simple;
	File::Path::make_path($svg_dir) unless -d $svg_dir;

	# $series{$quantity}{$figure}{$function}{$group}{$run} = [ [n, y], ... ]
	# $panel_order{$figure} keeps first-appearance order, so the panels come out
	# in the order --measure took them rather than in hash order.  It is shared
	# by both quantities, so the RAM image lays its panels out exactly as the
	# seconds image does even where a language is missing from one of them.
	# $versions{$group}{$version} counts the rows that named it; see %label below.
	my (%series, %panel_order, %seen_panel, %versions);

	foreach my $src (@sources) {
		unless (-f $src->{file}) {
			warn "$src->{file} is not there; skipping $src->{group}\n";
			next;
		}

		my $tab = read_table($src->{file}, sep => "\t", 'output_type' => 'hoa');
		my $rows = @{ $tab->{function} };

		# A file written before the bytes column existed is still worth drawing:
		# it fills its share of the seconds image and is simply absent from the
		# RAM one.  Say so once rather than leaving an empty panel unexplained.
		my @have = grep { exists $tab->{ $_->{key} } } @quantities;
		warn "$src->{file} has no 'bytes' column, so $src->{group} is missing "
		   . "from the RAM panels; rerun its measurement stage to add one\n"
			unless grep { $_->{key} eq 'bytes' } @have;

		for my $i (0 .. $rows - 1) {
			my $figure = $tab->{figure}[$i];
			my $fn     = $tab->{function}[$i];
			my $group  = $tab->{language} ? $tab->{language}[$i] : $src->{group};
			die "$src->{file} row ", $i + 2, ": no colour for language '$group'; "
			  . "add it to \@groups\n" unless $group_color{$group};
			# A file written before the version column existed has none to
			# give, and its lines are labelled with the group alone.
			my $v = $tab->{version} ? $tab->{version}[$i] : undef;
			$versions{$group}{$v}++ if defined $v && length $v && $v ne 'NA';
			push @{ $panel_order{$figure} }, $fn unless $seen_panel{$figure}{$fn}++;
			foreach my $q (@have) {
				my $y = $tab->{ $q->{key} }[$i];
				# 'NA' is what all three write where the platform could not
				# weigh the call, and read_table hands it back as that literal
				# string -- na.strings is off by default -- so every y is
				# screened before it is logged rather than trusted to be a
				# number.
				next unless defined $y && Scalar::Util::looks_like_number($y);
				push @{ $series{ $q->{key} }{$figure}{$fn}{$group}
				               { $tab->{run}[$i] } },
					[ $tab->{n}[$i], $y ];
			}
		}
	}

	die "no *_scaling.tsv found; run --measure, scale.py and scale.R first\n"
		unless %series;

	# "Python 3.14.2", "R 4.6.1".  One file is one run of one program, so a
	# group should only ever have one version; if a file was stitched together
	# from runs under two, the legend names both rather than picking one, and
	# says so here.
	my %label;
	foreach my $group (map { $_->{group} } @groups) {
		my @v = sort keys %{ $versions{$group} || {} };
		$label{$group} = @v ? "$group " . join('/', @v) : $group;
		warn "$group was measured under more than one version: @v\n" if @v > 1;
	}

	# Python's line is labeled with the version of the python3 on PATH now,
	# not the one python_scaling.tsv recorded: the maintainer's choice
	# (2026-11-30), so the images name the Python in current use.  python3 is
	# what the header says to run scale.py with, so the two agree whenever
	# scale.py has been re-run since the last upgrade; when they differ the
	# label names a Python that did not take the timings, and this says so.
	if (exists $versions{Python}) {
		my $now = current_python_version();
		if (defined $now) {
			my @was = sort keys %{ $versions{Python} };
			print "python_scaling.tsv was measured under Python @was; "
			    . "labeling it $now, the python3 on PATH now\n"
				if "@was" ne $now;
			$label{Python} = "Python $now";
		} else {
			warn "could not ask python3 for its version; Python's legend "
			   . "keeps the one in python_scaling.tsv\n";
		}
	}

	my @slope_rows;
	foreach my $q (@quantities) {
		next unless $series{ $q->{key} };
		draw_figure_set($series{ $q->{key} }, \%panel_order, \%label, $q,
			\@slope_rows);
	}

	# "tail" is the slope over the largest three sizes and is the number to
	# quote; "all" includes the flat, overhead-dominated left-hand end of every
	# curve and is only there to show how much of the panel that end takes up.
	# On the bytes rows the exponent reads the same way -- 0 is a function whose
	# footprint does not grow with its input, 1 is one that returns as much as
	# it is given -- and the two rows for one function are the interesting pair:
	# a call that is linear in time and flat in memory is streaming its input.
	write_table(
		[ [ 'figure', 'function', 'language', 'quantity', 'sizes',
		    'slope.all', 'slope.tail' ],
		  @slope_rows ],
		'scaling.slopes.tsv',
		sep         => "\t",
		'row_names' => 0,
	);

	printf "%-9s %-30s %-19s %-8s %6s %6s\n",
		'figure', 'function', 'language', 'quantity', 'all', 'tail';
	printf "%-9s %-30s %-19s %-8s %6s %6s\n", @$_[0 .. 3], @$_[5, 6]
		for @slope_rows;
}

# ---------------------------------------------------------------------------
# 9. Run the requested stages
# ---------------------------------------------------------------------------
# --weigh first and alone: it is one reading for one call, started by
# --measure, and it must not draw or measure anything else.  Its four
# arguments are positional -- figure, group, function name, n -- because a function
# name like "read_table (csv, mixed)" is nobody's idea of an option value.
if ($do_weigh) {
	@ARGV == 4 or die "--weigh takes a figure, a group, a function name and an n\n";
	weigh_one(@ARGV);
	exit 0;
}

# --plot needs matplotlib in the Python that Matplotlib::Simple runs, and is the
# last stage: without this check a default run would spend hours in --measure
# and only then find out.  The interpreter is asked of Matplotlib::Simple itself
# (python3, or $MATPLOTLIB_SIMPLE_PYTHON), so the probe is the Python that will
# draw.
#
# Both questions are asked from a child perl rather than by loading
# Matplotlib::Simple here, because loading it installs Devel::Confess's global
# $SIG{__DIE__} and grows the heap, and --measure in this same process must not
# time or weigh anything under either.  List-form system() and pipe open, so a
# path with spaces is not split by a shell.
if ($do_plot) {
	my $ask = 'require Matplotlib::Simple; '
	        . 'print join "\n", Matplotlib::Simple::Matplotlib::python_command()';
	open my $kid, '-|', $^X, '-e', $ask
		or die "cannot start $^X to ask Matplotlib::Simple for its Python: $!\n";
	my @python = map { chomp; $_ } grep { length } <$kid>;
	close $kid
		or die "--plot needs the perl module Matplotlib::Simple, which $^X "
		     . "could not load (see above)\n";
	die "--plot: Matplotlib::Simple found no Python 3 interpreter; set "
	  . "MATPLOTLIB_SIMPLE_PYTHON to one with matplotlib\n" unless @python;

	open my $saved_err, '>&', \*STDERR or die "cannot save STDERR: $!\n";
	open STDERR, '>', File::Spec->devnull() or die "cannot open devnull: $!\n";
	my $status = do {
		no warnings 'exec';	# a missing interpreter is reported below, not as a fatal warning
		system(@python, '-c', 'import matplotlib');
	};
	my $start_err = "$!";	# read before the reopen below overwrites it
	open STDERR, '>&', $saved_err or die "cannot restore STDERR: $!\n";
	die "--plot: \"@python -c 'import matplotlib'\" failed"
	  . ($status == -1 ? " to start ($start_err)" : '')
	  . "; install matplotlib for that Python, or set MATPLOTLIB_SIMPLE_PYTHON "
	  . "to one that has it\n" if $status != 0;
}

write_fixtures() if $do_data;

if ($do_measure) {
	# scale.py and scale.R stop when a fixture is missing, because a benchmark
	# script inventing its own corpus is the one thing that would make the three
	# languages incomparable.  Here the generator is in the same file, so the
	# honest thing is to run it -- but only when something is actually absent,
	# so a rerun does not spend a minute rewriting 300,000 rows it already has.
	# Only the sizes this run will actually read are checked, so a truncated
	# SCALE_MAX_N run is not made to sit through the whole corpus; the generator
	# then writes all of it, because that is the corpus scale.py and scale.R
	# expect to find and there is no partial version of it.
	unless ($do_data) {
		my @missing = grep { !-f $_ } map { fixture_files($_) } $warm_n, @io_n;
		if (@missing) {
			printf "%s is missing; writing the fixtures first\n", $missing[0];
			write_fixtures();
		}
	}
	#after the fixtures: writing 40 MB of them is not a measurement, and there
	#is no reason to make it wait for one core
	pin_to_one_cpu();
	measure_all();
}

plot_all() if $do_plot;
