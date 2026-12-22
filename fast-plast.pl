#!/usr/bin/env perl
use strict;
use warnings;
use Getopt::Long;
use Pod::Usage;
use FindBin;
use lib ("$FindBin::Bin/PerlLib");
use File::Spec;
use File::Path qw(remove_tree);
use IO::Handle;
use Cwd;
use Cwd 'abs_path';
use Env qw (PATH);

BEGIN {

    $ENV{FP_HOME} = "$FindBin::Bin";

}

###directories

my $FPROOT = "$FindBin::RealBin";

#-----------------------------------------------------------------------------
# Tool and data resolution
#
# Fast-Plast runs in two layouts:
#   (1) from a git clone  - afin, helper scripts, and reference data live under
#       the repository root; dependencies must be on PATH.
#   (2) from a conda install - every external tool is on PATH (conda guarantees
#       this) and Fast-Plast's own data lives under $PREFIX/share/fast-plast.
#
# External tools are located on PATH at runtime. Any tool can be overridden
# without editing this file by exporting an environment variable, e.g.
#   FP_BLAST=/opt/blast/bin/blastn   FP_SPADES=/opt/spades/bin/spades.py
#-----------------------------------------------------------------------------

# Locate an executable on PATH, honoring an override env var (file or dir value).
sub find_exe {
    my ($name, $envvar) = @_;
    my $override = ($envvar && defined $ENV{$envvar}) ? $ENV{$envvar} : undef;
    if (defined $override && length $override) {
        return $override if -x $override && ! -d $override;
        my $cand = File::Spec->catfile($override, $name);
        return $cand if -x $cand && ! -d $cand;
    }
    for my $dir (File::Spec->path) {
        my $cand = File::Spec->catfile($dir, $name);
        return $cand if -x $cand && ! -d $cand;
    }
    return undef;
}

# Resolve a REQUIRED tool or die with an actionable message.
sub require_exe {
    my ($name, $envvar) = @_;
    my $path = find_exe($name, $envvar);
    return $path if $path;
    die "ERROR: required dependency '$name' was not found on your PATH.\n"
      . "       Install the package that provides it (e.g. via bioconda),\n"
      . "       or set an override: $envvar=/full/path/to/$name, then re-run.\n";
}

# Directory portion of a resolved executable path (no trailing slash).
sub exe_dir {
    my ($exe) = @_;
    my (undef, $dir, undef) = File::Spec->splitpath($exe);
    $dir =~ s{/+$}{};
    return $dir;
}

# Reference data + bundled helper scripts: explicit override, then conda
# layout ($PREFIX/share/fast-plast, i.e. ../share/fast-plast from the driver
# in $PREFIX/bin), then the classic clone layout.
my $FP_SHARE = $ENV{'FASTPLAST_SHARE'};
$FP_SHARE  ||= "$FPROOT/../share/fast-plast" if -d "$FPROOT/../share/fast-plast/bin";
$FP_SHARE  ||= $FPROOT                       if -d "$FPROOT/bin";
$FP_SHARE or die "ERROR: cannot locate Fast-Plast data directory. "
               . "Set FASTPLAST_SHARE=/path/to/fast-plast/share.\n";
my $FPBIN        = "$FP_SHARE/bin";
my $COVERAGE_DIR = $ENV{'FASTPLAST_COVERAGE'} || "$FP_SHARE/Coverage_Analysis";

# External executables are resolved in resolve_tools(), which runs after
# option parsing so that --version and --help work on a machine without the
# dependencies installed. Values preserve the ORIGINAL call-site syntax:
#   $BLAST    BLAST+ bin *directory* WITH a trailing slash (call sites use both
#             "$BLAST/makeblastdb" and $BLAST . "blastn");
#   $AFIN_DIR directory of the afin binary (call sites use "$AFIN_DIR/afin");
#   the others are full executable paths. jellyfish (coverage analysis only)
#   and ragtag (paired-end scaffolding only) are resolved only when needed.
my ($AFIN_DIR, $BLAST, $BOWTIE2, $SPADES, $FASTP, $PIGZ, $JELLYFISH, $RAGTAG);

sub resolve_tools {
	# afin (compiled C++ core). On PATH under conda; compiled in-tree from a clone.
	my $afin_exe = find_exe('afin', 'FP_AFIN') || "$FPROOT/afin/afin";
	-e $afin_exe or die "ERROR: afin binary not found. Compile it (cd afin && make) "
	                  . "or install Fast-Plast via bioconda.\n";
	$AFIN_DIR = exe_dir($afin_exe);

	$BLAST   = exe_dir( require_exe('blastn',  'FP_BLAST') ) . "/";
	$BOWTIE2 = require_exe('bowtie2',   'FP_BOWTIE2');
	$SPADES  = require_exe('spades.py', 'FP_SPADES');
	$FASTP   = require_exe('fastp',     'FP_FASTP');

	# Decompressor for gzipped reads: prefer pigz (faster and multi-member safe),
	# fall back to gzip. Streamed via "<tool> -dc"; pigz also honors -p <threads>.
	$PIGZ = find_exe('pigz', 'FP_PIGZ') || find_exe('gzip', 'FP_GZIP')
	     or die "ERROR: neither pigz nor gzip was found on PATH.\n"
	          . "       Install one, or set FP_PIGZ / FP_GZIP.\n";
}

my $help;
my $paired_end1;
my $paired_end2;
my $single_end;
my $name="Fast-Plast";
my $bowtie_index = "All";
my $posgenes= $FPBIN . "/Angiosperm_Chloroplast_Genes.fsa";
my $coverage_check;
my $min_coverage;
my $threads = 4;
my $adapters = $FPBIN . "/adapters/NEB-PE.fa";
my $version;
# ---------------------------------------------------------------------------
# Single source of truth for the Fast-Plast version. Update this ONE line on
# release; it propagates to the startup log, the Plastome Summary file, and the
# --version flag. (The POD VERSION section defers to --version, so there is no
# second copy to keep in sync.)
# ---------------------------------------------------------------------------
my $FP_VERSION = "1.3.6";
my $current_version = "Fast-Plast v.$FP_VERSION";
my $user_bowtie;
my $clean;
my $subsample;
# Cap the plastid depth. A pilot of the first reads is trimmed and mapped to
# estimate the plastid fraction; if all the reads would exceed this depth,
# only as many as reach it are used (via the --subsample machinery). Deep
# libraries assemble no better past a few hundred x and take longer; very deep
# ones produce coverage-driven artifacts. 0 disables the cap.
my $target_depth = 300;
my $cov_only;
my $min_region_length;          # default 10000, set after option parsing
my $min_gene_recovery = 75;
my $gene_recovery_hint_given;   # the summary hint about --min_gene_recovery is written once per run
# Minimum read length after trimming. Left undefined here; once the read length
# has been sampled it defaults to 140 for reads >= 150 bp and to 90% of the
# read length otherwise (a flat 140 silently discarded every read from 75/100 bp
# libraries).
my $min_length_trim;
my $skip;
my $min_filter_spades;
# SPAdes read error correction (BayesHammer) is on by default. It costs little
# on the reduced, plastid-only read set and closes contig breaks caused by
# indel errors in homopolymer runs, which otherwise leave dead ends in the
# k=121 graph. --spades_only_assembler restores the pre-1.3.1 behaviour.
my $spades_only_assembler;
# Optional user-supplied reference plastome for RagTag scaffolding. Overrides
# the automatic best-match selection from the bundled GenBank plastomes.
my $scaffold_reference = $ENV{'FP_REFERENCE'};
my $no_ir;
my $no_rescue;
# Longest inverted repeat a plastome may hold and still be finished as IR-less
# when --no_ir was not given (clover plastomes hold inverted repeats of 2-3 kb).
my $IRLESS_MAX_IR = 5000;
# Set by rebuild_single_ir_copy when the reads show an IR-sized stretch at
# about twice the single-copy depth, joined to the single-copy sequence by
# junction reads: the contig is a plastome with a normal IR, whether or not
# the rebuild could be finished. The shorter-region orientation fallback (for
# reduced plastomes) is then not tried: there it takes a small repeat for the IR.
my $single_ir_seen = 0;
GetOptions('help|?' => \$help,'version' => \$version, "1=s" => \$paired_end1, "2=s" => \$paired_end2, "single=s" => \$single_end, "bowtie_index=s" => \$bowtie_index, "user_bowtie=s" => \$user_bowtie, "name=s" => \$name, "clean=s" => \$clean, 'coverage_analysis' => \$coverage_check, 'skip=s' => \$skip, 'posgenes|positional_genes=s' => \$posgenes, "threads=i" => \$threads, "min_coverage=i" => \$min_coverage, "adapters=s" => \$adapters, "subsample=i" => \$subsample, "target_depth=i" => \$target_depth, "only_coverage=s" => \$cov_only, "min_region_length=i" => \$min_region_length, "min_gene_recovery=f" => \$min_gene_recovery, "min_length_trim=i" => \$min_length_trim, "min_filter_spades=i" => \$min_filter_spades, "spades_only_assembler" => \$spades_only_assembler, "scaffold_reference=s" => \$scaffold_reference, "no_ir|irless" => \$no_ir, "no_rescue" => \$no_rescue)  or pod2usage( { -message => "ERROR: Invalid parameter." } );
# Whether the user set --min_region_length: if not, orientation may retry with a
# shorter minimum when no LSC/IR/SSC split is found (see orientate_plastome).
my $min_region_given = defined $min_region_length ? 1 : 0;
$min_region_length = 10000 unless $min_region_given;
# Resolve the scaffold reference to an absolute path now, before any chdir,
# so the scaffolding step (which runs several directories deep) can find it.
$scaffold_reference = File::Spec->rel2abs($scaffold_reference) if $scaffold_reference;
# Same for a user-supplied adapter file (keywords are resolved later).
$adapters = File::Spec->rel2abs($adapters) unless $adapters =~ /^(?:nextera|truseq|neb)$/i;
# And the assembly given to --only_coverage: it is used from inside
# <name>/Coverage_Analysis, so a relative path would silently break.
if($cov_only){
	$cov_only = File::Spec->rel2abs($cov_only);
	-s $cov_only or pod2usage( { -message => "ERROR: --only_coverage file '$cov_only' not found or empty." } );
}

if($version) {
	print "$current_version\n";
	exit;
}

if ($help) {
    pod2usage( { -exitstatus => 0 } );
}

resolve_tools();

if ( !$paired_end1 && !$single_end ) {
    pod2usage( { -message => "ERROR: Missing reads file(s)." } );
}

if (!$paired_end1 && $paired_end2 || !$paired_end2 && $paired_end1){
	pod2usage( { -message => "ERROR: Missing other paired end file." } );
}

if ( !$name ) {
    pod2usage( { -message => "ERROR: Missing sample name." } );
}
# The name is spliced unquoted into shell commands and file globs throughout.
if ( $name !~ /^[A-Za-z0-9._-]+$/ ) {
    pod2usage( { -message => "ERROR: --name may only contain letters, digits, '.', '_' and '-'." } );
}

if($user_bowtie){
	if ( !glob($user_bowtie."*")) {
    	pod2usage( { -message => "ERROR: User supplied Bowtie2 indices do not exist. Check path." } );
	}
	$user_bowtie = File::Spec->rel2abs($user_bowtie);   # used from inside <name>/...
}

if($posgenes ne $FPBIN . "/Angiosperm_Chloroplast_Genes.fsa"){
	$posgenes = File::Spec->rel2abs($posgenes);
	-s $posgenes or pod2usage( { -message => "ERROR: --posgenes file '$posgenes' not found or empty." } );
}

if($skip && $skip ne "trim"){
	pod2usage( { -message => "ERROR: --skip only accepts 'trim'." } );
}
if($clean && $clean ne "light" && $clean ne "deep"){
	pod2usage( { -message => "ERROR: --clean only accepts 'light' or 'deep'." } );
}

# Fail before any work starts if this run needs something that is missing.
# (These checks print to the terminal; STDERR is redirected to a log below.)
if($coverage_check || $cov_only){
	$JELLYFISH = require_exe('jellyfish', 'FP_JELLYFISH');
	find_exe('Rscript', 'FP_RSCRIPT')
	  or warn "WARNING: Rscript not found on PATH; the coverage plot will be skipped.\n";
}
if($paired_end1 && !$cov_only){
	$RAGTAG = require_exe('ragtag.py', 'FP_RAGTAG');
}
if(!$user_bowtie && !$cov_only){
	-s "$FPBIN/GenBank_Plastomes"
	  or die "ERROR: reference plastome database not found at $FPBIN/GenBank_Plastomes.\n"
	       . "       Download it with:  bash $FPBIN/fetch_plastome_db.sh\n"
	       . "       or supply your own bowtie2 index with --user_bowtie.\n";
}

### Get full paths for files.  Glob would work for all of them, but it requires perl 5.6+.  Only using it for the ~ calls, just in case. ####
my $datestring = localtime();
my $start_time = time;
open(STDERR, '>', $name.'_results_error.log') or die "Can't open log.\n";
open(STDOUT, '>', $name.'_results_out.log') or die "Can't open log.\n";
open my $LOGFILE, ">", $name."_Fast-Plast_Progress.log" or die "Can't open log.\n";
$LOGFILE->autoflush(1);   # so `tail -f` on the progress log actually shows progress
STDOUT->autoflush(1);
STDERR->autoflush(1);
print $LOGFILE "$datestring\tStarting $current_version.\n";

# Run an external command, logging it and dying with the exit status on
# failure. Every pipeline step goes through here so a failed tool stops the run
# at the step that failed instead of several steps later on a missing file.
sub run_cmd {
	my ($cmd, $what) = @_;
	$what ||= "command";
	print $LOGFILE "\t\t\t\tRunning: $cmd\n";
	my $rc = system($cmd);
	return if $rc == 0;
	my $why = ($rc == -1) ? "could not be started ($!)"
	        : ($rc & 127)  ? "was killed by signal " . ($rc & 127)
	        :                "exited with status " . ($rc >> 8);
	print $LOGFILE "\t\t******************ERROR: $what $why.\n\t\t\t\tCommand: $cmd\n";
	die "Fast-Plast: $what $why. See $name\_Fast-Plast_Progress.log and $name\_results_error.log.\n";
}

# Like run_cmd, but a failure is logged as a warning and the run continues.
# For steps that have a fallback (RagTag) or are cosmetic (the coverage plot).
sub run_optional {
	my ($cmd, $what) = @_;
	$what ||= "command";
	print $LOGFILE "\t\t\t\tRunning: $cmd\n";
	my $rc = system($cmd);
	return 1 if $rc == 0;
	print $LOGFILE "\t\t\t\tWARNING: $what failed (status " . ($rc >> 8) . "); continuing.\n";
	return 0;
}

# Run a command and return its STDOUT, dying if it fails.
sub capture_cmd {
	my ($cmd, $what) = @_;
	$what ||= "command";
	print $LOGFILE "\t\t\t\tRunning: $cmd\n";
	my $out = `$cmd`;
	if($? != 0){
		print $LOGFILE "\t\t******************ERROR: $what exited with status " . ($? >> 8) . ".\n";
		die "Fast-Plast: $what failed. See $name\_Fast-Plast_Progress.log and $name\_results_error.log.\n";
	}
	return $out;
}

# Normal termination for paths that stop early on purpose (e.g. --only_coverage).
# Previously these used die(), which exited non-zero and confused workflow managers.
sub finish {
	my ($msg) = @_;
	print $LOGFILE "$msg\n" if $msg;
	close $LOGFILE;
	exit 0;
}

my @p1_array;
if($paired_end1){
	my @temp_array = split(",", $paired_end1);
	for my $tfile (@temp_array){
		if($tfile =~ /~/){
			$tfile = glob ($tfile);
		}
		my $abs_path = abs_path($tfile);
		unless(-e $tfile){
			die "$tfile does not exist.";
		}
		unless(-r $tfile){
			die "$tfile is not readable.";
		}
		push(@p1_array, $abs_path);
	}
}
my @p2_array;
if($paired_end2){ 
	my @temp_array = split(",", $paired_end2);
	for my $tfile (@temp_array){
		if($tfile =~ /~/){
			$tfile = glob ($tfile);
		}
		unless(-e $tfile){
			die "$tfile does not exist.";
		}
		unless(-r $tfile){
			die "$tfile is not readable.";
		}
		my $abs_path = abs_path($tfile);
		push(@p2_array, $abs_path);
	}
}
my @s_array; 
if($single_end){
	my @temp_array = split(",", $single_end);
	for my $tfile (@temp_array){
		if($tfile =~ /~/){
			$tfile = glob ($tfile);
		}
		unless(-e $tfile){
			die "$tfile does not exist.";
		}
		unless(-r $tfile){
			die "$tfile is not readable.";
		}
		my $abs_path = abs_path($tfile);
		push(@s_array, $abs_path);
	}
}

my $pe_libs = @p1_array;
my $s_libs = @s_array;

if(!$pe_libs){
	$pe_libs = 0;
}
if(!$s_libs){
	$s_libs = 0;
}

print $LOGFILE "\t\t\t\tAssemblying plastome with $s_libs single end libraries and $pe_libs paired end libraries.\n";


###Get read size###
my $current_runtime = localtime(); 
print $LOGFILE "$current_runtime\tDetermining best kmer sizes.\n";

my $maxsize=0;

# Longest sequence among the first 100 records of each input file. Reads are
# streamed through open_read_stream so gzipped input is decompressed; opening
# a .gz directly (as older versions did) measured compressed bytes and chose
# SPAdes k-mers and the afin extension length from garbage.
sub max_read_length {
	my ($file, $nrecords) = @_;
	my $in = open_read_stream($file);
	my $longest = 0;
	my $count = 0;
	while(my $h = <$in>){
		my $seq = <$in>;
		last unless defined $seq;
		<$in>; <$in>;                       # '+' line and quality line
		chomp($seq);
		$seq =~ s/\r$//;
		$longest = length($seq) if length($seq) > $longest;
		last if ++$count >= $nrecords;
	}
	close $in;
	return $longest;
}

for my $file (@p1_array, @p2_array, @s_array){
	my $len = max_read_length($file, 100);
	$maxsize = $len if $len > $maxsize;
}
if($maxsize == 0){
	print $LOGFILE "\t\t******************ERROR: could not read any sequences from the input files.\n";
	die "Fast-Plast: could not read any sequences from the input read files.\n";
}
print $LOGFILE "\t\t\t\tMaximum read length sampled from input: $maxsize.\n";
##########



###K-mer sizes###
# SPAdes k-mers are chosen AFTER trimming, from the distribution of trimmed
# read lengths (see below), because quality trimming can leave most reads
# well short of the longest raw read: a 151 bp library whose reads mostly
# trim to 100-120 bp contributes almost nothing at k=121. The table maps a
# representative read length to a k-mer set; it is applied to the 25th
# percentile of trimmed lengths so that at least three quarters of the reads
# are longer than the largest k by a useful margin.
my $spades_kmer;
sub kmers_for_length {
	my ($len) = @_;
	return "55,87,121" if $len >= 140;
	return "55,69,87"  if $len >= 100;
	return "45,57,69"  if $len >= 80;
	return "31,37,43"  if $len >= 50;
	return "23,27,31";
}

# Coverage-based choice, used once the reads have been mapped. Each read of
# length L contributes L-k+1 k-mers, so expected k-mer coverage falls with k
# and falls faster when reads have been trimmed short; a fixed length table
# cannot see that. The top k is the largest odd k <= 127 whose expected k-mer
# coverage over the mapped (plastid) reads stays above $floor, which leaves
# headroom for coverage dips and sequencing errors. Below it the ladder uses
# SPAdes' own spacing, 55,77,99,127, keeping 55 as the smallest k so that
# very deep libraries do not tangle at small k on mitochondrial and nuclear
# plastid-like reads. Plastome size is taken as a nominal 150 kb.
# Returns ($kmer_string, $depth, $top_k, $nreads, \%kcov) or () when there
# are too few mapped reads to decide.
sub kmers_from_coverage {
	my ($floor, @files) = @_;
	my $genome = 150000;
	my %kc; my ($n, $bases) = (0, 0);
	for my $file (@files){
		next unless -s $file;
		my $in = open_read_stream($file);
		while(my $h = <$in>){
			my $seq = <$in>;
			last unless defined $seq;
			<$in>; <$in>;
			chomp($seq);
			my $L = length($seq);
			$n++; $bases += $L;
			for(my $k = 33; $k <= 127; $k += 2){
				my $c = $L - $k + 1;
				last if $c <= 0;
				$kc{$k} += $c;
			}
		}
		close $in;
	}
	return () if $n < 1000;
	$kc{$_} = ($kc{$_} || 0) / $genome for keys %kc;
	# Largest k meeting the floor; if no k >= 55 does, step the floor down to
	# 20x rather than ignoring depth altogether (a 53x library put k=121 at an
	# expected 10x under the length rule).
	my ($top, $floor_used) = (0, $floor);
	for my $try ($floor, 20){
		$floor_used = $try;
		for(my $k = 33; $k <= 127; $k += 2){
			$top = $k if ($kc{$k} || 0) >= $try;
		}
		last if $top >= 55;
	}
	return () if $top < 55;
	my @ladder = grep { $_ <= $top } (55, 77, 99, 127);
	push @ladder, $top if $top > $ladder[-1];
	return (join(",", @ladder), $bases / $genome, $top, $n, \%kc, $floor_used);
}

# Length statistics over the first $nrecords records of each file given:
# returns (n, max, median, 25th percentile).
sub read_length_stats {
	my ($nrecords, @files) = @_;
	my @len;
	for my $file (@files){
		next unless -s $file;
		my $in = open_read_stream($file);
		my $count = 0;
		while(my $h = <$in>){
			my $seq = <$in>;
			last unless defined $seq;
			<$in>; <$in>;
			chomp($seq);
			$seq =~ s/\r$//;
			push @len, length($seq);
			last if ++$count >= $nrecords;
		}
		close $in;
	}
	return (0, 0, 0, 0) unless @len;
	@len = sort { $a <=> $b } @len;
	return (scalar @len, $len[-1], $len[int(@len / 2)], $len[int(@len / 4)]);
}

###Set minimum post-trim read length###
if(!defined $min_length_trim){
	$min_length_trim = ($maxsize >= 150) ? 140 : int($maxsize * 0.9);
	print $LOGFILE "\t\t\t\tMinimum read length after trimming set to $min_length_trim (from a sampled read length of $maxsize).\n";
}
elsif($min_length_trim > $maxsize){
	print $LOGFILE "\t\t******************WARNING: --min_length_trim $min_length_trim exceeds the sampled read length of $maxsize; few or no reads will survive trimming.******************\n";
}
##########

########## Create Directory ###########

mkdir("$name");
chdir("$name");
open my $SUMMARY, ">", $name."_Plastome_Summary.txt";
print $SUMMARY "Sample:\t$name\nFast-Plast Version:\t$current_version\n";

########## Bowtie2 index ##########
# Built before trimming so the depth pilot below can map against it; the
# mapping step later reuses it.
my $index_prebuilt = 0;
unless($cov_only){
	$current_runtime = localtime();
	print $LOGFILE "$current_runtime\tBuilding the bowtie2 index.\n";
	mkdir("2_Bowtie_Mapping");
	chdir("2_Bowtie_Mapping");
	if($user_bowtie){
		$bowtie_index = $user_bowtie;
	}
	else{
		$bowtie_index = &build_bowtie2_indices($bowtie_index);
	}
	$index_prebuilt = 1;
	chdir("../");
}

########## Depth pilot ##########
# Trim and map the first PILOT_RECORDS records of each read file, measure the
# plastid fraction per raw read and the trimmed plastid read length, count the
# reads in the full files, and decide whether the whole library exceeds
# --target_depth. If it does, set $subsample so that the trimming step below
# takes only as many reads as reach the target. Reads are taken from the head
# of each file, which for Illumina data is a tile-ordered, organelle-agnostic
# sample. Skipped when --subsample was given explicitly or for --only_coverage.
if($target_depth > 0 && !$subsample && !$cov_only){
	my $PILOT_RECORDS = 500000;
	$current_runtime = localtime();
	print $LOGFILE "$current_runtime\tDepth pilot: mapping the first $PILOT_RECORDS records of each file to estimate plastid depth (target ${target_depth}x).\n";
	mkdir("0_Depth_Pilot");
	chdir("0_Depth_Pilot");

	my $pilot_raw = 0;
	my (@pp1, @pp2, @pps);
	for my $i (0..$#p1_array){
		$pilot_raw += copy_head($p1_array[$i], "pilot_$i.P1.fq", $PILOT_RECORDS);
		$pilot_raw += copy_head($p2_array[$i], "pilot_$i.P2.fq", $PILOT_RECORDS);
		push @pp1, "pilot_$i.P1.fq"; push @pp2, "pilot_$i.P2.fq";
	}
	for my $i (0..$#s_array){
		$pilot_raw += copy_head($s_array[$i], "pilot_$i.S.fq", $PILOT_RECORDS);
		push @pps, "pilot_$i.S.fq";
	}

	# trim the pilot exactly as the full data will be trimmed (or not at all
	# with --skip trim), into the file names trimmed_read_args() expects
	my $trimmed_adapters = $adapters;
	$trimmed_adapters = $FPBIN."/adapters/NexteraPE-PE.fa" if $adapters =~ /^nextera$/i;
	$trimmed_adapters = $FPBIN."/adapters/TruSeq3-PE.fa"   if $adapters =~ /^truseq$/i;
	$trimmed_adapters = $FPBIN."/adapters/NEB-PE.fa"       if $adapters =~ /^NEB$/i;
	for my $i (0..$#pp1){
		if($skip && $skip eq "trim"){
			append_reads($pp1[$i], "$name.trimmed_P1.fq");
			append_reads($pp2[$i], "$name.trimmed_P2.fq");
		}
		else{
			run_cmd("$FASTP --in1 $pp1[$i] --in2 $pp2[$i] --out1 t_$i.P1.fq --out2 t_$i.P2.fq --unpaired1 t_$i.U1.fq --unpaired2 t_$i.U2.fq"
			      . " --adapter_fasta $trimmed_adapters --detect_adapter_for_pe --cut_right --cut_right_window_size 10 --cut_right_mean_quality 20"
			      . " --length_required $min_length_trim --thread $threads --json t_$i.json --html t_$i.html 2> t_$i.fastp.log", "fastp (pilot)");
			append_reads("t_$i.P1.fq", "$name.trimmed_P1.fq") if -s "t_$i.P1.fq";
			append_reads("t_$i.P2.fq", "$name.trimmed_P2.fq") if -s "t_$i.P2.fq";
			for my $u ("t_$i.U1.fq", "t_$i.U2.fq"){ append_reads($u, "$name.trimmed_UP.fq") if -s $u; }
		}
	}
	for my $i (0..$#pps){
		if($skip && $skip eq "trim"){
			append_reads($pps[$i], "$name.trimmed_UP.fq");
		}
		else{
			run_cmd("$FASTP --in1 $pps[$i] --out1 t_$i.SE.fq --adapter_fasta $trimmed_adapters --cut_right --cut_right_window_size 10 --cut_right_mean_quality 20"
			      . " --length_required $min_length_trim --thread $threads --json t_$i.SE.json --html t_$i.SE.html 2> t_$i.SE.fastp.log", "fastp (pilot)");
			append_reads("t_$i.SE.fq", "$name.trimmed_UP.fq") if -s "t_$i.SE.fq";
		}
	}

	my $pilot_args = trimmed_read_args(".");
	my $decided = 0;
	if(defined $pilot_args){
		my $idx = $user_bowtie ? $user_bowtie : "../2_Bowtie_Mapping/${name}_bowtie";
		run_cmd("$BOWTIE2 --very-sensitive-local --quiet -p $threads -x $idx$pilot_args -S pilot.sam", "bowtie2 (pilot)");
		my $mapped = 0;
		$mapped += (count_lines("map_pair_hits.1.fq") || 0) / 4 * 2 if -s "map_pair_hits.1.fq";
		$mapped += (count_lines("map_hits.fq") || 0) / 4             if -s "map_hits.fq";
		my (undef, undef, $plastid_len) = read_length_stats(50000, grep { -s $_ } ("map_pair_hits.1.fq", "map_pair_hits.2.fq", "map_hits.fq"));
		if($mapped >= 100 && $plastid_len){
			# reads in the whole library (P2 taken as equal to P1)
			my $total_raw = 0;
			$total_raw += 2 * count_fastq_records($_) for @p1_array;
			$total_raw += count_fastq_records($_)     for @s_array;
			my $frac = $mapped / $pilot_raw;                           # plastid reads per raw read
			my $depth_all = $total_raw * $frac * $plastid_len / 150000;
			my $needed_raw = int($target_depth * 150000 / $plastid_len / $frac);
			printf $LOGFILE "\t\t\t\tPilot: %d of %d reads mapped (%.2f%%), trimmed plastid read length %d; the library holds %d reads, estimated plastid depth %.0fx.\n",
			    $mapped, $pilot_raw, 100*$frac, $plastid_len, $total_raw, $depth_all;
			if($needed_raw >= 0.9 * $total_raw){
				print $LOGFILE "\t\t\t\tAt or below the ${target_depth}x target: using all reads.\n";
				print $SUMMARY "Estimated plastid depth of all reads:\t" . sprintf("%.0f", $depth_all) . "x (all reads used)\n";
			}
			else{
				$subsample = $needed_raw;
				printf $LOGFILE "\t\t\t\tSubsampling to %d reads for ~%dx plastid depth (%.0f%% of the library).\n", $needed_raw, $target_depth, 100*$needed_raw/$total_raw;
				print $SUMMARY "Estimated plastid depth of all reads:\t" . sprintf("%.0f", $depth_all) . "x\nSubsampled to:\t$needed_raw reads (~${target_depth}x)\n";
			}
			$decided = 1;
		}
		else{
			print $LOGFILE "\t\t\t\tPilot mapped only $mapped reads; cannot estimate depth. Using all reads.\n";
		}
	}
	else{
		print $LOGFILE "\t\t\t\tPilot produced no trimmed reads; using all reads.\n";
	}
	chdir("../");
	remove_tree("0_Depth_Pilot") if $decided;   # keep it only when the decision could not be made, for diagnosis
}

########## Start fastp ##########
$current_runtime = localtime();
print $LOGFILE "$current_runtime\tStarting read trimming with fastp.\n\t\t\t\tUsing $FASTP.\n";

mkdir("1_Trimmed_Reads");
chdir("1_Trimmed_Reads");

###Subsample Data###

my $total_input_files;
if(@p1_array){
	$total_input_files+=scalar @p1_array;
}
if(@p2_array){
	$total_input_files+=scalar @p2_array;
}
if(@s_array){
	$total_input_files+=scalar @s_array;
}


if($subsample){
	my $readsperfile = $subsample/$total_input_files;
	$readsperfile = int($readsperfile);
	if(@p1_array){
		open my $sub_p1, ">", "subset_file1.fq";
		for my $p1f (@p1_array){
			my $in = &open_read_stream($p1f);
			my $count = 0;
			while(my $h = <$in>){
				my $s = <$in>; my $plus = <$in>; my $q = <$in>;
				last unless defined $q;          # truncated final record
				print $sub_p1 $h, $s, $plus, $q;
				last if ++$count >= $readsperfile;
			}
			close $in;
		}
	}
	if(@p2_array){
		open my $sub_p2, ">", "subset_file2.fq";
		for my $p2f (@p2_array){
			my $in = &open_read_stream($p2f);
			my $count = 0;
			while(my $h = <$in>){
				my $s = <$in>; my $plus = <$in>; my $q = <$in>;
				last unless defined $q;
				print $sub_p2 $h, $s, $plus, $q;
				last if ++$count >= $readsperfile;
			}
			close $in;
		}
	}
	if(@s_array){
		open my $sub_s, ">", "subset_files.fq";
		for my $psf (@s_array){
			my $in = &open_read_stream($psf);
			my $count = 0;
			while(my $h = <$in>){
				my $s = <$in>; my $plus = <$in>; my $q = <$in>;
				last unless defined $q;
				print $sub_s $h, $s, $plus, $q;
				last if ++$count >= $readsperfile;
			}
			close $in;
		}
	}

	# Replace only the libraries that were actually subsampled, and update the
	# library counts the trimming loops iterate over. Previously all three
	# arrays were overwritten unconditionally, which invented a nonexistent
	# single-end file for paired-end runs and left the counts stale.
	@p1_array = ("subset_file1.fq") if @p1_array;
	@p2_array = ("subset_file2.fq") if @p2_array;
	@s_array  = ("subset_files.fq") if @s_array;
	$pe_libs = scalar @p1_array;
	$s_libs  = scalar @s_array;
	print $LOGFILE "\t\t\t\tSubsampled $readsperfile reads from each of $total_input_files input files.\n";
}
if($skip && $skip eq "trim"){
		if(@p1_array){
			for my $p1array (@p1_array){
				&append_reads($p1array, "$name.trimmed_P1.fq");
			}
		}
		if(@p2_array){
			for my $p2array (@p2_array){
				&append_reads($p2array, "$name.trimmed_P2.fq");
			}
		}
		if(@s_array){
			for my $sarray (@s_array){
				&append_reads($sarray, "$name.trimmed_UP.fq");
			}
		}
		if (-s $name.".trimmed_P1.fq"){
			my $se_size = &count_lines($name.".trimmed_P1.fq");
			chomp($se_size);
			$se_size=($se_size/4)*2;
			print $SUMMARY "Total Cleaned Pair-End Reads:\t$se_size\n";
		}
		if (-s $name.".trimmed_UP.fq"){
			my $se_size = &count_lines($name.".trimmed_UP.fq");
			chomp($se_size);
			$se_size=$se_size/4;
			print $SUMMARY "Total Cleaned Single End Reads:\t$se_size\n";
		}	
}
else{
# Keyword selection of a bundled adapter set. Anchored: a user path that merely
# contains "neb" or "truseq" must not be replaced.
if($adapters =~ /^nextera$/i){
	$adapters=$FPBIN."/adapters/NexteraPE-PE.fa";
}
elsif($adapters =~ /^truseq$/i){
	$adapters=$FPBIN."/adapters/TruSeq3-PE.fa";
}
elsif($adapters =~ /^NEB$/i){
	$adapters=$FPBIN."/adapters/NEB-PE.fa";
}
else{
	unless(-s $adapters){
		print $LOGFILE "\t\t******************ERROR: adapter file $adapters not found or empty.\n";
		die "Fast-Plast: adapter file $adapters not found or empty.\n";
	}
}
if(@p1_array){
	for (my $i=0; $i < $pe_libs; $i++){
		my $trim_exec = $FASTP
		  . " --in1 " . $p1_array[$i] . " --in2 " . $p2_array[$i]
		  . " --out1 " . $name."_".$i.".trimmed_P1.fq"
		  . " --out2 " . $name."_".$i.".trimmed_P2.fq"
		  . " --unpaired1 " . $name."_".$i.".trimmed_U1.fq"
		  . " --unpaired2 " . $name."_".$i.".trimmed_U2.fq"
		  . " --adapter_fasta " . $adapters
		  . " --detect_adapter_for_pe"
		  . " --cut_right --cut_right_window_size 10 --cut_right_mean_quality 20"
		  . " --length_required " . $min_length_trim
		  . " --overrepresentation_analysis"
		  . " --thread " . $threads
		  . " --json " . $name."_".$i.".fastp.json --html " . $name."_".$i.".fastp.html"
		  . " 2> " . $name."_".$i.".fastp.log";
		run_cmd($trim_exec, "fastp");
	}
	`cat $name\*trimmed_P1.fq > $name.trimmed_P1.fq`;
	`cat $name\*trimmed_P2.fq > $name.trimmed_P2.fq`;
	if(glob("$name*trimmed_U*.fq")){
		`cat $name\*trimmed_U*.fq > $name.trimmed_UP.fq`;
	}
	
}


if(@s_array){
	for (my $i=0; $i < $s_libs; $i++){
		my $trim_exec = $FASTP
		  . " --in1 " . $s_array[$i]
		  . " --out1 " . $name."_".$i.".trimmed_SE.fq"
		  . " --adapter_fasta " . $adapters
		  . " --cut_right --cut_right_window_size 10 --cut_right_mean_quality 20"
		  . " --length_required " . $min_length_trim
		  . " --overrepresentation_analysis"
		  . " --thread " . $threads
		  . " --json " . $name."_".$i.".SE.fastp.json --html " . $name."_".$i.".SE.fastp.html"
		  . " 2> " . $name."_".$i.".SE.fastp.log";
		run_cmd($trim_exec, "fastp");
	}
	`cat $name\*trimmed_SE.fq >> $name.trimmed_UP.fq`;
}


if (-s $name.".trimmed_P1.fq"){
	my $se_size = &count_lines($name.".trimmed_P1.fq");
	chomp($se_size);
	$se_size=($se_size/4)*2;
	print $SUMMARY "Total Cleaned Pair-End Reads:\t$se_size\n";
}
if (-s $name.".trimmed_UP.fq"){
	my $se_size = &count_lines($name.".trimmed_UP.fq");
	chomp($se_size);
	$se_size=$se_size/4;
	print $SUMMARY "Total Cleaned Single End Reads:\t$se_size\n";
}
unlink(glob("$name\_*"));
my @tfile_read = glob("$name.trimmed*");
for my $check_tfile (@tfile_read){
	if(-z $check_tfile){
		unlink($check_tfile);
	}
}
}

# Choose SPAdes k-mers from the trimmed reads (see kmers_for_length above).
{
	my ($n, $max, $median, $p25) = read_length_stats(200000,
		map { "$name.trimmed_$_.fq" } qw(P1 P2 UP));
	if($n){
		$spades_kmer = kmers_for_length($p25);
		print $LOGFILE "\t\t\t\tTrimmed read lengths ($n sampled): longest $max, median $median, 25th percentile $p25.\n";
	}
	else{
		$spades_kmer = kmers_for_length($maxsize);
		print $LOGFILE "\t\t\t\tNo trimmed reads to sample; choosing k-mers from the raw read length of $maxsize.\n";
	}
	print $LOGFILE "\t\t\t\tK-mer sizes for SPAdes set at $spades_kmer.\n";
}
chdir("../");
##########
if($cov_only){
	$current_runtime = localtime();
	print $LOGFILE "$current_runtime\tStarting coverage analyses.\n";
	my $check_finish = $cov_only;
	unless(-e $check_finish){
        	print $LOGFILE "\t\t\t\tCannot complete coverage analysis. File empty or not found.";
        die "Fast-Plast: coverage analysis could not complete (see the run log).\n";
	}
	mkdir("Coverage_Analysis");
	chdir("Coverage_Analysis");
	my $build_bowtie2_exec = $BOWTIE2 . "-build $cov_only " . $name . "_bowtie";
run_cmd($build_bowtie2_exec, "bowtie2-build");

my $read_args = trimmed_read_args("../1_Trimmed_Reads");
unless(defined $read_args){
        print $LOGFILE "Could not find reads to complete Coverage Analysis.  Check 1_Trimmed_Reads.\n";
        die "Could not find reads to complete Coverage Analysis.  Check 1_Trimmed_Reads.\n";
}
my $cov_bowtie2_exec = "$BOWTIE2 --very-sensitive-local --quiet -p $threads -x ${name}_bowtie$read_args -S $name.sam";
run_cmd($cov_bowtie2_exec, "bowtie2");

my $jellyfish_count_exec = $JELLYFISH . " count -m 25 -t ". $threads . " -C -s 1G map_*";
run_cmd($jellyfish_count_exec, "jellyfish count");

my $jellyfish_dump_exec = $JELLYFISH . " dump mer_counts.jf > " . $name . "_25dump";
run_cmd($jellyfish_dump_exec, "jellyfish dump");

my $window_cov_exec = "perl " . $COVERAGE_DIR . "/new_window_coverage.pl " . $name . "_25dump $cov_only  25";
run_cmd($window_cov_exec, "new_window_coverage.pl");

my $rscript_exec = "Rscript " . $COVERAGE_DIR . "/plot_coverage.r " . $name . ".coverage_25kmer.txt ". $name;
run_optional($rscript_exec, "Rscript coverage plot");

my $check_cov_exec;
if(defined $min_coverage){
        $check_cov_exec = "perl " . $COVERAGE_DIR . "/check_plastid_coverage.pl " . $name . ".coverage_25kmer.txt 25 ".$min_coverage;
}
else{
        $check_cov_exec = "perl " . $COVERAGE_DIR . "/check_plastid_coverage.pl " . $name . ".coverage_25kmer.txt 25";
}
my $coverage_used = capture_cmd($check_cov_exec, "check_plastid_coverage.pl");
chomp($coverage_used);
# first line: the minimum coverage used; second line: counts of problem regions and low-complexity dropouts
my ($coverage_note) = $coverage_used =~ /\n(.*)\z/s;
$coverage_used =~ s/\n.*\z//s;
print $LOGFILE "\t\t\t\t$coverage_note\n" if defined $coverage_note;
$current_runtime = localtime();
print $LOGFILE "$current_runtime\tMinimum coverage of $coverage_used for verifying assembly.\n";
print $SUMMARY "Minimum Coverage Used for Verification: $coverage_used\n";

chdir("../");
$current_runtime = localtime();
print $LOGFILE "$current_runtime\tCoverage analysis finished.\n";
if(-z "Coverage_Analysis/".$name."_problem_regions_plastid_assembly.txt"){
        print $LOGFILE "\t\t\t\tNo issues with assembly coverage were identified.\n";

        coverage_summary($cov_only, "Coverage_Analysis/");
        if($clean){
                        if ($clean eq "light"){
                                unlink(glob("5_Plastome_Finishing/*fsa.n*"));
                                unlink(glob("*/*bt2"));
                                unlink(glob("Coverage_Analysis/*25dump"));
                                unlink(glob("Coverage_Analysis/mer_counts.jf"));
                                unlink(glob("*/*.sam"));
                        }
                        if ($clean eq "deep"){
                                remove_tree("1_Trimmed_Reads");
                                remove_tree("2_Bowtie_Mapping");
                                remove_tree("3_Spades_Assembly");
                                remove_tree("4_Afin_Assembly");
                                remove_tree("5_Plastome_Finishing");
                                remove_tree(glob("*_attempt[0-9]*"));
                                unlink(glob("Coverage_Analysis/*25dump"));
                                unlink(glob("Coverage_Analysis/mer_counts.jf"));
                                unlink(glob("*/*bt2"));

                        }
        }
	 finish("Fast-Plast finished.");

}
else{
	print $LOGFILE "\t\t\t\tProblem regions identified with coverage analysis.  Check output.\n";
	finish("Fast-Plast finished.");
}
}
	
########## Start Bowtie2 ##########

$current_runtime = localtime();
print $LOGFILE "$current_runtime\tStarting read mapping with bowtie2.\n\t\t\t\tUsing $BOWTIE2.\n";


mkdir("2_Bowtie_Mapping");
chdir("2_Bowtie_Mapping");

unless($index_prebuilt){
	if($user_bowtie){
		$bowtie_index = $user_bowtie;
	}
	else{
		$bowtie_index = &build_bowtie2_indices($bowtie_index);
	}
}
my $read_args = trimmed_read_args("../1_Trimmed_Reads");
unless(defined $read_args){
        print $LOGFILE "\t\t******************ERROR: No trimmed read files were identified to run SPAdes.  Please check 1_Trimmed_Reads.******************\n";
        die ("No trimmed read files were identified to run SPAdes.  Please check 1_Trimmed_Reads.\n");
}
my $bowtie2_exec = "$BOWTIE2 --very-sensitive-local -p $threads -x $bowtie_index$read_args -S $name.sam";
run_cmd($bowtie2_exec, "bowtie2");


if (-s "map_pair_hits.1.fq"){
	my $se_size = &count_lines("map_pair_hits.1.fq");
	chomp($se_size);
	$se_size=($se_size/4)*2;
	print $SUMMARY "Total Concordantly Mapped Reads:\t$se_size\n";
}
if (-s "map_hits.fq"){
	my $se_size = &count_lines("map_hits.fq");
	chomp($se_size);
	$se_size=$se_size/4;
	print $SUMMARY "Total Non-concordantly Mapped Reads:\t$se_size\n";
}
# Pairs that bowtie2 did not report as concordant but that have a mate on the
# reference (see rescue_mates) join the mapped pairs.
unless($no_rescue){
	my ($half, $disc) = &rescue_mates("$name.sam", "map_pair_hits.1.fq", "map_pair_hits.2.fq");
	if($half + $disc){
		print $LOGFILE "\t\t\t\tAdded $half read pairs with one mate mapped and $disc pairs mapped but not concordantly to the mapped pairs (--no_rescue to leave them out).\n";
		print $SUMMARY "Total Rescued Read Pairs (one mate mapped / not concordant):\t" . ($half + $disc) . " ($half / $disc)\n";
	}
}
chdir("../");

########## Start SPAdes ##########

$current_runtime = localtime();
print $LOGFILE "$current_runtime\tStarting initial assembly with SPAdes.\n\t\t\t\tUsing $SPADES.\n";
mkdir("3_Spades_Assembly");
chdir("3_Spades_Assembly");

# Final k-mer choice from the mapped reads (see kmers_from_coverage). The
# length-based choice made after trimming stands only if this cannot decide.
{
	my ($kmers, $depth, $top, $n, $kc, $floor_used) = kmers_from_coverage(50,
		map { "../2_Bowtie_Mapping/$_" } qw(map_pair_hits.1.fq map_pair_hits.2.fq map_hits.fq));
	if($kmers){
		my $prof = join("  ", map { sprintf("k%d=%.0fx", $_, $kc->{$_} || 0) } (55, 77, 99, 111, 121, 127));
		printf $LOGFILE "\t\t\t\tMapped reads: %d, plastid depth ~%.0fx (150 kb nominal). Expected k-mer coverage: %s.\n", $n, $depth, $prof;
		print $LOGFILE "\t\t\t\tLargest k with >= ${floor_used}x expected k-mer coverage: $top" . ($floor_used < 50 ? " (no k reached 50x; floor lowered)" : "") . ". K-mer sizes for SPAdes set at $kmers (was $spades_kmer from read length).\n";
		$spades_kmer = $kmers;
	}
	else{
		print $LOGFILE "\t\t\t\tToo few mapped reads to choose k-mers from coverage; keeping $spades_kmer from read length.\n";
	}
}

my $spades_mode = $spades_only_assembler ? " --only-assembler" : "";
print $LOGFILE "\t\t\t\tSPAdes read error correction " . ($spades_only_assembler ? "disabled (--spades_only_assembler)" : "enabled") . ".\n";
my $spades_exec;
if(-s "../2_Bowtie_Mapping/map_pair_hits.1.fq" && -s "../2_Bowtie_Mapping/map_pair_hits.2.fq" && -s "../2_Bowtie_Mapping/map_hits.fq"){
	$spades_exec = $SPADES . " -o spades_iter1 -1 ../2_Bowtie_Mapping/map_pair_hits.1.fq -2 ../2_Bowtie_Mapping/map_pair_hits.2.fq -s ../2_Bowtie_Mapping/map_hits.fq" . $spades_mode . " -k " . $spades_kmer . " -t " . $threads;
}
elsif(-s "../2_Bowtie_Mapping/map_pair_hits.1.fq" && -s "../2_Bowtie_Mapping/map_pair_hits.2.fq" && (! -e "../2_Bowtie_Mapping/map_hits.fq" || -z "../2_Bowtie_Mapping/map_hits.fq")){
	$spades_exec = $SPADES . " -o spades_iter1 -1 ../2_Bowtie_Mapping/map_pair_hits.1.fq -2 ../2_Bowtie_Mapping/map_pair_hits.2.fq" . $spades_mode . " -k " . $spades_kmer . " -t " . $threads;
}
elsif (-s "../2_Bowtie_Mapping/map_hits.fq"){
	$spades_exec = $SPADES . " -o spades_iter1 -s ../2_Bowtie_Mapping/map_hits.fq" . $spades_mode . " -k " . $spades_kmer . " -t " . $threads;
}
else{
	print $LOGFILE "\t\t******************ERROR: No mapped reads files were identified to run SPAdes.  Please check 2_Bowtie_Mapping.******************\n";
	die ("No mapped reads files were identified to run SPAdes.  Please check 2_Bowtie_Mapping.\n");
}
run_cmd($spades_exec, "SPAdes");
chdir("../");
########## Start Afin ##########
$current_runtime = localtime();
print $LOGFILE "$current_runtime\tStarting improved assembly with afin.\n";

mkdir("4_Afin_Assembly");
chdir("4_Afin_Assembly");
if($min_filter_spades){
	run_cmd("perl $FPBIN/filter_spades_contigs_weigthed.pl ../3_Spades_Assembly/spades_iter1/contigs.fasta $min_filter_spades", "filter_spades_contigs_weigthed.pl");
}
else{
	run_cmd("perl $FPBIN/filter_spades_contigs_weigthed.pl ../3_Spades_Assembly/spades_iter1/contigs.fasta", "filter_spades_contigs_weigthed.pl");
}

my %temp_filtered;
my @temp_filter_order;	# file order; afin's result depends on contig order, and hash order is random per run
my $temp_filter_id;
open my $file_filter, "<", "filtered_spades_contigs.fsa";
open my $out_filter, ">", "temp_filtered_spades_contigs.fsa";
while(<$file_filter>){
	chomp;
	if(/>/){
		$temp_filter_id=$_;
		push @temp_filter_order, $temp_filter_id unless exists $temp_filtered{$temp_filter_id};
		$temp_filtered{$temp_filter_id} //= "";
	}
	else{
		$temp_filtered{$temp_filter_id}.=$_;
	}
}
my @bases = ("A", "C", "T", "G");

my %repeats;
for my $base (@bases){
	for my $base2 (@bases){
		$repeats{$base.$base2}=0;
		$repeats{$base2.$base}=0;
	}
}

for my $temp_seq (@temp_filter_order){
	my %temprepeats=%repeats;
	for my $re (keys %repeats){
	
		for (my $i =0; $i <= length($temp_filtered{$temp_seq})-1; $i++){
			my $result = index($temp_filtered{$temp_seq}, $re, $i);
			if($result >= 0){
				$temprepeats{$re}++;
				$i = $result;
			}	
		}
		
	}
	   my $max_repeat=0;
                for my $re_val (keys %temprepeats){
                        if($temprepeats{$re_val} >$max_repeat){
                                $max_repeat = $temprepeats{$re_val};
                        }
                }
	if($max_repeat/(length($temp_filtered{$temp_seq})/2) > 0.5){
		next;
	}
	else{
		print $out_filter "$temp_seq\n$temp_filtered{$temp_seq}\n";
	}
}
rename("temp_filtered_spades_contigs.fsa", "filtered_spades_contigs.fsa");

########## Assembly attempts ##########
# afin's result depends on the order of its input contigs. Attempt 1 uses them
# in file order, so a run is reproducible. If that does not give one oriented,
# gap-free plastome, the same contigs are tried again rotated so that a
# different contig leads each time (at most 5 attempts). Failed attempts are
# kept in <folder>_attempt<N>; their summary lines are left out.
my $current_afin;
my $attempt_run_dir = abs_path("..");
my @attempt_contigs;
{
	open my $ac, "<", "filtered_spades_contigs.fsa";
	while(<$ac>){
		chomp;
		if(/^>/){ push @attempt_contigs, [$_, ""]; }
		elsif(@attempt_contigs){ $attempt_contigs[-1][1] .= $_; }
	}
	close $ac;
}
my $max_attempts = @attempt_contigs > 5 ? 5 : scalar(@attempt_contigs);
$max_attempts = 1 if $max_attempts < 1;
my $real_summary = $SUMMARY;
my %attempt_result;	# attempt number -> {ok, err, n, summary, afin}
my $kept_attempt;
# --no_ir: the plastome is first built from the SPAdes contigs alone (see
# close_irless_plastome). Clover plastomes hold repeats that afin cannot leave
# and contigs that RagTag cannot order, while their SPAdes graph is small and
# clean. afin and scaffolding are run only if that does not give a circle.
my $irless_done = 0;
if($no_ir){
	$current_runtime = localtime();
	print $LOGFILE "$current_runtime\t--no_ir: building the plastome from the SPAdes contigs.\n";
	$irless_done = &close_irless_plastome(undef, "../Final_Assembly/", 1, 1);
	chdir($attempt_run_dir);
	unless($irless_done){
		print $LOGFILE "\t\t\t\tThe SPAdes contigs alone did not give a closed plastome; continuing with afin.\n";
		chdir("4_Afin_Assembly");
	}
}
for my $attempt ($irless_done ? () : (1..$max_attempts)){
	chdir($attempt_run_dir);
	if($attempt > 1){
		stash_attempt($attempt-1);
		mkdir("4_Afin_Assembly");
		my @rotated = (@attempt_contigs[$attempt-1..$#attempt_contigs], @attempt_contigs[0..$attempt-2]);
		open my $ro, ">", "4_Afin_Assembly/filtered_spades_contigs.fsa";
		print $ro "$_->[0]\n$_->[1]\n" for @rotated;
		close $ro;
		$current_runtime = localtime();
		print $LOGFILE "$current_runtime\tAssembly attempt $attempt of $max_attempts: contigs rotated so that " . substr($rotated[0][0],1) . " leads.\n";
	}
	chdir("$attempt_run_dir/4_Afin_Assembly");
	$single_ir_seen = 0;
	my $summary_buffer = "";
	open my $attempt_summary, ">", \$summary_buffer;
	$SUMMARY = $attempt_summary;
	$current_afin = undef;

	my $attempt_ok = eval {
my $extension = int($maxsize*0.75);
my ($total_afin_contigs, $max_afin, $min_afin) = &run_afin(10,100,20,2,"filtered_spades_contigs.fsa",$extension);
print $LOGFILE "\t\t\t\tAfter afin, there are $total_afin_contigs contigs with a maximum size of $max_afin and a minimum size of $min_afin.\n";
$current_runtime = localtime();
print $LOGFILE "$current_runtime\tRemoving nested contigs.\n";
my $gotofinish;
if( $total_afin_contigs > 1){
	$current_afin = $name . "_afin_iter0.fa";

	run_cmd("$BLAST/makeblastdb -in $current_afin -dbtype nucl", "makeblastdb");
	my $blast_afin_exec = $BLAST . "blastn -query " . $current_afin . " -db " . $current_afin . " -evalue 1e-40 -outfmt 6 -max_target_seqs 100000000 > " . $current_afin . ".blastn";
	run_cmd($blast_afin_exec, "blastn");

	&remove_nested($current_afin, $current_afin.".blastn");
	
	$total_afin_contigs = &count_contigs($current_afin);

	
	my ($percent_recovered_genes, $contigs_db_genes) = &cpgene_recovery($current_afin);
	my %contigs_db_genes = %$contigs_db_genes;
	if ($total_afin_contigs > 1){
		&remove_contamination($current_afin, \%contigs_db_genes);
	}

	$total_afin_contigs = &count_contigs($current_afin);
	($percent_recovered_genes, $contigs_db_genes) = &cpgene_recovery($current_afin);
	%contigs_db_genes = %$contigs_db_genes;

	if ($total_afin_contigs > 1){
		($percent_recovered_genes, $contigs_db_genes) = &cpgene_recovery($current_afin);
		%contigs_db_genes = %$contigs_db_genes;
		$percent_recovered_genes=$percent_recovered_genes*100;
		print $LOGFILE "\t\t\t\tChecking coverage of afin output with $total_afin_contigs contigs after contamination removal.\n";
		print $LOGFILE "\t\t\t\t$percent_recovered_genes\% of known angiosperm chloroplast genes were recovered in $current_afin.\n";

	if(@p1_array){
		$current_afin = &scaffolding($current_afin,$name);
		rename($current_afin, $name.".final.scaffolds.fasta");
		
		$current_afin=$name.".final.scaffolds.fasta";
		$current_afin=&afin_wrap($current_afin, "extend");		

		run_cmd("$BLAST/makeblastdb -in $current_afin -dbtype nucl", "makeblastdb");
		 $blast_afin_exec = $BLAST . "blastn -query " . $current_afin . " -db " . $current_afin . " -evalue 1e-40 -outfmt 6 -max_target_seqs 100000000 > " . $current_afin . ".blastn";
		run_cmd($blast_afin_exec, "blastn");

		&remove_nested($current_afin, $current_afin.".blastn");
		 ($percent_recovered_genes, $contigs_db_genes) = &cpgene_recovery($current_afin);
		 %contigs_db_genes = %$contigs_db_genes;
		 &remove_contamination($current_afin, \%contigs_db_genes);
		 print $LOGFILE "\t\t\t\tRemoved mitochondrial-like sequences.\n";
		 $total_afin_contigs = &count_contigs($current_afin);

		if($total_afin_contigs > 1){
				open my $cpcomposition, ">", "Chloroplast_gene_composition_of_final_contigs.txt";
			for my $contig_name (sort keys %contigs_db_genes){
				for my $gene_name (sort keys %{$contigs_db_genes{$contig_name}}){
						print $cpcomposition "$contig_name\t$gene_name\n";
				}
			}
			close ($cpcomposition);
				mkdir("../Final_Assembly");
				rename($current_afin, "../Final_Assembly/".$current_afin);
				rename("Chloroplast_gene_composition_of_final_contigs.txt", "../Final_Assembly/Chloroplast_gene_composition_of_final_contigs.txt");
				chdir("../Final_Assembly");
				my $temppwd = `pwd`;
                                chomp($temppwd);
                                $temppwd .= "/". $current_afin;	
				print $LOGFILE "\t\t\t\tCannot scaffold contigs into a single piece.  Coverage is too low or poorly distributed across plastome. Best contigs are in $temppwd\. A list of genes in each contig can be found in \"Chloroplast_gene_composition_of_final_contigs.txt\"\.\n";
				die "Fast-Plast: could not scaffold the contigs into a single plastome (coverage too low or uneven, or the reference was too distant). Best contigs are in Final_Assembly/. See the run log for details.\n";
		}
		else{
			my ($percent_recovered_genes, $contigs_db_genes) = &cpgene_recovery($current_afin);
			my %contigs_db_genes = %$contigs_db_genes;
			$percent_recovered_genes=$percent_recovered_genes*100;
			print $LOGFILE "\t\t\t\tChecking coverage of scaffolded contigs with $total_afin_contigs.\n";
			print $LOGFILE "\t\t\t\t$percent_recovered_genes\% of known angiosperm chloroplast genes were recovered in $current_afin.\n";
			open my $cpcomposition, ">", "Chloroplast_gene_composition_of_scaffolded_contigs.txt";
			for my $contig_name (sort keys %contigs_db_genes){
				for my $gene_name (sort keys %{$contigs_db_genes{$contig_name}}){
						print $cpcomposition "$contig_name\t$gene_name\n";
				}
			}
	close ($cpcomposition);
		}
	}
	else{
		open my $cpcomposition, ">", "Chloroplast_gene_composition_of_final_contigs.txt";
			for my $contig_name (sort keys %contigs_db_genes){
				for my $gene_name (sort keys %{$contigs_db_genes{$contig_name}}){
						print $cpcomposition "$contig_name\t$gene_name\n";
				}
			}
			close ($cpcomposition);
				mkdir("../Final_Assembly");
				rename($current_afin, "../Final_Assembly/".$current_afin);
				rename("Chloroplast_gene_composition_of_final_contigs.txt", "../Final_Assembly/Chloroplast_gene_composition_of_final_contigs.txt");
				chdir("../Final_Assembly");
				my $temppwd = `pwd`;
                                chomp($temppwd);
                                $temppwd .= "/". $current_afin;	
				print $LOGFILE "\t\t\t\tCannot scaffold contigs into a single piece.  Coverage is too low or poorly distributed across plastome. Best contigs are in $temppwd\. A list of genes in each contig can be found in \"Chloroplast_gene_composition_of_final_contigs.txt\"\.\n";
				die "Fast-Plast: could not scaffold the contigs into a single plastome (coverage too low or uneven, or the reference was too distant). Best contigs are in Final_Assembly/. See the run log for details.\n";
	}
	}	

	else{

		my ($percent_recovered_genes, $contigs_db_genes) = &cpgene_recovery($current_afin);
		my %contigs_db_genes = %$contigs_db_genes;
		$percent_recovered_genes=$percent_recovered_genes*100;
		print $LOGFILE "\t\t\t\tChecking coverage of afin output with $total_afin_contigs contigs.\n";
		print $LOGFILE "\t\t\t\t$percent_recovered_genes\% of known angiosperm chloroplast genes were recovered in $current_afin.\n";
		open my $cpcomposition, ">", "Chloroplast_gene_composition_of_afin_contigs_nested_removed.txt";
			for my $contig_name (sort keys %contigs_db_genes){
				for my $gene_name (sort keys %{$contigs_db_genes{$contig_name}}){
						print $cpcomposition "$contig_name\t$gene_name\n";
				}
			}
		close ($cpcomposition);

	
	}	




}
    


else{
	$current_afin = $name . "_afin_iter0.fa";
	
	my ($percent_recovered_genes, $contigs_db_genes) = &cpgene_recovery($current_afin);
	my %contigs_db_genes = %$contigs_db_genes;
	$percent_recovered_genes=$percent_recovered_genes*100;
	print $LOGFILE "\t\t\t\tChecking coverage of afin output with $total_afin_contigs contigs after contamination removal.\n";
	print $LOGFILE "\t\t\t\t$percent_recovered_genes\% of known angiosperm chloroplast genes were recovered in $current_afin.\n";
	open my $cpcomposition, ">", "Chloroplast_gene_composition_of_afin_contigs.txt";
			for my $contig_name (sort keys %contigs_db_genes){
				for my $gene_name (sort keys %{$contigs_db_genes{$contig_name}}){
						print $cpcomposition "$contig_name\t$gene_name\n";
				}
			}
	close ($cpcomposition);
}

chdir("../");

########## Start Plastome Finishing ##########

$current_runtime = localtime(); 
print $LOGFILE "$current_runtime\tStarting plastome finishing.\n\t\t\t\tUsing $posgenes for LSC, SSC, and IR identification.\n";

mkdir("5_Plastome_Finishing");
chdir("5_Plastome_Finishing");

if($no_ir){
	# --no_ir: the plastome has no inverted repeat, so there are no LSC/IR/SSC
	# regions to find. Close the contig into a circle and start it at trnH-GUG.
	&close_irless_plastome("../4_Afin_Assembly/".$current_afin, "../Final_Assembly/", 1);
}
else{
	# Ns RagTag left between contigs that abut or overlap block the IR
	# rebuild below and stay in the plastome; fill them first.
	&fill_n_gaps("../4_Afin_Assembly/".$current_afin, "../3_Spades_Assembly/spades_iter1/contigs.fasta", "../2_Bowtie_Mapping/map_*");
	&orientate_plastome("../4_Afin_Assembly/".$current_afin, $name, "../Final_Assembly/", 'standard'); 
	# Fallback only: if orientation found no IR and the assembly is one contig, it may
	# carry a single IR copy (see rebuild_single_ir_copy); rebuild the second copy
	# and orient again. Assemblies that orient as they are never reach this.
	unless(-s "../Final_Assembly/${name}_FULLCP.fsa"){
		chdir("../4_Afin_Assembly");
		my $rebuilt = &rebuild_single_ir_copy($current_afin);
		chdir("../5_Plastome_Finishing");
		&orientate_plastome("../4_Afin_Assembly/".$current_afin, $name, "../Final_Assembly/", 'rebuilt') if $rebuilt;
	}
	# Then shorter minimum region lengths (reduced plastomes with a small SC),
	# unless the reads have shown a normal-sized IR in this contig.
	unless(-s "../Final_Assembly/${name}_FULLCP.fsa"){
		if($single_ir_seen){
			print $LOGFILE "\t\t\t\tShorter minimum region lengths not tried: the reads show an IR-sized repeat at twice the single-copy depth that could not be rebuilt, so a shorter split would take a small repeat for the IR.\n";
		}
		else{
			&orientate_plastome("../4_Afin_Assembly/".$current_afin, $name, "../Final_Assembly/", 'reduced');
		}
	}
	# Last fallback: one contig with no IR at all may be a plastome that has none
	# (clovers and other IR-lacking legumes, conifers). It is accepted only if the
	# contig closes on itself and holds no long inverted repeat.
	unless(-s "../Final_Assembly/${name}_FULLCP.fsa"){
		&close_irless_plastome("../4_Afin_Assembly/".$current_afin, "../Final_Assembly/", 0);
	}
}
chdir("../");

if(!-d "Final_Assembly"){
	mkdir("Final_Assembly");
        rename("4_Afin_Assembly/".$current_afin, "Final_Assembly/".$current_afin);
        my ($percent_recovered_genes, $contigs_db_genes) = &cpgene_recovery("Final_Assembly/".$current_afin);
		my %contigs_db_genes = %$contigs_db_genes;
		$percent_recovered_genes=$percent_recovered_genes*100;
		print $LOGFILE "\t\t\t\tChecking coverage of final assembly. Final assembly is the last afin iteration.\n";
		print $LOGFILE "\t\t\t\t$percent_recovered_genes\% of known angiosperm chloroplast genes were recovered in $current_afin.\n";
		open my $cpcomposition, ">", "Final_Assembly/Chloroplast_gene_composition_of_afin_contigs.txt";
			for my $contig_name (sort keys %contigs_db_genes){
				for my $gene_name (sort keys %{$contigs_db_genes{$contig_name}}){
						print $cpcomposition "$contig_name\t$gene_name\n";
				}
			}
	close ($cpcomposition);
	if( -e "4_Afin_Assembly/Chloroplast_gene_composition_of_afin_contigs.txt"){
		my $temppwd = `pwd`;
                chomp($temppwd);
                $temppwd .= "/Final_Assembly/". $current_afin;
                print $LOGFILE "\t\t\t\tCould not properly orientate the plastome. No inverted repeat was found and the contig could not be closed into a circle either (see above), or there was an issue with the assembly. Best contigs are in $temppwd\. A list of genes in each contig can be found in \"Chloroplast_gene_composition_of_final_contigs.txt\"\.\n";
				die "Fast-Plast: could not orient the plastome (no detectable IR and the contig does not close into a circle, or an assembly issue). Best contigs are in Final_Assembly/. See the run log for details.\n";
	}
	if( -e "4_Afin_Assembly/Chloroplast_gene_composition_of_afin_contigs_nested_removed.txt"){
                my $temppwd = `pwd`;
                chomp($temppwd);
                $temppwd .= "/Final_Assembly/". $current_afin;
                print $LOGFILE "\t\t\t\tCould not properly orientate the plastome. No inverted repeat was found and the contig could not be closed into a circle either (see above), or there was an issue with the assembly. Best contigs are in $temppwd\. A list of genes in each contig can be found in \"Chloroplast_gene_composition_of_final_contigs.txt\"\.\n";
				die "Fast-Plast: could not orient the plastome (no detectable IR and the contig does not close into a circle, or an assembly issue). Best contigs are in Final_Assembly/. See the run log for details.\n";
	}
}
		1;
	};	# end of eval (one assembly attempt)
	my $attempt_err = $@;
	chdir($attempt_run_dir);
	$SUMMARY = $real_summary;
	close $attempt_summary;
	my $full = "Final_Assembly/${name}_FULLCP.fsa";
	my $n_bases = -s $full ? count_n_bases($full) : undef;
	$attempt_result{$attempt} = { ok => $attempt_ok, err => $attempt_err, n => $n_bases, summary => $summary_buffer, afin => $current_afin };
	if($attempt_ok && defined $n_bases && $n_bases == 0){
		$kept_attempt = $attempt;
		last;
	}
	my $why = !$attempt_ok ? "failed: " . ($attempt_err =~ s/^Fast-Plast: //r =~ s/\s+\z//r)
	        : defined $n_bases ? "gave a plastome with $n_bases N base(s)"
	        : "gave no oriented plastome";
	$current_runtime = localtime();
	print $LOGFILE "$current_runtime\tAssembly attempt $attempt $why" . ($attempt < $max_attempts ? "; trying the next contig order.\n" : ".\n");
}
unless($irless_done){
unless($kept_attempt){
	# No attempt gave a gap-free plastome. Keep the one with the fewest Ns, or
	# attempt 1 if none oriented, and fail or carry on as that attempt did.
	my @with_plastome = sort { $attempt_result{$a}{n} <=> $attempt_result{$b}{n} || $a <=> $b }
	                    grep { $attempt_result{$_}{ok} && defined $attempt_result{$_}{n} } keys %attempt_result;
	$kept_attempt = @with_plastome ? $with_plastome[0] : 1;
	my $last_attempt = max_key(\%attempt_result);
	if($kept_attempt != $last_attempt){
		stash_attempt($last_attempt);
		unstash_attempt($kept_attempt);
	}
	$current_afin = $attempt_result{$kept_attempt}{afin};
}
print $SUMMARY $attempt_result{$kept_attempt}{summary};
if(scalar(keys %attempt_result) > 1){
	print $SUMMARY "NOTE - plastome from assembly attempt $kept_attempt of " . scalar(keys %attempt_result) . " (contig order rotated); the other attempts are in the *_attempt<N> folders.\n";
	print $LOGFILE "\t\t\t\tKeeping assembly attempt $kept_attempt.\n";
}
unless($attempt_result{$kept_attempt}{ok}){
	die $attempt_result{$kept_attempt}{err};
}
}
$current_runtime = localtime();
print $LOGFILE "$current_runtime\tAssembly finished. Check Final_Assembly directory for chloroplast assembly and accessory files.\n";
# Gaps can also first appear in orientation (or in an attempt that was kept
# over a gap-free but shorter one); try once more on the finished plastome.
&fill_n_gaps("Final_Assembly/${name}_FULLCP.fsa", "3_Spades_Assembly/spades_iter1/contigs.fasta", "2_Bowtie_Mapping/map_*") if -s "Final_Assembly/${name}_FULLCP.fsa";
flag_n_bases("Final_Assembly/${name}_FULLCP.fsa") if -s "Final_Assembly/${name}_FULLCP.fsa";

########## Start Coverage Analysis ##########
if($coverage_check){
$current_runtime = localtime();
print $LOGFILE "$current_runtime\tStarting coverage analyses.\n";
my $check_finish = "Final_Assembly/".$name."_FULLCP.fsa";
unless(-e $check_finish){
	print $LOGFILE "\t\t\t\tCannot complete coverage analysis. Full chloroplast genome not complete.";
	die "Fast-Plast: coverage analysis could not complete (see the run log).\n";
}
mkdir("Coverage_Analysis");
chdir("Coverage_Analysis");
my $build_bowtie2_exec = $BOWTIE2 . "-build ../Final_Assembly/" . $name . "_FULLCP.fsa " . $name . "_bowtie";
run_cmd($build_bowtie2_exec, "bowtie2-build");

my $read_args = trimmed_read_args("../1_Trimmed_Reads");
unless(defined $read_args){
        print $LOGFILE "Could not find reads to complete Coverage Analysis.  Check 1_Trimmed_Reads.\n";
        die "Could not find reads to complete Coverage Analysis.  Check 1_Trimmed_Reads.\n";
}
my $cov_bowtie2_exec = "$BOWTIE2 --very-sensitive-local --quiet -p $threads -x ${name}_bowtie$read_args -S $name.sam";
run_cmd($cov_bowtie2_exec, "bowtie2");
my $jellyfish_count_exec = $JELLYFISH . " count -m 25 -t ". $threads . " -C -s 1G " . "map_*";
run_cmd($jellyfish_count_exec, "jellyfish count");

my $jellyfish_dump_exec = $JELLYFISH . " dump mer_counts.jf > " . $name . "_25dump";
run_cmd($jellyfish_dump_exec, "jellyfish dump");

my $window_cov_exec = "perl " . $COVERAGE_DIR . "/new_window_coverage.pl " . $name . "_25dump ../Final_Assembly/" . $name . "_FULLCP.fsa 25";
run_cmd($window_cov_exec, "new_window_coverage.pl");

my $rscript_exec = "Rscript " . $COVERAGE_DIR . "/plot_coverage.r " . $name . ".coverage_25kmer.txt ". $name;
run_optional($rscript_exec, "Rscript coverage plot");

my $check_cov_exec;
if(defined $min_coverage){
	$check_cov_exec = "perl " . $COVERAGE_DIR . "/check_plastid_coverage.pl " . $name . ".coverage_25kmer.txt 25 ".$min_coverage;
}
else{
	$check_cov_exec = "perl " . $COVERAGE_DIR . "/check_plastid_coverage.pl " . $name . ".coverage_25kmer.txt 25";
}
my $coverage_used = capture_cmd($check_cov_exec, "check_plastid_coverage.pl");
chomp($coverage_used);
# first line: the minimum coverage used; second line: counts of problem regions and low-complexity dropouts
my ($coverage_note) = $coverage_used =~ /\n(.*)\z/s;
$coverage_used =~ s/\n.*\z//s;
print $LOGFILE "\t\t\t\t$coverage_note\n" if defined $coverage_note;
$current_runtime = localtime();
print $LOGFILE "$current_runtime\tMinimum coverage of $coverage_used for verifying assembly.\n";
print $SUMMARY "Minimum Coverage Used for Verification: $coverage_used\n";
chdir("../");
$current_runtime = localtime(); 
print $LOGFILE "$current_runtime\tCoverage analysis finished.\n";
if(-z "Coverage_Analysis/".$name."_problem_regions_plastid_assembly.txt"){
	print $LOGFILE "\t\t\t\tNo issues with assembly coverage were identified.\n";

	coverage_summary("Final_Assembly/${name}_CP_pieces.fsa", "Coverage_Analysis/");
	if($clean){
			if ($clean eq "light"){
				unlink(glob("5_Plastome_Finishing/*fsa.n*"));
				unlink(glob("*/*bt2"));
				unlink(glob("Coverage_Analysis/*25dump"));
				unlink(glob("Coverage_Analysis/mer_counts.jf"));
				unlink(glob("*/*.sam"));
			}
			if ($clean eq "deep"){
				remove_tree("1_Trimmed_Reads");
				remove_tree("2_Bowtie_Mapping");
				remove_tree("3_Spades_Assembly");
				remove_tree("4_Afin_Assembly");
				remove_tree("5_Plastome_Finishing");
				remove_tree(glob("*_attempt[0-9]*"));
				unlink(glob("Coverage_Analysis/*25dump"));
				unlink(glob("Coverage_Analysis/mer_counts.jf"));
				unlink(glob("*/*bt2"));

			}
	}

}
else{

	print $LOGFILE "\t\t\t\tProblem areas identified for assembly coverage. Attempting to repair assembly.\n";
	print $LOGFILE "********************STARTING REASSEMBLY********************\n";
	print $SUMMARY "\nVALUES BELOW FROM REASSEMBLED PLASTOME\n";
	mkdir("4.5_Reassemble_Low_Coverage");
	chdir("4.5_Reassemble_Low_Coverage");

	my $lc_remove_contigs = &reassemble_low_coverage("../Final_Assembly/" . $name . "_FULLCP.fsa", "../Coverage_Analysis/".$name."_problem_regions_plastid_assembly.txt");
	$current_afin=&afin_wrap($lc_remove_contigs);

	if(-s "../Final_Assembly/${name}_CP_pieces.fsa"){
		&orientate_plastome($current_afin, $name, "../Final_Assembly_Fixed_Low_Coverage/", 'standard'); 
		if(!-s "../Final_Assembly_Fixed_Low_Coverage/${name}_FULLCP.fsa" && &rebuild_single_ir_copy($current_afin)){
			&orientate_plastome($current_afin, $name, "../Final_Assembly_Fixed_Low_Coverage/", 'rebuilt');
		}
		unless(-s "../Final_Assembly_Fixed_Low_Coverage/${name}_FULLCP.fsa" || $single_ir_seen){
			&orientate_plastome($current_afin, $name, "../Final_Assembly_Fixed_Low_Coverage/", 'reduced');
		}
	}
	else{
		# the plastome being repaired was finished without an IR; finish the repair the same way
		&close_irless_plastome($current_afin, "../Final_Assembly_Fixed_Low_Coverage/", 1);
	}
	# The repaired contigs may not orient (e.g. one contig with a single IR copy).
	# Then there is no new plastome to check: keep the finished one in
	# Final_Assembly, say so, and stop here instead of failing in bowtie2-build.
	unless(-s "../Final_Assembly_Fixed_Low_Coverage/${name}_FULLCP.fsa"){
		$current_runtime = localtime();
		print $LOGFILE "$current_runtime\tReassembly of the low-coverage region(s) did not give an oriented plastome. Keeping Final_Assembly/${name}_FULLCP.fsa; check Coverage_Analysis/${name}_problem_regions_plastid_assembly.txt.\n";
		print $SUMMARY "NOTE - low-coverage repair did not give an oriented plastome; the plastome in Final_Assembly is unchanged (values above). Problem regions: Coverage_Analysis/${name}_problem_regions_plastid_assembly.txt\n";
		chdir("../");
		if($clean && $clean eq "light"){
			unlink(glob("5_Plastome_Finishing/*fsa.n*"));
			unlink(glob("4.5_Reassemble_Low_Coverage/*fsa.n*"));
			unlink(glob("*/*bt2"));
			unlink(glob("*/*.sam"));
			unlink(glob("Coverage_Analysis/mer_counts.jf"));
		}
		exit 0;
	}
	flag_n_bases("../Final_Assembly_Fixed_Low_Coverage/${name}_FULLCP.fsa");
	mkdir("../Coverage_Analysis_Reassembly");
	chdir("../Coverage_Analysis_Reassembly");	
	my $build_bowtie2_exec = $BOWTIE2 . "-build ../Final_Assembly_Fixed_Low_Coverage/" . $name . "_FULLCP.fsa " . $name . "_bowtie";
	run_cmd($build_bowtie2_exec, "bowtie2-build");

	my $read_args = trimmed_read_args("../1_Trimmed_Reads");
	unless(defined $read_args){
	        print $LOGFILE "Could not find reads to complete Coverage Analysis.  Check 1_Trimmed_Reads.\n";
	        die "Could not find reads to complete Coverage Analysis.  Check 1_Trimmed_Reads.\n";
	}
	my $cov_bowtie2_exec = "$BOWTIE2 --very-sensitive-local --quiet -p $threads -x ${name}_bowtie$read_args -S $name.sam";
	run_cmd($cov_bowtie2_exec, "bowtie2");
	my $jellyfish_count_exec = $JELLYFISH . " count -m 25 -t ". $threads . " -C -s 1G map_*";
	run_cmd($jellyfish_count_exec, "jellyfish count");

	my $jellyfish_dump_exec = $JELLYFISH . " dump mer_counts.jf > " . $name . "_25dump";
	run_cmd($jellyfish_dump_exec, "jellyfish dump");

	my $window_cov_exec = "perl " . $COVERAGE_DIR . "/new_window_coverage.pl " . $name . "_25dump ../Final_Assembly_Fixed_Low_Coverage/" . $name . "_FULLCP.fsa 25";
	run_cmd($window_cov_exec, "new_window_coverage.pl");

	my $rscript_exec = "Rscript " . $COVERAGE_DIR . "/plot_coverage.r " . $name . ".coverage_25kmer.txt ". $name;
	run_optional($rscript_exec, "Rscript coverage plot");
	if(defined $min_coverage){
        	$check_cov_exec = "perl " . $COVERAGE_DIR . "/check_plastid_coverage.pl " . $name . ".coverage_25kmer.txt 25 ".$min_coverage;
	}
	else{
        	$check_cov_exec = "perl " . $COVERAGE_DIR . "/check_plastid_coverage.pl " . $name . ".coverage_25kmer.txt 25";
	}
	
	my $coverage_used = capture_cmd($check_cov_exec, "check_plastid_coverage.pl");
	chomp($coverage_used);
	# first line: the minimum coverage used; second line: counts of problem regions and low-complexity dropouts
	my ($coverage_note) = $coverage_used =~ /\n(.*)\z/s;
	$coverage_used =~ s/\n.*\z//s;
	print $LOGFILE "\t\t\t\t$coverage_note\n" if defined $coverage_note;
	$current_runtime = localtime();
	print $LOGFILE "$current_runtime\tMinimum coverage of $coverage_used for verifying assembly.\n";
	print $SUMMARY "Minimum Coverage Used for Verification: $coverage_used\n";
	if(-z $name."_problem_regions_plastid_assembly.txt"){
		print $LOGFILE "\t\t\t\tAssembly was successful! No issues with assembly coverage were identified.\n";
		print $LOGFILE "\t\t\t\tNew assembly can be found in Final_Assembly_Fixed_Low_Coverage.\n";

		coverage_summary("../Final_Assembly_Fixed_Low_Coverage/${name}_CP_pieces.fsa", "../Coverage_Analysis_Reassembly/");
		chdir("../");
		if($clean){
			if ($clean eq "light"){
				unlink(glob("5_Plastome_Finishing/*fsa.n*"));
				unlink(glob("4.5_Reassemble_Low_Coverage/*fsa.n*"));
				unlink(glob("*/*bt2"));
				unlink(glob("Coverage_Analysis/*25dump"));
				unlink(glob("Coverage_Analysis/mer_counts.jf"));
				unlink(glob("*/*.sam"));
				unlink(glob("Coverage_Analysis_Reassembly/mer_counts.jf"));
				unlink(glob("Coverage_Analysis_Reassembly/*25dump"));

			}
			if ($clean eq "deep"){
				remove_tree("1_Trimmed_Reads");
				remove_tree("2_Bowtie_Mapping");
				remove_tree("3_Spades_Assembly");
				remove_tree("4_Afin_Assembly");
				remove_tree("5_Plastome_Finishing");
				remove_tree(glob("*_attempt[0-9]*"));
				unlink(glob("Coverage_Analysis/*25dump"));
				unlink(glob("Coverage_Analysis/mer_counts.jf"));
				unlink(glob("*/*bt2"));
				unlink(glob("Coverage_Analysis_Reassembly/mer_counts.jf"));
				unlink(glob("Coverage_Analysis_Reassembly/*25dump"));
				remove_tree("4.5_Reassemble_Low_Coverage");

			}
	}

	}	
	else{




	print $LOGFILE "\t\t\t\tProblem areas identified for assembly coverage.  Check $name\_problem_regions_plastid_assembly.txt in the 4.5_Reassemble_Low_Coverage directory.\n";
 }
}
}
else{
	print $LOGFILE "\t\t\t\tCoverage analysis was not selected.  We highly recommend this option to verify the assembly.\n";
}


	
##########
sub scaffolding {
        my ($contigs, $name) = @_;
        $current_runtime = localtime();
        print $LOGFILE "$current_runtime\tStarting reference-guided scaffolding with RagTag.\n";
        mkdir ("Scaffolding");
        chdir("Scaffolding");

        # The returned path is relative to the PARENT directory (the caller
        # chdir's back up before using it), matching the original contract.
        my $result;

        # Reference selection: honor a user-supplied reference if given
        # (-scaffold_reference / FP_REFERENCE), otherwise auto-pick the best
        # match from the bundled GenBank plastomes.
        my $ref;
        if($scaffold_reference){
                if(-s $scaffold_reference){
                        run_cmd("cp \"$scaffold_reference\" scaffold_reference.fsa", "copy of scaffold reference");
                        $ref = "scaffold_reference.fsa";
                        print $LOGFILE "$current_runtime\tUsing user-supplied scaffold reference: $scaffold_reference\n";
                }
                else{
                        print $LOGFILE "$current_runtime\tWARNING: -scaffold_reference '$scaffold_reference' not found or empty; falling back to automatic selection.\n";
                }
        }
        $ref ||= &select_reference_plastome("../$contigs", "scaffold_reference.fsa");

        if($ref){
                # The contig file is rewritten in place after earlier steps may
                # have indexed it. pysam (ragtag_agp2fa) trusts an existing .fai
                # without checking it, so a stale index fails with "sequence not
                # present" and leaves an empty scaffold FASTA. Re-index fresh.
                unlink("../$contigs.fai");
                unlink("$ref.fai");
                my $ragtag_exec = "$RAGTAG scaffold $ref ../$contigs -o ragtag_out -w -r -t $threads";
                run_optional($ragtag_exec, "RagTag");
                # -s, not -e: a failed agp2fa leaves a zero-byte scaffold file.
                if(-s "ragtag_out/ragtag.scaffold.fasta"){
                        $result = "Scaffolding/ragtag_out/ragtag.scaffold.fasta";
                }

                # RagTag works on a linear reference. A contig that spans the
                # reference's start point aligns to both of its ends, so its
                # merged alignment covers the whole reference and RagTag treats
                # every other contig as contained in it and leaves them
                # unplaced. If contigs were left unplaced, rotate the reference
                # to a point no contig spans and scaffold again; keep that run
                # only if it leaves fewer sequences.
                if($result){
                        my $before = count_contigs("ragtag_out/ragtag.scaffold.fasta");
                        if($before > 1){
                                my $rotated = rotate_reference_off_contigs($ref, "ragtag_out/ragtag.scaffold.asm.paf", "scaffold_reference.rotated.fsa");
                                if($rotated){
                                        unlink("../$contigs.fai");
                                        run_optional("$RAGTAG scaffold $rotated ../$contigs -o ragtag_rotated -w -r -t $threads", "RagTag (rotated reference)");
                                        if(-s "ragtag_rotated/ragtag.scaffold.fasta"){
                                                my $after = count_contigs("ragtag_rotated/ragtag.scaffold.fasta");
                                                if($after < $before){
                                                        $result = "Scaffolding/ragtag_rotated/ragtag.scaffold.fasta";
                                                        print $LOGFILE "\t\t\t\tRagTag left $before sequences on the reference as given and $after after rotating its start point; using the rotated run.\n";
                                                }
                                        }
                                }
                        }
                }
        }

        # RagTag joins neighbouring contigs with N even when they overlap on
        # the reference. Splice those at shared sequence instead.
        if($result){
                my ($rt_dir, $rt_ref) = $result =~ /ragtag_rotated/ ? ("ragtag_rotated", "scaffold_reference.rotated.fsa") : ("ragtag_out", $ref);
                my $tiled = tile_ragtag_scaffold("../$contigs", $rt_dir, $rt_ref, $name);
                $result = "Scaffolding/$tiled" if $tiled;
        }

        # Graceful fallback: no usable reference, or RagTag made no joins. Pass
        # the afin contigs through unscaffolded so the pipeline still completes.
        unless($result){
                $current_runtime = localtime();
                print $LOGFILE "$current_runtime\tScaffolding produced no joins; using afin contigs unscaffolded.\n";
                run_cmd("cp ../$contigs ./unscaffolded.fasta", "copy of unscaffolded contigs");
                $result = "Scaffolding/unscaffolded.fasta";
        }

        chdir ("../");
        return($result);

}

##########

sub count_n_runs {
        # Number of N runs in a FASTA file (runs do not cross records).
        my ($fasta) = @_;
        my ($runs, $seq) = (0, "");
        open my $in, "<", $fasta or return undef;
        while(<$in>){
                chomp;
                if(/^>/){ $runs += () = $seq =~ /[Nn]+/g; $seq = ""; }
                else{ $seq .= $_; }
        }
        close $in;
        $runs += () = $seq =~ /[Nn]+/g;
        return $runs;
}

sub count_n_bases {
        # Number of N bases in a FASTA file.
        my ($fasta) = @_;
        my $n = 0;
        open my $in, "<", $fasta or return undef;
        while(<$in>){ next if /^>/; $n += tr/Nn//; }
        close $in;
        return $n;
}

sub stash_attempt {
        # Move one assembly attempt's folders aside (run from the sample folder).
        my ($n) = @_;
        for my $dir ("4_Afin_Assembly", "5_Plastome_Finishing", "Final_Assembly"){
                rename($dir, "${dir}_attempt$n") if -d $dir;
        }
}

sub unstash_attempt {
        my ($n) = @_;
        for my $dir ("4_Afin_Assembly", "5_Plastome_Finishing", "Final_Assembly"){
                rename("${dir}_attempt$n", $dir) if -d "${dir}_attempt$n";
        }
}

sub max_key {
        my ($h) = @_;
        my ($max) = sort { $b <=> $a } keys %$h;
        return $max;
}

sub flag_n_bases {
        # Scaffolding gaps can survive into a finished plastome as N runs, and the
        # coverage check does not report them (no k-mers span an N run). Say so in
        # the log, the summary, and on STDERR so a gapped plastome is not taken as complete.
        my ($fasta) = @_;
        my $n = count_n_bases($fasta);
        return unless $n;
        my $runs = count_n_runs($fasta);
        my $msg = "WARNING - $fasta contains $n N base(s) in $runs gap(s); this plastome is not gap-free.";
        print $LOGFILE "\t\t\t\t$msg\n";
        print $SUMMARY "$msg\n";
        warn "Fast-Plast: $msg\n";
}

##########

# Fill the N runs of a one-record FASTA in place with bin/irless_closure.pl
# (fill_only=1): a gap whose two sides overlap or abut is spliced shut, others
# are bridged by a walk through the SPAdes contigs. RagTag writes 100 N
# wherever it joins two contigs, including contigs that already touch, and
# such a gap then blocks the single-IR-copy rebuild and leaves Ns in an
# otherwise complete plastome. A gap with no walk, or with two that fit about
# equally well, is left as it is. The original is kept as <fasta>.before_gapfill.
# Returns 1 when at least one gap was filled.
sub fill_n_gaps {
	my ($fasta, $spades_contigs, $reads_glob) = @_;
	return 0 unless -s $fasta && count_n_runs($fasta) && &count_contigs($fasta) == 1;
	my $spades = ($spades_contigs && -s $spades_contigs) ? " spades=$spades_contigs" : "";
	# reads let the walk join SPAdes contigs written with no overlap
	my @reads = $reads_glob ? grep { -s } glob($reads_glob) : ();
	$spades .= " reads=" . join(",", @reads) if $spades && @reads;
	my $out = "$fasta.gapfilled";
	my $rep = "$fasta.gapfill.txt";
	unlink($out);
	my $cmd = "perl $FPBIN/irless_closure.pl $fasta $out $rep $name fill_only=1$spades";
	print $LOGFILE "\t\t\t\tRunning: $cmd\n";
	my $rc = system($cmd);
	my $note = "";
	if(open my $r, "<", $rep){ $note = <$r> // ""; chomp $note; close $r; }
	$note =~ s/^(NOT_)?APPLIED\t//;
	unless($rc == 0 && -s $out){
		print $LOGFILE "\t\t\t\tN gaps not filled: $note.\n";
		return 0;
	}
	rename($fasta, "$fasta.before_gapfill");
	rename($out, $fasta);
	unlink("$fasta.fai");
	print $LOGFILE "\t\t\t\tN gaps filled: $note.\n";
	return 1;
}

##########

sub tile_ragtag_scaffold {
        # Called from the Scaffolding directory after RagTag. Takes RagTag's
        # order and orientation of the contigs and splices neighbours that
        # overlap on the reference (tile_scaffold.pl), so they are no longer
        # separated by N. Contigs RagTag left unplaced are carried along
        # unchanged. Returns the new FASTA, or undef when tiling did not
        # remove any gap (the RagTag scaffold is then used as before).
        my ($contigs_path, $rt_dir, $rt_ref, $name) = @_;
        my $planner = "$FPBIN/ragtag_tiling_plan.pl";
        my $tiler   = "$FP_SHARE/extras/windowed_assembly/tile_scaffold.pl";
        return undef unless -e $planner && -e $tiler;
        my $ragtag_fasta = "$rt_dir/ragtag.scaffold.fasta";
        my $before = count_n_runs($ragtag_fasta);
        return undef unless $before;
        my $ragtag_bases = 0;                             # non-N bases in the scaffold RagTag built
        if(open my $rf, "<", $ragtag_fasta){
                my %len; my $rid;
                while(<$rf>){ chomp; if(/^>(\S+)/){ $rid = $1 } else { $len{$rid} += tr/ACGTacgt// } }
                close $rf;
                ($ragtag_bases) = sort { $b <=> $a } values %len;
        }

        unlink glob("tiling_plan.tsv*");
        system("perl $planner $rt_dir/ragtag.scaffold.agp $rt_dir/ragtag.scaffold.asm.paf tiling_plan.tsv tiling_unplaced.txt") == 0
                or return undef;
        run_optional("$BLAST/makeblastdb -in $rt_ref -dbtype nucl -out tiling_refdb > tiling_makeblastdb.log 2>&1", "makeblastdb (tiling reference)")
                or return undef;

        # The plan as RagTag oriented the contigs, then the variants with an
        # end contig reverse-complemented; keep the one that leaves fewest gaps.
        my ($best, $best_runs, $best_n);
        {
                local $ENV{PATH} = "$BLAST:$ENV{PATH}";   # tile_scaffold.pl calls blastn by name
                for my $plan ("tiling_plan.tsv", "tiling_plan.tsv.rotated", "tiling_plan.tsv.fliplast", "tiling_plan.tsv.flipfirst", "tiling_plan.tsv.flipboth"){
                        next unless -s $plan;
                        my $out = "$plan.fa";
                        system("perl $tiler --tiles $contigs_path --db tiling_refdb --plan $plan --out $out --name $name\_tiled > $plan.log 2> $plan.err") == 0
                                or next;
                        next unless -s $out;
                        my $runs = count_n_runs($out);
                        next unless defined $runs;
                        my $nb = count_n_bases($out);
                        # A plan that joined on the wrong placement drops most
                        # of a contig; overlaps removed by a correct splice are
                        # a few kb at most.
                        next if (-s $out) < 0.9 * $ragtag_bases;
                        # Fewest gaps wins; between plans with the same number
                        # of gaps, the one with fewer N bases (a 100 N join
                        # rather than an IR-sized stretch).
                        ($best, $best_runs, $best_n) = ($plan, $runs, $nb)
                                if !defined $best_runs || $runs < $best_runs || ($runs == $best_runs && $nb < $best_n);
                }
        }
        return undef unless defined $best;
        return undef unless $best_runs < $before
                || ($best_runs == $before && $best_n + 1000 < count_n_bases($ragtag_fasta));

        my %unplaced;
        if(open my $u, "<", "tiling_unplaced.txt"){
                while(<$u>){ chomp; $unplaced{$_} = 1 if length; }
                close $u;
        }
        open my $o, ">", "tiled.scaffold.fasta" or return undef;
        open my $t, "<", "$best.fa" or return undef;
        print $o $_ while <$t>;
        close $t;
        if(%unplaced){
                open my $c, "<", $contigs_path or return undef;
                my $keep = 0;
                while(<$c>){
                        if(/^>(\S+)/){ $keep = exists $unplaced{$1}; }
                        print $o $_ if $keep;
                }
                close $c;
        }
        close $o;

        print $LOGFILE "\t\t\t\tSpliced overlapping contigs in RagTag order ($best): $before N gap(s) before, $best_runs after.\n";
        if(open my $l, "<", "$best.log"){
                while(<$l>){ print $LOGFILE "\t\t\t\t\t$_" if /->/; }
                close $l;
        }
        return "tiled.scaffold.fasta";
}

##########

sub rotate_reference_off_contigs {
        # Rewrite a single-record reference so that it starts at a position no
        # contig alignment spans. $paf is the minimap2 output of a RagTag run
        # against the unrotated reference. Returns the new file, or undef when
        # there is nothing better than the current start.
        my ($ref, $paf, $out) = @_;
        my $margin = 500;
        my ($tlen, @aln);
        open my $pf, "<", $paf or return undef;
        while(<$pf>){
                my @f = split /\t/;
                next unless @f >= 12 && $f[10] >= 1000 && $f[11] >= 10;
                $tlen = $f[6];
                push @aln, [$f[7], $f[8]];
        }
        close $pf;
        return undef unless @aln && $tlen;

        # Candidates: the middle of each stretch of reference no contig covers
        # (largest first), then the start of each alignment.
        my @cand;
        my ($prev_end, @gaps) = (0);
        for my $al (sort { $a->[0] <=> $b->[0] } @aln){
                push @gaps, [$prev_end, $al->[0]] if $al->[0] > $prev_end;
                $prev_end = $al->[1] if $al->[1] > $prev_end;
        }
        push @cand, map { int(($_->[0] + $_->[1]) / 2) } sort { ($b->[1] - $b->[0]) <=> ($a->[1] - $a->[0]) } @gaps;
        push @cand, map { $_->[0] } sort { $a->[0] <=> $b->[0] } @aln;

        my ($best, $best_spans);
        for my $p (@cand){
                next if $p < $margin || $p > $tlen - $margin;   # effectively the current start
                my $spans = grep { $_->[0] + $margin < $p && $p < $_->[1] - $margin } @aln;
                ($best, $best_spans) = ($p, $spans) if !defined $best_spans || $spans < $best_spans;
        }
        return undef unless defined $best;

        my ($header, $seq, $records) = ("", "", 0);
        open my $in, "<", $ref or return undef;
        while(<$in>){
                chomp;
                if(/^>/){ $records++; $header = $_; }
                else{ $seq .= $_; }
        }
        close $in;
        return undef unless $records == 1 && $best < length($seq);
        open my $o, ">", $out or return undef;
        print $o "$header\n", substr($seq, $best), substr($seq, 0, $best), "\n";
        close $o;
        return $out;
}

##########

sub select_reference_plastome {
        # $query is a path relative to the current (Scaffolding) directory.
        # Writes the chosen reference to $outref and returns it, or undef.
        my ($query, $outref) = @_;
        my $gb = $FPBIN . "/GenBank_Plastomes";
        return undef unless (-e $gb && -e $query);

        # The BLAST db of the whole reference set is large and slow to build, so
        # build it once beside the reference file when that directory is
        # writable and reuse it across runs; otherwise build in the (writable)
        # CWD. A lock directory guards against two concurrent runs building the
        # shared copy at the same time: the second run just builds locally.
        # NOTE: no -parse_seqids -- the bundled multi-plastome file has headers
        # that make strict seqid parsing abort, and we don't need blastdbcmd
        # lookups because we extract the chosen record by FASTA scan.
        my $dbprefix = "gb_ref_db";
        my $shared   = "$FPBIN/GenBank_Plastomes.blastdb";
        if(-e "$shared.nal" || -e "$shared.nsq"){
                $dbprefix = $shared;
        }
        elsif(-w $FPBIN && mkdir("$shared.lock")){
                my $ok = run_optional("$BLAST/makeblastdb -in $gb -dbtype nucl -out $shared > makeblastdb.log 2>&1", "makeblastdb (reference plastomes)");
                rmdir("$shared.lock");
                $dbprefix = $shared if $ok;
        }
        if($dbprefix eq "gb_ref_db"){
                run_optional("$BLAST/makeblastdb -in $gb -dbtype nucl -out $dbprefix > makeblastdb.log 2>&1", "makeblastdb (reference plastomes)")
                        or return undef;
        }

        my $blout = "reference_selection.blastn";
        run_optional("$BLAST/blastn -query $query -db $dbprefix -outfmt \"6 sseqid bitscore\" -max_target_seqs 50 -evalue 1e-20 > $blout 2>/dev/null", "blastn (reference selection)")
                or return undef;

        # Pick the reference with the highest summed bitscore across all contigs.
        my %score;
        open my $bl, "<", $blout or return undef;
        while(<$bl>){
                chomp;
                my ($sid, $bits) = split /\t/;
                next unless defined $bits;
                $score{$sid} += $bits;
        }
        close $bl;
        return undef unless %score;

        my ($best) = sort { $score{$b} <=> $score{$a} } keys %score;
        return &extract_fasta_record($gb, $best, $outref) ? $outref : undef;
}

# ---------------------------------------------------------------------------
# afin strand-switch check.
#
# afin can fuse two contigs through a short repeat (for example a copy of
# IR-boundary sequence elsewhere in the LSC): at the repeat it follows the
# branch with the most reads, which is the double-coverage IR side, and
# everything downstream of the join ends up inverted. The pipeline then has a
# single, wrong contig and nothing downstream looks at it again. So after
# every afin run the contigs are placed on a reference plastome and any
# contig whose segments map to both strands is flagged.
#
# Two legitimate two-strand cases are excluded: the IR, whose query interval
# maps to both strands by definition, and the SSC, which is found in either
# orientation in a population of plastomes and is reported as a note, not a
# problem, when the reversed segment's reference coordinates fall inside the
# reference SSC (the shorter stretch between the two IR copies).
#
# The reference is --scaffold_reference if given, otherwise the best BLAST
# match among the bundled plastomes (chosen once and reused). Findings go to
# the progress log, the summary file and <contigs>.strand_check.txt. Returns
# the number of flagged contigs; the run continues either way.
# ---------------------------------------------------------------------------
my $strand_check_ref;
sub check_strand_switches {
	# Place the contigs on a reference plastome (bin/strand_switch_check.pl)
	# and report strand switches inside a single-copy region. With $fix set,
	# a flagged contig is corrected in the contig file itself: the reversed
	# segment is turned round in place when it sits between the two copies of
	# an inverted repeat (or between N gaps / contig ends), otherwise the
	# contig is cut at the switch points for scaffolding to put back in order.
	# The file as afin wrote it is kept as <contigs>.before_strand_fix.
	# Returns the number of contigs still flagged.
	my ($contigs, $fix) = @_;
	return 0 unless -s $contigs;
	my $checker = "$FPBIN/strand_switch_check.pl";
	return 0 unless -e $checker;
	my $ref;
	if($scaffold_reference && -s $scaffold_reference){ $ref = $scaffold_reference; }
	elsif($strand_check_ref && -s $strand_check_ref){ $ref = $strand_check_ref; }
	else{
		my $picked = &select_reference_plastome($contigs, "strand_check_reference.fsa");
		unless($picked){
			print $LOGFILE "\t\t\t\tStrand check skipped: no reference plastome could be selected.\n";
			return 0;
		}
		$strand_check_ref = File::Spec->rel2abs($picked);
		$ref = $strand_check_ref;
	}
	my $report = "$contigs.strand_check.txt";
	my $fixed  = "$contigs.strand_fixed";
	unlink($fixed);
	my $read_report = sub {
		my (%r, $fh);
		$r{$_} = [] for qw(FLAG NOTE FLIP SPLIT);
		open $fh, "<", $report or return \%r;
		while(<$fh>){ chomp; my ($k, $v) = split /\t/, $_, 2; push @{$r{$k}}, $v if defined $v && exists $r{$k}; }
		close $fh;
		return \%r;
	};
	my $r;
	{
		local $ENV{PATH} = "$BLAST:$ENV{PATH}";   # the checker calls blastn and makeblastdb by name
		run_optional("perl $checker $contigs \"$ref\" $report" . ($fix ? " $fixed" : ""), "strand_switch_check.pl") or return 0;
		$r = $read_report->();
		if($fix && -s $fixed){
			$current_runtime = localtime();
			print $LOGFILE "$current_runtime\tStrand switch inside a single-copy region of $contigs (an afin misjoin at an inverted repeat); correcting the contigs.\n";
			print $LOGFILE "\t\t\t\t$_\n" for @{$r->{FLAG}};
			for my $f (@{$r->{FLIP}}){
				my ($id, $s, $e) = split /\t/, $f;
				print $LOGFILE "\t\t\t\tTurned round $id positions $s-$e in place.\n";
			}
			for my $f (@{$r->{SPLIT}}){
				my ($id, $s, $e, $new) = split /\t/, $f;
				print $LOGFILE "\t\t\t\tCut $id: positions $s-$e written as $new.\n";
			}
			rename($report, "$contigs.before_strand_fix.strand_check.txt");
			rename($contigs, "$contigs.before_strand_fix");
			rename($fixed, $contigs);
			unlink("$contigs.fai");
			print $SUMMARY "NOTE - afin misjoin at an inverted repeat corrected in $contigs (" . scalar(@{$r->{FLIP}}) . " segment(s) turned round, " . scalar(@{$r->{SPLIT}}) . " piece(s) cut). The contigs before correction are in " . (File::Spec->splitdir(getcwd()))[-1] . "/$contigs.before_strand_fix\n";
			# check the corrected contigs
			run_optional("perl $checker $contigs \"$ref\" $report", "strand_switch_check.pl") or return 0;
			$r = $read_report->();
		}
	}
	my @flags = @{$r->{FLAG}};
	my @notes = @{$r->{NOTE}};

	$current_runtime = localtime();
	if(@flags){
		print $LOGFILE "$current_runtime\t******************WARNING: possible afin misjoin in $contigs.******************\n";
		print $LOGFILE "\t\t\t\t$_\n" for @flags;
		print $LOGFILE "\t\t\t\tDetails in $contigs.strand_check.txt.\n";
		print $SUMMARY "WARNING - possible afin misjoin (strand switch vs. reference) in $contigs: " . scalar(@flags) . " contig(s). See " . (File::Spec->splitdir(getcwd()))[-1] . "/$contigs.strand_check.txt\n";
	}
	else{
		print $LOGFILE "$current_runtime\tStrand check of $contigs against the reference: no strand switches.\n";
	}
	print $LOGFILE "\t\t\t\t$_\n" for @notes;
	return scalar @flags;
}

# Pull a single record (by first-token header id) out of a FASTA into $out.
sub extract_fasta_record {
        my ($fasta, $id, $out) = @_;
        open my $in, "<", $fasta or return 0;
        open my $o,  ">", $out   or return 0;
        my $printing = 0; my $found = 0;
        while(<$in>){
                if(/^>(\S+)/){
                        if($1 eq $id){ $printing = 1; $found = 1; }
                        elsif($printing){ last; }   # passed our record; stop
                        else{ $printing = 0; }
                }
                print $o $_ if $printing;
        }
        close $in; close $o;
        return $found;
}

##########

# Open a (possibly gzipped) reads file for streaming; returns a filehandle.
# Gzipped input is piped through pigz/gzip -dc (pigz also gets -p threads),
# which is fast and transparently handles multi-member gzip.
sub open_read_stream {
        my ($file) = @_;
        my $fh;
        if($file =~ /\.gz$/){
                my @cmd = ($PIGZ);
                push @cmd, "-p", $threads if $PIGZ =~ /pigz/;
                push @cmd, "-dc", $file;
                open($fh, "-|", @cmd) or die "ERROR: cannot decompress $file with $PIGZ: $!\n";
        }
        else{
                open($fh, "<", $file) or die "ERROR: cannot open $file: $!\n";
        }
        return $fh;
}

# Append a (possibly gzipped) reads file onto $dst, decompressing with
# pigz/gzip when needed. Used by the 'skip trim' path.
sub append_reads {
        my ($src, $dst) = @_;
        if($src =~ /\.gz$/){
                my $p = $PIGZ;
                $p .= " -p $threads" if $PIGZ =~ /pigz/;
                system("$p -dc '$src' >> '$dst'") == 0
                        or die "ERROR: failed to decompress $src into $dst\n";
        }
        else{
                system("cat '$src' >> '$dst'") == 0
                        or die "ERROR: failed to read $src into $dst\n";
        }
}


# Copy the first $n records of a (possibly gzipped) FASTQ into $dst; returns
# the number of records written.
sub copy_head {
	my ($src, $dst, $n) = @_;
	my $in = open_read_stream($src);
	open my $out, ">", $dst or die "ERROR: cannot write $dst: $!\n";
	my $count = 0;
	while(my $h = <$in>){
		my $s = <$in>; my $plus = <$in>; my $q = <$in>;
		last unless defined $q;
		print $out $h, $s, $plus, $q;
		last if ++$count >= $n;
	}
	close $in; close $out;
	return $count;
}

# Exact record count of a (possibly gzipped) FASTQ, via a line count.
sub count_fastq_records {
	my ($file) = @_;
	my $cmd = ($file =~ /\.gz$/)
	        ? "$PIGZ" . ($PIGZ =~ /pigz/ ? " -p $threads" : "") . " -dc '$file' | wc -l"
	        : "wc -l < '$file'";
	my $lines = capture_cmd($cmd, "read count of $file");
	$lines =~ s/\s+//g;
	return int($lines / 4);
}

##########

# bowtie2 read arguments for whichever trimmed files exist under $trim_dir
# (paired, unpaired, or both). Returns undef when there are no reads at all.
# Replaces four hand-written if/elsif chains, one of which (the reassembly
# branch) assumed an unpaired file always existed for paired-end runs.
sub trimmed_read_args {
	my ($trim_dir) = @_;
	my $p1 = "$trim_dir/$name.trimmed_P1.fq";
	my $p2 = "$trim_dir/$name.trimmed_P2.fq";
	my $up = "$trim_dir/$name.trimmed_UP.fq";
	my $have_pe = (-s $p1 && -s $p2) ? 1 : 0;
	my $have_up = (-s $up) ? 1 : 0;
	return undef unless $have_pe || $have_up;
	my $args = " --al map_hits.fq";
	$args .= " --al-conc map_pair_hits.fq -1 $p1 -2 $p2" if $have_pe;
	$args .= " -U $up" if $have_up;
	return $args;
}

# bowtie2 --al-conc keeps only pairs aligned concordantly. Two other kinds of
# pair are plastid just the same:
#   - one mate aligned, the other not: the other mate lies in sequence the
#     reference does not have (an insertion, a divergent spacer, a region
#     missing from a draft reference);
#   - both aligned, but not concordantly: the mates fall on different reference
#     sequences, across the ends of a linear reference, or across a rearrangement.
# Without them coverage falls to zero within a read length of every place where
# the sample differs from the reference, and the assembly breaks there no
# matter how deep the library is. They are appended to the mapped-pair files,
# so SPAdes, afin and the IR rebuild all see them. Mates are adjacent in the
# bowtie2 SAM. Returns (pairs with one mate aligned, pairs aligned but not concordant).
sub rescue_mates {
	my ($sam, $out1, $out2) = @_;
	return (0, 0) unless -s $sam;
	open(my $in, "<", $sam) or return (0, 0);
	open(my $o1, ">>", $out1) or die "ERROR: cannot write $out1: $!\n";
	open(my $o2, ">>", $out2) or die "ERROR: cannot write $out2: $!\n";
	my ($half, $disc) = (0, 0);
	my @held;                                 # the first mate of a pair being rescued
	while(<$in>){
		next if /^\@/;
		my @f = split /\t/, $_, 12;
		next unless @f >= 11;
		my $fl = $f[1];
		next unless $fl & 1;                    # paired reads only
		next if $fl & 0x900;                    # secondary / supplementary
		next if $fl & 2;                        # concordant: already kept by bowtie2
		next if ($fl & 4) && ($fl & 8);         # neither mate aligned
		my ($s, $q) = ($f[9], $f[10]);
		if($fl & 16){ $s = reverse $s; $s =~ tr/ACGTNacgtn/TGCANtgcan/; $q = reverse $q; }
		my $rec = [$f[0], ($fl & 64) ? 1 : 2, "\@$f[0]\n$s\n+\n$q\n", (($fl & 4) || ($fl & 8)) ? 1 : 0];
		if(@held && $held[0] eq $rec->[0] && $held[1] != $rec->[1]){
			my ($r1, $r2) = $held[1] == 1 ? (\@held, $rec) : ($rec, \@held);
			print $o1 $r1->[2];
			print $o2 $r2->[2];
			if($rec->[3]){ $half++; } else{ $disc++; }
			@held = ();
		}
		else{ @held = @$rec; }
	}
	close $in; close $o1; close $o2;
	return ($half, $disc);
}

sub build_bowtie2_indices {

	my $bowtie_index = $_[0];
	my @terms = grep { length } map { my $t = $_; $t =~ s/^\s+|\s+$//g; $t =~ s/_/ /g; $t } split /,/, $bowtie_index;

	# A two-word term ("Sorghum bicolor", or Sorghum_bicolor) names a species:
	# every accession of that species is used, and the first one also becomes
	# the reference for scaffolding and the strand check unless
	# --scaffold_reference was given. Single words match any taxonomic rank as
	# whole tokens (genus, species epithet, tribe, subfamily, family, order),
	# case-insensitively, one plastome per genus among the matches.
	my @species_terms = map { [ map { lc } split /\s+/, $_ ] } grep { /\s/ } @terms;
	my @word_terms    = grep { !/\s/ } @terms;
	(my $index_label = join("_", @terms)) =~ s/\s+/_/g;
	$bowtie_index = $index_label if @terms;
	my $term_re = @word_terms ? '(?:^|\s)(?:' . join("|", map { quotemeta(lc $_) } @word_terms) . ')(?:\s|$)' : undef;
	my $want_all = ((!defined $term_re && !@species_terms) || $bowtie_index =~ /^all$/i || $bowtie_index =~ /^genbank$/i) ? 1 : 0;

	# Taxonomy source. The current database uses bare-accession headers with a
	# sidecar metadata TSV (accession genus species tribe subfamily family order
	# source). Load it if present. If it's absent, fall back to the legacy
	# rich-header behavior so an older database (taxonomy encoded in the defline)
	# still works with this script -- and vice versa.
	my %order_of;    # accession -> order
	my %genus_of;    # accession -> genus (for one-per-genus reduction)
	my %species_of;  # accession -> species epithet (for "Genus species" terms)
	my %tax_blob;    # accession -> lowercased taxonomy string, for --bowtie_index matching
	my $metafile = $FPBIN."/GenBank_Plastomes.metadata.tsv";
	if(open my $mfh, "<", $metafile){
		my $hdr = <$mfh>;   # column header
		while(<$mfh>){
			chomp;
			next unless length;
			my @c = split /\t/;
			my $acc = $c[0];
			next unless defined $acc && length $acc;
			$order_of{$acc} = (defined $c[6] ? $c[6] : "");
			$genus_of{$acc} = (defined $c[1] ? $c[1] : "");
			$species_of{$acc} = (defined $c[2] ? $c[2] : "");
			$tax_blob{$acc} = lc join(" ", grep { defined } @c[1..$#c]);
		}
		close $mfh;
	}
	my $have_meta = %order_of ? 1 : 0;
	unless($have_meta){
		print $LOGFILE "\t\t\t\tNo metadata table ($metafile) found; using legacy header-encoded taxonomy.\n";
	}

	my $gbfile = $FPBIN."/GenBank_Plastomes";
	my $outfsa = $bowtie_index.".fsa";

	# Per-record taxonomy for a header line: (accession, order, genus, tokens, species).
	my $taxonomy_of = sub {
		my ($hdr) = @_;
		my ($acc) = $hdr =~ /^>(\S+)/;
		$acc = "" unless defined $acc;
		if($have_meta && exists $order_of{$acc}){
			return ($acc, $order_of{$acc}, lc $genus_of{$acc}, $tax_blob{$acc}, lc $species_of{$acc});
		}
		# legacy rich header: Genus_species_tribe_subfamily_family_order_ACC_source
		(my $blob = $acc) =~ s/_/ /g;
		my ($order) = $hdr =~ /_(.*?ales)_/;
		my @tok = split /_/, $acc;
		my $genus   = defined $tok[0] ? lc $tok[0] : "";
		my $species = defined $tok[1] ? lc $tok[1] : "";
		return ($acc, (defined $order ? $order : ""), $genus, lc $blob, $species);
	};

	# Stream the database, writing every record for which $keep->() is true.
	# Returns the number of records written.
	my $write_selected = sub {
		my ($keep) = @_;
		open my $in,  "<", $gbfile or die "Fast-Plast: cannot open $gbfile: $!\n";
		open my $out, ">", $outfsa or die "Fast-Plast: cannot write $outfsa: $!\n";
		my $printing = 0; my $n = 0;
		while(<$in>){
			if(/^>/){
				$printing = $keep->($_) ? 1 : 0;
				$n++ if $printing;
			}
			print $out $_ if $printing;
		}
		close $in; close $out;
		return $n;
	};

	my $written = 0;
	unless($want_all){
		# One sequence per unique genus among the matching taxa. Pulling every
		# plastome for a broad taxon (e.g. all Poales) builds a needlessly large
		# index; one representative per genus keeps the diversity that matters
		# for read reduction while staying small. Sequences whose genus is
		# unknown are kept (not collapsed), so no reference is silently dropped.
		my %used_genus;
		my @species_hits;
		$written = $write_selected->(sub {
			my ($acc, undef, $genus, $blob, $species) = $taxonomy_of->($_[0]);
			for my $st (@species_terms){
				if($genus eq $st->[0] && $species eq $st->[1]){
					push @species_hits, $acc;
					return 1;                       # every accession of a named species
				}
			}
			return 0 unless defined $term_re && $blob =~ /$term_re/;
			return 1 if $genus eq "" || $genus eq "na";
			return 0 if $used_genus{$genus}++;
			return 1;
		});
		if(@species_hits){
			print $LOGFILE "\t\t\t\t" . scalar(@species_hits) . " accession(s) of the named species: @species_hits.\n";
			if($scaffold_reference){
				print $LOGFILE "\t\t\t\t--scaffold_reference was given, so $scaffold_reference stays the scaffolding and strand-check reference.\n";
			}
			else{
				my $reffile = $name . ".species_reference.fsa";
				if(extract_fasta_record($gbfile, $species_hits[0], $reffile)){
					$scaffold_reference = File::Spec->rel2abs($reffile);
					print $LOGFILE "\t\t\t\tUsing $species_hits[0] as the reference for scaffolding and the strand check (skips the database-wide reference search).\n";
				}
			}
		}
		if($written){
			print $LOGFILE "\t\t\t\t$written plastomes matching '$bowtie_index' used to make bowtie2 indices" . (@word_terms ? " (one per genus for rank terms)" : "") . ".\n";
		}
		else{
			print $LOGFILE "\t\t\t\tNo plastomes in the database match '$bowtie_index'. Using one representative from each order to make bowtie2 indices.\n";
			$want_all = 1;
		}
	}
	if($want_all){
		my %used_order;
		$written = $write_selected->(sub {
			my (undef, $order) = $taxonomy_of->($_[0]);
			return 0 if $order eq "";
			return 0 if $used_order{$order}++;
			return 1;
		});
		print $LOGFILE "\t\t\t\t$written plastomes (one per order) used to make bowtie2 indices.\n";
	}
	if($written == 0){
		print $LOGFILE "\t\t******************ERROR: no reference plastomes could be selected from $gbfile.\n";
		die "Fast-Plast: no reference plastomes could be selected from $gbfile (is the database intact?).\n";
	}

	my $build_bowtie2_exec = $BOWTIE2 . "-build " . $outfsa . " " . $name . "_bowtie";
	run_cmd($build_bowtie2_exec, "bowtie2-build");
	$bowtie_index=$name . "_bowtie";
	return($bowtie_index);
}

##########

sub count_lines {

	my $total_lines;
	open my $lfile, "<", $_[0];
	while(<$lfile>){
		chomp;
		$total_lines++;
	}
	return($total_lines);
}




##########

# afin can return a whole plastome as one contig that passes through the IR
# once (LSC-IR-SSC): the two IR copies collapse in the assembly graph. Such a
# contig has no inverted repeat, so sequence_based_ir_id.pl finds no IR and
# orientation fails. bin/coverage_ir_expand.pl finds the IR from read coverage
# (about twice the single-copy depth), places its ends with reads spanning the
# two missing junctions, and writes SC1 + IR + SC2 + revcomp(IR). It refuses
# (and nothing changes) when the contig already holds both copies or the reads
# do not support the junctions. The rebuilt sequence replaces the contig file
# under the same name; the original is kept as <file>.before_ir_rebuild.
# Called only after orientation has failed. Returns 1 if it rebuilt the contig.
sub rebuild_single_ir_copy {
	my ($contigs) = @_;
	return 0 unless -s $contigs && &count_contigs($contigs) == 1;
	my @reads = glob("../2_Bowtie_Mapping/map_*");
	return 0 unless @reads;
	my $out = "$contigs.ir_rebuilt.fa";
	my $rep = "$contigs.ir_rebuild.txt";
	unlink($out);
	my $cmd = "perl $FPBIN/coverage_ir_expand.pl $contigs $out $rep @reads";
	print $LOGFILE "\t\t\t\tRunning: $cmd\n";
	my $rc = system($cmd);
	my $note = "";
	if(open my $r, "<", $rep){ $note = <$r> // ""; chomp $note; close $r; }
	$note =~ s/^(NOT_)?APPLIED\t//;
	$current_runtime = localtime();
	$single_ir_seen = 1 if ($rc == 0 || ($rc >> 8) == 3) && -s $out;
	if(($rc >> 8) == 3 && -s $out){
		# The contig ends in the IR and the second single-copy region is
		# missing (a short SSC, e.g. an IR expanded over most of it): the
		# rebuild holds 100 N in its place. Keep it only if the walk through
		# the SPAdes contigs fills that gap.
		print $LOGFILE "\t\t\t\tSingle IR copy at the contig end, second single-copy region missing ($note); filling it from the SPAdes contigs.\n";
		my $runs_before = count_n_runs($contigs) // 0;
		if(&fill_n_gaps($out, "../3_Spades_Assembly/spades_iter1/contigs.fasta", "../2_Bowtie_Mapping/map_*") && (count_n_runs($out) // 0) <= $runs_before){
			$note .= "; second single-copy region filled from the SPAdes contigs";
			$rc = 0;
		}
		else{
			print $LOGFILE "\t\t\t\tSingle-IR-copy rebuild not applied: the second single-copy region could not be filled.\n";
			return 0;
		}
	}
	# a gap the contig already held is carried into the rebuild; try it again
	&fill_n_gaps($out, "../3_Spades_Assembly/spades_iter1/contigs.fasta", "../2_Bowtie_Mapping/map_*") if $rc == 0 && -s $out && count_n_runs($out);
	if($rc == 0 && -s $out){
		print $LOGFILE "$current_runtime\tOne contig with a single IR copy: second IR copy rebuilt from read coverage and junction reads ($note).\n";
		print $SUMMARY "NOTE - one-contig assembly with a single IR copy; second IR copy rebuilt from reads: $note\n";
		rename($contigs, "$contigs.before_ir_rebuild");
		rename($out, $contigs);
		unlink("$contigs.fai");
		return 1;
	}
	print $LOGFILE "\t\t\t\tSingle-IR-copy rebuild not applied: $note\n";
	return 0;
}

##########

# Finish a plastome that has no inverted repeat (clovers and the other
# IR-lacking legumes, conifers ...). There are no LSC/IR/SSC regions, so
# orientate_plastome has nothing to work on; bin/irless_closure.pl instead
# closes the single contig into a circle (its two ends overlap, or a walk
# through the SPAdes contigs joins them; N gaps are filled the same way) and
# starts it at the trnH-GUG upstream of psbA. If the contig as assembled does
# not close, its ends are extended with afin (no fusion) and the test is
# repeated. $forced is true under
# --no_ir; otherwise this is the last fallback after orientation has failed,
# and a circle holding an inverted repeat longer than $IRLESS_MAX_IR is refused
# (a plastome with an IR that did not orient for some other reason).
# With $graph (--no_ir, before afin is run at all) there is no contig yet:
# the circle is built from the SPAdes contigs alone, the single-copy ones in
# the order the reference gives, joined through the repeats between them. If
# the SPAdes graph has dead ends the result is a line; afin extends its ends
# and the closure is tried on that.
# Called from a directory one level below the run directory. Writes
# <name>_FULLCP.fsa into $path_to_final and returns 1, or returns 0 and
# leaves everything as it was.
sub close_irless_plastome {
	my ($contigs, $path_to_final, $forced, $graph) = @_;
	unless($graph || (-s $contigs && &count_contigs($contigs) == 1)){
		print $LOGFILE "\t\t\t\tNo closure without an IR attempted: the assembly is not a single contig.\n" if $forced;
		return 0;
	}
	my $final_seq = $name . "_FULLCP.fsa";
	my $rep = $name . "_irless_closure.txt";
	my $max_ir = $forced ? "" : " max_ir=$IRLESS_MAX_IR";
	# the SPAdes contigs: the walk across a repeat that afin could not leave
	my $spades = -s "../3_Spades_Assembly/spades_iter1/contigs.fasta" ? " spades=../3_Spades_Assembly/spades_iter1/contigs.fasta" : "";
	my $note = "";
	my $closed = 0;
	my $extended = 0;
	my $ref = ($graph && $scaffold_reference && -s $scaffold_reference) ? " ref=\"$scaffold_reference\"" : "";
	unlink("$final_seq.path.fa");
	for my $pass (1, 2){
		my $input = $graph ? "none" : $contigs;
		my $mode = ($graph && $pass == 1) ? " graph=1$ref" : "";
		if($pass == 2){
			# not closed as assembled: let afin extend both ends of the contig
			# (under $graph, of the line the SPAdes contigs gave, if they gave one)
			$contigs = "$final_seq.path.fa" if $graph;
			last unless -s $contigs;
			my @reads = glob("../2_Bowtie_Mapping/map_*");
			last unless @reads;
			my $extension = int($maxsize * 0.75);
			my $afin_exec = "$AFIN_DIR/afin -c $contigs -r ../2_Bowtie_Mapping/map_* -l 50 -f .1 -d 100 -x $extension -p 15 -i 2 -t $threads -o ${name}_irless --no_fusion";
			print $LOGFILE "\t\t\t\t" . ($graph ? "Not closed from the SPAdes contigs alone" : "The contig does not close as assembled") . " ($note); extending the contig ends with afin.\n";
			print $LOGFILE "\t\t\t\tUsing command $afin_exec.\n";
			run_cmd($afin_exec, "afin (IR-less closure)");
			$input = $name . "_irless_iter0.fa";
			last unless -s $input;
			$extended = 1;
		}
		unlink($final_seq);
		my $cmd = "perl $FPBIN/irless_closure.pl $input $final_seq $rep $name genes=$posgenes$spades$max_ir$mode";
		print $LOGFILE "\t\t\t\tRunning: $cmd\n";
		my $rc = system($cmd);
		$note = "";
		if(open my $r, "<", $rep){ $note = <$r> // ""; chomp $note; close $r; }
		$note =~ s/^(NOT_)?APPLIED\t//;
		if($rc == 0 && -s $final_seq){ $closed = 1; last; }
		# a circle with a long inverted repeat is not IR-less; extending cannot change that
		last if $note =~ /inverted repeat of about/;
	}
	$current_runtime = localtime();
	unless($closed){
		print $LOGFILE "$current_runtime\tPlastome not finished as one without an IR: $note.\n" if $forced || $extended;
		print $LOGFILE "\t\t\t\tIf this plastome has an inverted repeat, run without --no_ir.\n" if $forced;
		return 0;
	}
	print $LOGFILE "$current_runtime\t" . ($forced ? "--no_ir: plastome" : "No inverted repeat found; plastome") . " finished as a circle without an IR ($note" . ($extended ? "; contig ends extended with afin first" : "") . ").\n";
	print $SUMMARY "NOTE - plastome finished without an inverted repeat" . ($forced ? " (--no_ir)" : " (no IR found; the contig closes on itself)") . ": $note\n";
	my ($percent_recovered_genes, $contigs_db_genes) = &cpgene_recovery($final_seq);
	my %contigs_db_genes = %$contigs_db_genes;
	$percent_recovered_genes = $percent_recovered_genes * 100;
	print $LOGFILE "\t\t\t\t$percent_recovered_genes\% of known angiosperm chloroplast genes were recovered in $final_seq.\n";
	open my $cpcomposition, ">", "Chloroplast_gene_composition_of_final_chloroplast_sequence.txt";
	for my $contig_name (sort keys %contigs_db_genes){
		for my $gene_name (sort keys %{$contigs_db_genes{$contig_name}}){
			print $cpcomposition "$contig_name\t$gene_name\n";
		}
	}
	close($cpcomposition);
	my $flen = 0;
	open my $fin, "<", $final_seq;
	while(<$fin>){ chomp; next if /^>/; $flen += length $_; }
	close($fin);
	print $SUMMARY "Total Chloroplast Genome Length:\t$flen\n";
	my ($longest_ir) = $note =~ /longest inverted repeat (\d+) bp/;
	if(defined $longest_ir && $longest_ir > $IRLESS_MAX_IR){
		# only reachable under --no_ir: the fallback refuses such a circle
		print $SUMMARY "WARNING - --no_ir was given, but the plastome holds an inverted repeat of about $longest_ir bp. It is complete and starts at trnH-GUG, but was not split into LSC, IR and SSC; run without --no_ir for that.\n";
		print $LOGFILE "\t\t\t\tWARNING - --no_ir was given, but the plastome holds an inverted repeat of about $longest_ir bp; run without --no_ir to have it split into LSC, IR and SSC.\n";
	}
	else{
		print $SUMMARY "Inverted Repeat Size:\t0 (no inverted repeat)\n";
	}
	mkdir("$path_to_final");
	rename($final_seq, $path_to_final.$final_seq);
	rename("Chloroplast_gene_composition_of_final_chloroplast_sequence.txt", $path_to_final."Chloroplast_gene_composition_of_final_contigs.txt");
	return 1;
}

##########

sub count_contigs {
	my %contig_lengths;
	my $afin_contig;
	my $lmax_afin=0;
	my $lmin_afin=100000000;

	open my $afin_file, "<", $_[0];
	while(<$afin_file>){
		chomp;
		if(/>/){
			if(/len_(\d+)/){
			my $afinlen=$1;
			if($lmax_afin < $afinlen){
				$lmax_afin = $afinlen;
			}
			if($lmin_afin > $afinlen){
				$lmin_afin = $afinlen;
			}
			$contig_lengths{$_}=$afinlen;
			}
			else{
			$contig_lengths{$_}=1;
			}
		}
	}
	my $total_afin_contigs = keys %contig_lengths;
	return ($total_afin_contigs);
}
#########
sub afin_wrap {
	my $current_afin=$_[0];
	
my $extension = int($maxsize*0.75);
my ($total_afin_contigs, $max_afin, $min_afin);

if($_[1]){
	($total_afin_contigs, $max_afin, $min_afin)  = &run_afin(50,100,15,2,$_[0],$extension, "extend");
}
else{
	($total_afin_contigs, $max_afin, $min_afin)  = &run_afin(50,100,15,2,$_[0],$extension);
}
print $LOGFILE "\t\t\t\tAfter afin, there are $total_afin_contigs contigs with a maximum size of $max_afin and a minimum size of $min_afin.\n";
$current_runtime = localtime();
print $LOGFILE "$current_runtime\tRemoving nested contigs.\n";
my $gotofinish;
if( $total_afin_contigs > 1){
	$current_afin = $name . "_afin_iter0.fa";

	run_cmd("$BLAST/makeblastdb -in $current_afin -dbtype nucl", "makeblastdb");
	my $blast_afin_exec = $BLAST . "blastn -query " . $current_afin . " -db " . $current_afin . " -evalue 1e-40 -outfmt 6 -max_target_seqs 1000000 > " . $current_afin . ".blastn";
	run_cmd($blast_afin_exec, "blastn");

	&remove_nested($current_afin, $current_afin.".blastn");
	
	$total_afin_contigs = &count_contigs($current_afin);

	
	my ($percent_recovered_genes, $contigs_db_genes) = &cpgene_recovery($current_afin);
	my %contigs_db_genes = %$contigs_db_genes;
	if ($total_afin_contigs > 1){
		&remove_contamination($current_afin, \%contigs_db_genes);
	}

	$total_afin_contigs = &count_contigs($current_afin);
	($percent_recovered_genes, $contigs_db_genes) = &cpgene_recovery($current_afin);
	%contigs_db_genes = %$contigs_db_genes;

	if ($total_afin_contigs > 1){
		($percent_recovered_genes, $contigs_db_genes) = &cpgene_recovery($current_afin);
		%contigs_db_genes = %$contigs_db_genes;
		$percent_recovered_genes=$percent_recovered_genes*100;
		print $LOGFILE "\t\t\t\t$percent_recovered_genes\% of known angiosperm chloroplast genes were recovered in $current_afin.\n";

	if(@p1_array){
		$current_afin = &scaffolding($current_afin,$name);
		rename($current_afin, $name.".final.scaffolds.fasta");
		$current_afin=$name.".final.scaffolds.fasta";
		$total_afin_contigs = &count_contigs($current_afin);
		if($total_afin_contigs > 1){
				open my $cpcomposition, ">", "Chloroplast_gene_composition_of_final_contigs.txt";
			for my $contig_name (sort keys %contigs_db_genes){
				for my $gene_name (sort keys %{$contigs_db_genes{$contig_name}}){
						print $cpcomposition "$contig_name\t$gene_name\n";
				}
			}
			close ($cpcomposition);
				mkdir("../Final_Assembly");
				rename($current_afin, "../Final_Assembly/".$current_afin);
				rename("Chloroplast_gene_composition_of_final_contigs.txt", "../Final_Assembly/Chloroplast_gene_composition_of_final_contigs.txt");
				chdir("../Final_Assembly");
				my $temppwd = `pwd`;
                                chomp($temppwd);
                                $temppwd .= "/". $current_afin;	
				print $LOGFILE "\t\t\t\tCannot scaffold contigs into a single piece.  Coverage is too low or poorly distributed across plastome. Best contigs are in $temppwd\. A list of genes in each contig can be found in \"Chloroplast_gene_composition_of_final_contigs.txt\"\.\n";
				die "Fast-Plast: could not scaffold the contigs into a single plastome (coverage too low or uneven, or the reference was too distant). Best contigs are in Final_Assembly/. See the run log for details.\n";
		}
	}
	else{
		open my $cpcomposition, ">", "Chloroplast_gene_composition_of_final_contigs.txt";
			for my $contig_name (sort keys %contigs_db_genes){
				for my $gene_name (sort keys %{$contigs_db_genes{$contig_name}}){
						print $cpcomposition "$contig_name\t$gene_name\n";
				}
			}
			close ($cpcomposition);
				mkdir("../Final_Assembly");
				rename($current_afin, "../Final_Assembly/".$current_afin);
				rename("Chloroplast_gene_composition_of_final_contigs.txt", "../Final_Assembly/Chloroplast_gene_composition_of_final_contigs.txt");
				chdir("../Final_Assembly");
				my $temppwd = `pwd`;
                                chomp($temppwd);
                                $temppwd .= "/". $current_afin;	
				print $LOGFILE "\t\t\t\tCannot scaffold contigs into a single piece.  Coverage is too low or poorly distributed across plastome. Best contigs are in $temppwd\. A list of genes in each contig can be found in \"Chloroplast_gene_composition_of_final_contigs.txt\"\.\n";
				die "Fast-Plast: could not scaffold the contigs into a single plastome (coverage too low or uneven, or the reference was too distant). Best contigs are in Final_Assembly/. See the run log for details.\n";
	}
	}	

	else{

		my ($percent_recovered_genes, $contigs_db_genes) = &cpgene_recovery($current_afin);
		my %contigs_db_genes = %$contigs_db_genes;
		$percent_recovered_genes=$percent_recovered_genes*100;
		print $LOGFILE "\t\t\t\t$percent_recovered_genes\% of known angiosperm chloroplast genes were recovered in $current_afin.\n";
		open my $cpcomposition, ">", "Chloroplast_gene_composition_of_afin_contigs_nested_removed.txt";
			for my $contig_name (sort keys %contigs_db_genes){
				for my $gene_name (sort keys %{$contigs_db_genes{$contig_name}}){
						print $cpcomposition "$contig_name\t$gene_name\n";
				}
			}
		close ($cpcomposition);
	
	}	




}
    


else{
	$current_afin = $name . "_afin_iter0.fa";
	
	my ($percent_recovered_genes, $contigs_db_genes) = &cpgene_recovery($current_afin);
	my %contigs_db_genes = %$contigs_db_genes;
	$percent_recovered_genes=$percent_recovered_genes*100;
	print $LOGFILE "\t\t\t\t$percent_recovered_genes\% of known angiosperm chloroplast genes were recovered in $current_afin.\n";
	open my $cpcomposition, ">", "Chloroplast_gene_composition_of_afin_contigs.txt";
			for my $contig_name (sort keys %contigs_db_genes){
				for my $gene_name (sort keys %{$contigs_db_genes{$contig_name}}){
						print $cpcomposition "$contig_name\t$gene_name\n";
				}
			}
	close ($cpcomposition);
}
return($current_afin);
}
#########
sub run_afin {
	###Sub must be given number of iterations, trim length, and number of reads needed to fuse contigs.
	my $extension = $_[5];
	my $afin_exec;
	if($_[6]){
		 $afin_exec = $AFIN_DIR . "/afin -c " . $_[4] . " -r ../2_Bowtie_Mapping/map_* -l " . $_[0] . " -f .1 -d " . $_[1] . " -x " . $extension . " -p " . $_[2] . " -i " . $_[3] . " -t " . $threads . " -o ". $name . "_afin --no_fusion";
	}
	else{	
		 $afin_exec = $AFIN_DIR . "/afin -c " . $_[4] . " -r ../2_Bowtie_Mapping/map_* -l " . $_[0] . " -f .1 -d " . $_[1] . " -x " . $extension . " -p " . $_[2] . " -i " . $_[3] . " -t " . $threads . " -o ". $name . "_afin";
	}
	print $LOGFILE "\t\t\t\tUsing command $afin_exec.\n";
	run_cmd($afin_exec, "afin");

	my %contig_lengths;
	my $afin_contig;
	my $max_afin=0;
	my $min_afin=100000000;
	my $iter_num=0;
	for my $input (@_){
		my $temp_count = ($input =~ tr/,//);
		if ($temp_count > $iter_num){
			$iter_num = $temp_count;
		}	
	}
	# afin can misjoin at repeats; place its output on a reference and correct
	# strand switches before anything downstream trusts it. Done before the
	# contigs are counted, because a correction can cut a contig in two.
	check_strand_switches($name . "_afin_iter".$iter_num.".fa", 1);
	open my $afin_file, "<", $name . "_afin_iter".$iter_num.".fa";
	while(<$afin_file>){
		chomp;
		if(/>/){
			/len_(\d+)/;
			my $afinlen=$1;
			$contig_lengths{$_}=$afinlen;
			if($max_afin < $afinlen){
				$max_afin = $afinlen;
			}
			if($min_afin > $afinlen){
				$min_afin = $afinlen;
			}
		}
	}
	my $total_afin_contigs = keys %contig_lengths;
	return ($total_afin_contigs, $max_afin, $min_afin);
}

##########

sub cpgene_recovery {
	$current_runtime = localtime(); 
	
	print $LOGFILE "$current_runtime\tChecking chloroplast gene recovery in contigs.\n";
	my $current_afin = $_[0];
	my %chloroplast_db_genes;
	# Gene set: $posgenes (the bundled angiosperm set unless --posgenes was
	# given). Previously this sub hard-coded the bundled file, so a custom
	# gene set was never actually used for orientation.
	open my $cpdbgenes, "<", $posgenes or die "Fast-Plast: cannot open gene file $posgenes: $!\n";
	while(<$cpdbgenes>){
		chomp;
		if(/>/){
			/>(.*?)\_/;
			$chloroplast_db_genes{$1}=1;
		}
	}
	close $cpdbgenes;
	# Build the BLAST db once per working directory instead of on every call.
	unless(-e "Angiosperm_Chloroplast_Genes.nsq"){
		run_cmd("$BLAST/makeblastdb -in $posgenes -dbtype nucl -out Angiosperm_Chloroplast_Genes", "makeblastdb");
	}
	my $blast_afin_exec = $BLAST . "blastn -query " . $current_afin . " -db Angiosperm_Chloroplast_Genes -evalue 1e-40 -outfmt 6 -max_target_seqs 1000000 > " . $current_afin."_positional_genes" . ".blastn";
	run_cmd($blast_afin_exec, "blastn");
	my $total_chloroplast_db_genes= scalar keys %chloroplast_db_genes;

	my %hit_chloroplast_db_genes;
	my %contigs_db_genes;
	open my $hitcpdbgenes, "<", $current_afin . "_positional_genes" .".blastn";
	while(<$hitcpdbgenes>){
		chomp;
		my @tarray = split /\s+/;
		$tarray[1] =~ /(.*?)\_/;
		$hit_chloroplast_db_genes{$1}=1;
		$contigs_db_genes{$tarray[0]}{$1}=1;
	}
	my $total_hit_chlorplast_db_genes= scalar keys %hit_chloroplast_db_genes;
	my $percent_recovered_genes = $total_hit_chlorplast_db_genes/$total_chloroplast_db_genes;

	
	return ($percent_recovered_genes, \%contigs_db_genes);

	
}

##########

sub remove_nested {
        
        my $temp_contigsfile = $_[0]; #fasta file of contigs that were blasted against themselves
        my $temp_blastfile = $_[1]; #blast file of self blast
        my %delete_contigs;
        my %blast_scores;
          my %temp_seqs;

        my $tesid;
        open my $tsfile, "<", $temp_contigsfile;
        while(<$tsfile>){
                chomp;
                if(/>/){
                        $tesid = substr($_, 1);
                }
                else{
                        $temp_seqs{$tesid}.=$_;
                }
        }

        open my $checkblast, "<", $temp_blastfile;
        while(<$checkblast>){
                chomp;
                my @tarray = split /\s+/;
                if($tarray[0] eq $tarray[1]){
                        next;
                }
                my $len1 = length($temp_seqs{$tarray[0]});
                my $len2 = length($temp_seqs{$tarray[1]});

                my $max = 0;
                my $min = 0;

                if ($len1 > $len2){
                        $max = $len1;
                        $min = $len2;
                }
                else{
                        $max = $len2;
                       $min =  $len1;
                }

                if($max == $len1 && $len1 != $len2){
                        next;
                }

                my $qstart;
                my $qstop;
                my $qhit = $tarray[7]-$tarray[6];
                
                if($qhit < 0){
                        $qstart=$tarray[7];
                        $qstop=$tarray[6];
                        $qhit=abs($qhit);
                }
                else{
                        $qstart=$tarray[6];
                        $qstop=$tarray[7];
                }

                my $shit = $tarray[9]-$tarray[8];
                if(exists $blast_scores{$tarray[0]}{$tarray[1]}){
                        for (my $i=$qstart-1; $i <= ($qstop-1); $i++){
                                $blast_scores{$tarray[0]}{$tarray[1]}{$i}++;
                        }
                }
                elsif(exists $blast_scores{$tarray[1]}{$tarray[0]}){
                        for (my $i=$qstart-1; $i <= ($qstop-1); $i++){
                                $blast_scores{$tarray[1]}{$tarray[0]}{$i}++;
                        }
                }
                else{
                        for (my $j=0; $j<$min; $j++){
                                $blast_scores{$tarray[0]}{$tarray[1]}{$j}=0;
                        }
                        for (my $i=$qstart-1; $i <= ($qstop-1); $i++){
                                $blast_scores{$tarray[0]}{$tarray[1]}{$i}++;
                        }
                }
        }
        
        for my $blastid1 (keys %blast_scores){
                for my $blastid2 (keys %{$blast_scores{$blastid1}}){
                        my $overlap=0;
                        for my $i (keys %{$blast_scores{$blastid1}{$blastid2}}){
                                if($blast_scores{$blastid1}{$blastid2}{$i} > 0){
                                        $overlap ++;
                                }
                        }
                        

                        my $len_min1 = length($temp_seqs{$blastid1});
			my $len_min2 = length($temp_seqs{$blastid2});
			my $true_min=1000000000;
			my $remove_seq;
			if($len_min1 < $len_min2){
				$true_min = $len_min1;
				$remove_seq=$blastid1;
			}
			else{
				$true_min = $len_min2;
				$remove_seq=$blastid2;
			}
				
                        if ($overlap/$true_min >= 0.9){
                                $delete_contigs{">".$remove_seq}=0;
                        }

                }

        }

        open my $afinout, ">", $temp_contigsfile . "_fixed";
        open my $oldafin, "<", $temp_contigsfile;

        my $tempsid;
        while(<$oldafin>){
                chomp;
                if(/>/){
                        if(exists $delete_contigs{$_}){;
                                $tempsid=();
                                next;
                        }
                        else{
                                $tempsid=$_;
                                print $afinout  "$tempsid\n";
                        }
                }
                elsif($tempsid){
                        print $afinout "$_\n";
                }
        }

         my $ftemp = $temp_contigsfile . "_fixed";
        rename($ftemp, $temp_contigsfile);

}

##########
sub remove_contamination{
	
	my $current_seq = $_[0];
	my $contigs_cp_genes = $_[1];
	my %contigs_cp_genes = %$contigs_cp_genes;

	open my $temp_seq, "<", $current_seq;
	my $tsid;
	my %seqlens;
	while(<$temp_seq>){
		chomp;
		if(/>/){
			$tsid = substr($_,1);
		}
		else{
			$seqlens{$tsid}.=$_;
		}
	}

	my %genes_by_contig;
	my %count_per_contig;
	my %delete_contigs;
	my %all_contigs;
	for my $contig_name (sort keys %contigs_cp_genes){
		for my $gene_name (sort keys %{$contigs_cp_genes{$contig_name}}){
			$count_per_contig{$contig_name}++;
			$genes_by_contig{$gene_name}{$contig_name}=1;
			$all_contigs{$contig_name}=1;
		}
	}
	for my $contig_name (keys %contigs_cp_genes){
		for my $contig_name2 (keys %contigs_cp_genes){
			if ($contig_name eq $contig_name2){
				next;
			}
			my $overlap=0;
			for my $gene_name (sort keys %{$contigs_cp_genes{$contig_name}}){
				if(exists $contigs_cp_genes{$contig_name2}{$gene_name}){
					$overlap++;
				}
			}
			my $genes1 = scalar keys %{$contigs_cp_genes{$contig_name}};
			my $genes2 = scalar keys %{$contigs_cp_genes{$contig_name2}};
                        if ($overlap/$genes1 >= 0.9 && $overlap/$genes2 <= 0.9){
				$delete_contigs{">".$contig_name}=0;
			}
			if ($overlap/$genes1 <= 0.9 && $overlap/$genes2 >= 0.9){
                                $delete_contigs{">".$contig_name2}=0;
                        }
			if ($overlap/$genes1 >= 0.9 && $overlap/$genes2 >= 0.9){
                                if(length($seqlens{$contig_name}) > length($seqlens{$contig_name2})){
					$delete_contigs{">".$contig_name2}=0;
				}
				else{
					$delete_contigs{">".$contig_name}=0;
				}
                        }
		}
	}

#	for my $gene_name (keys %genes_by_contig){
#		if(keys %{$genes_by_contig{$gene_name}}>1){
#			my $max = 0;
#			my $maxid;
			#for my $contig_name (keys %{$genes_by_contig{$gene_name}}){
			#	if($count_per_contig{$contig_name} > $max){
		#			$max = $count_per_contig{$contig_name};
			#		$maxid = $contig_name;
			#	}
			#}
#			for my $contig_name (keys %{$genes_by_contig{$gene_name}}){
#				if($contig_name ne $maxid){
#					$delete_contigs{">".$contig_name}=0;
#				}
#			}
#
#		}
#	}


	 open my $afinout, ">", $current_seq . "_fixed";
        open my $oldafin, "<", $current_seq;

        my $tempsid;
        while(<$oldafin>){
                chomp;
                if(/>/){
                        if(exists $delete_contigs{$_} || !exists $all_contigs{substr($_,1)}){ #removing contigs that do not have cp genes
                                $tempsid=();
                                next;
                        }
                        else{
                                $tempsid=$_;
                                print $afinout  "$tempsid\n";
                        }
                }
                elsif($tempsid){
                        print $afinout "$_\n";
                }
        }

        rename($current_seq."_fixed", $current_seq) or die "Fast-Plast: cannot replace $current_seq: $!\n";
}

##########
# Is the IR region of a split file a "hairpin": does it start with the reverse
# complement of sequence it also holds further on (or end with the reverse
# complement of sequence it holds earlier)? Then it is two copies of a short
# inverted repeat plus what lies between them, not one copy of an IR.
sub ir_region_is_hairpin {
	my ($split) = @_;
	my ($id, %seq);
	open my $in, "<", $split or return 0;
	while(<$in>){
		chomp;
		if(/^>(\S+)/){ $id = $1; }
		elsif(defined $id){ $seq{$id} .= uc $_; }
	}
	close $in;
	my $END = 200;
	for my $id (grep { /^ir_/ } keys %seq){
		my $s = $seq{$id};
		next if length $s < 4 * $END;
		for my $tip (substr($s, 0, $END), substr($s, -$END)){
			my $rc = reverse $tip; $rc =~ tr/ACGT/TGCA/;
			return 1 if index($s, $rc) >= 0;
		}
	}
	return 0;
}

##########
sub orientate_plastome{

        
        my $current_afin = $_[0];
        my $name = $_[1];
        my $path_to_final = $_[2];
        # 'standard': only --min_region_length; 'reduced': only the shorter
        # fallback minimums; undef: both, in that order.
        my $which_mins = $_[3];

        run_cmd("$BLAST/makeblastdb -in $posgenes -dbtype nucl -out Angiosperm_Chloroplast_Genes", "makeblastdb");

        # Regions shorter than --min_region_length are dropped when the contig is
        # split into single-copy and IR regions. A plastome with a small
        # single-copy region under that length (reduced plastomes: Viscaceae and
        # other parasites) then never shows the two single-copy regions an
        # orientation needs. Unless the user set the length, shorter minimums
        # are tried after the default has found no split; the split must still
        # be exactly two single-copy regions with the IR filling the space between.
        my @min_lengths = ($min_region_length);
        push @min_lengths, grep { $_ < $min_region_length } (5000, 2500) unless $min_region_given;
        # A one-contig assembly with a single IR copy has no split at the
        # default length either, and at a shorter one a small repeat can pass
        # for the IR (e.g. a ~7 kb "IR" with an oversized "SSC"). The caller
        # therefore tries the standard length, then the single-IR-copy rebuild,
        # and only then the shorter minimums.
        if(defined $which_mins){
        	if($which_mins eq 'rebuilt'){
        		# the second IR copy was just rebuilt, its ends placed by junction
        		# reads: a short single-copy region beside it is real (an IR
        		# expanded over most of the SSC leaves 1-2 kb)
        		push @min_lengths, 1000 unless $min_region_given || grep { $_ == 1000 } @min_lengths;
        	}
        	else{
        		@min_lengths = $which_mins eq 'standard' ? ($min_region_length) : @min_lengths[1 .. $#min_lengths];
        	}
        	return unless @min_lengths;
        }
        my $low_genes;      # best gene recovery among LSC/IR/SSC splits refused for it
        for my $mrl (@min_lengths){
        print $LOGFILE "\t\t\t\tNo LSC/IR/SSC split with regions of at least $min_region_length bp; trying a minimum region length of $mrl bp.\n" if $mrl != $min_region_length;
        for (my $i = 0; $i <=3; $i++){

        	run_cmd("perl $FPBIN/sequence_based_ir_id.pl $current_afin $name $i $mrl", "sequence_based_ir_id.pl");
        	my $split_fullname= $name ."_regions_split".$i.".fsa";
        	# Nothing left to split on (e.g. one contig with a single IR copy has no
        	# inverted repeat, so the whole contig is one SC and removing it leaves
        	# an empty file): try the next pass instead of failing in makeblastdb.
        	next unless -s $split_fullname;

        	run_cmd("$BLAST/makeblastdb -in $split_fullname -dbtype nucl", "makeblastdb");
        	my $blast_afin_exec = $BLAST . "blastn -query " . $split_fullname . " -db " . $split_fullname . " -evalue 1e-40 -outfmt 6 -max_target_seqs 1000000 > " . $split_fullname . ".blastn";
			run_cmd($blast_afin_exec, "blastn");

			&remove_nested($split_fullname,$split_fullname.".blastn");

			my $chloroplast_pieces = &count_contigs($split_fullname);

			if($chloroplast_pieces < 2){
				next;
			}
			my $exists_ssc=0;
			my $exists_ir=0;

			my %cp_piece_pos;
			open my $exists_file, "<", $split_fullname;
			while(<$exists_file>){
				chomp;
				if(/ir/){
					$exists_ir++;
					/ir_(\d+).(\d+)/;
					$cp_piece_pos{"ir"}{"len"}=$2-$1;
					
				}
				if(/sc/){
					$exists_ssc++;
					/sc_(.+)/;
					$cp_piece_pos{"sc"}{$1}=1;
					
				}
			}

			if($exists_ssc != 2){
				next;
			}
			
			if($exists_ir >1){
				next;

			}
			my @range;
			
			for my $sc_range (keys %{$cp_piece_pos{"sc"}}){		
					$sc_range =~ /(\d+).(\d+)/;
					push(@range, $1);
					push(@range, $2);
			}

			my $temp_range1 = abs($range[3]-$range[0])-2;
			my $temp_range2 = abs($range[2]-$range[1])-2;
			unless($temp_range1 && $temp_range2 && exists $cp_piece_pos{"ir"} && ($temp_range1 == $cp_piece_pos{"ir"}{"len"} || $temp_range2 == $cp_piece_pos{"ir"}{"len"})){
				next;
			}
					
			# The structure test above also passes a split that is not an IR at
			# all: two copies of a short inverted repeat (clover plastomes hold
			# pairs of 2-3 kb) with the single-copy sequence between them merged
			# into one "IR" region. On clover contigs only the gene-recovery
			# threshold below stopped such a split. One copy of a real IR does
			# not start with the reverse complement of its own end.
			if(&ir_region_is_hairpin($split_fullname)){
				print $LOGFILE "\t\t\t\tSplit refused (minimum region length $mrl bp): its IR region starts and ends with the two copies of a short inverted repeat and holds single-copy sequence between them.\n";
				next;
			}

			# cpgene_recovery runs the positional-gene BLAST itself (and writes
			# the same <split>_positional_genes.blastn the orientation script reads).
			my ($percent_recovered_genes, $contigs_db_genes) = &cpgene_recovery($split_fullname);
			my %contigs_db_genes = %$contigs_db_genes;
			$percent_recovered_genes=$percent_recovered_genes*100;

			$low_genes = $percent_recovered_genes if $percent_recovered_genes <= $min_gene_recovery && (!defined $low_genes || $percent_recovered_genes > $low_genes);
			if($percent_recovered_genes > $min_gene_recovery){
					run_cmd("perl $FPBIN/orientate_plastome_v.2.0.pl $split_fullname $split_fullname\_positional_genes.blastn $name", "orientate_plastome_v.2.0.pl");
        			my $final_seq = $name ."_FULLCP.fsa";
        			($percent_recovered_genes, $contigs_db_genes) = &cpgene_recovery($final_seq);
        			%contigs_db_genes = %$contigs_db_genes;
        			$percent_recovered_genes=$percent_recovered_genes*100;
					print $LOGFILE "\t\t\t\t$percent_recovered_genes\% of known angiosperm chloroplast genes were recovered in $final_seq.\n";
        			open my $cpcomposition, ">", "Chloroplast_gene_composition_of_final_chloroplast_sequence.txt";
                    for my $contig_name (sort keys %contigs_db_genes){
                        for my $gene_name (sort keys %{$contigs_db_genes{$contig_name}}){
                            print $cpcomposition "$contig_name\t$gene_name\n";
                        }
                    }
                    close ($cpcomposition);
                    my %pieces;
                    my $pid;

                    my $final_assembly_seq;
                    open my $fin, "<", $final_seq;
                    while(<$fin>){
			chomp;
                    	if(/>/){
                    		next;
                    	}
                    	else{
                    		$final_assembly_seq.=$_;
                    	}
                    }
                    close($fin);

                    my $flen=length($final_assembly_seq);
                    print $SUMMARY "Total Chloroplast Genome Length:\t$flen\n";

                    open my $cppieces, "<", $name."_CP_pieces.fsa";
                    while(<$cppieces>){
                    	chomp;
                    	if(/>/){

                    		$pid=substr($_,1);
                    	}
                    	else{
                    		$pieces{$pid}.=$_;
                    	}
                    }
                    if($pieces{"lsc"}){
                    	my $llen=length($pieces{lsc});
                    	print $SUMMARY "Large Single Copy Size:\t$llen\n";
                    }
                    if($pieces{"irb"}){
                    	my $llen=length($pieces{irb});
                    	print $SUMMARY "Inverted Repeat Size:\t$llen\n";
                    }
                    if($pieces{"ssc"}){
                    	my $llen=length($pieces{ssc});
                    	print $SUMMARY "Small Single Copy Size:\t$llen\n";
                    }
                    %pieces=();
                    close($cppieces);

		    		mkdir("$path_to_final");
                    rename($final_seq, $path_to_final.$final_seq);
                    rename("Chloroplast_gene_composition_of_final_chloroplast_sequence.txt", $path_to_final."Chloroplast_gene_composition_of_final_contigs.txt");
                    rename($name."_CP_pieces.fsa", $path_to_final.$name."_CP_pieces.fsa");
		    if($mrl != $min_region_length){
		    	print $LOGFILE "\t\t\t\tPlastome oriented with a minimum region length of $mrl bp (one region is shorter than $min_region_length bp).\n";
		    	print $SUMMARY "NOTE - a single-copy or IR region is shorter than $min_region_length bp; regions were identified with a minimum region length of $mrl bp.\n";
		    }
		    return; #bad form to have multiple exits but i haven't worked out the "correct" way yet
			}
		}


        last if defined $low_genes;   # an LSC/IR/SSC split was found and refused for its genes; a shorter minimum cannot add genes
        }
        if(defined $low_genes){
        	my $msg = sprintf("the contig splits into LSC, IR and SSC, but only %.1f%% of the angiosperm chloroplast genes are in it (more than %s%% required)", $low_genes, $min_gene_recovery);
        	print $LOGFILE "\t\t\t\tPlastome not oriented: $msg. If the plastome is reduced (parasitic or mycoheterotrophic plants have lost many genes), rerun with --min_gene_recovery set below " . int($low_genes) . ".\n";
        	# once per run: orientation is tried again after the IR rebuild and for every assembly attempt
        	print $SUMMARY "NOTE - plastome not oriented: $msg; for a reduced plastome rerun with --min_gene_recovery set below " . int($low_genes) . ".\n" unless $gene_recovery_hint_given++;
        }
}
##########
sub coverage_summary{


	my %cplens;
	my $cpsid;
	if($_[0] =~ /CP_pieces/ && !-s $_[0]){
		# A plastome finished without an IR has no pieces file: one average for the whole plastome.
		my ($sum, $n) = (0, 0);
		if(open my $covin, "<", $_[1].$name.".coverage_25kmer.txt"){
			while(<$covin>){
				my @tarray = split /\s+/;
				next unless defined $tarray[2] && $tarray[2] =~ /^[\d.]+$/;
				$sum += $tarray[2]; $n++;
			}
			close $covin;
		}
		printf $SUMMARY "Average Plastome Coverage:\t%s\n", $n ? $sum / $n : "NA";
		print $SUMMARY "Per-region coverage: not computed (the plastome has no inverted repeat)\n";
		return;
	}
	if($_[0] =~ /CP_pieces/){
	open my $cppieces, "<", $_[0];
	while(<$cppieces>){
		chomp;
		if(/>/){
			$cpsid=substr($_,1);
		}
		else{
			$cplens{$cpsid}.=$_;
		}
	}
	}
	else{
		my $regions = identify_cp_regions($_[0]);
		unless($regions){
			print $LOGFILE "\t\t\t\tNo inverted repeat could be identified in $_[0]; per-region coverage averages skipped.\n";
			print $SUMMARY "Per-region coverage: not computed (no inverted repeat identified in the assembly)\n";
			return;
		}
		%cplens = %$regions;
	}
	my $end_lsc = length($cplens{lsc})-1;
	my $end_ir = length($cplens{irb})+$end_lsc;
	my $end_ssc = length($cplens{ssc})+$end_ir;

	my $count_ir;
	my $count_ssc;
	my $count_lsc;

	open my $covin, "<", $_[1].$name.".coverage_25kmer.txt";
	while(<$covin>){
			chomp;
			my @tarray = split/\s+/;
			if($tarray[1] <= $end_lsc){
				$count_lsc+=$tarray[2];
			}
			if($tarray[1] >$end_lsc && $tarray[1]<=$end_ir){
				$count_ir+=$tarray[2];
			}
			if($tarray[1] >$end_ir && $tarray[1]<=$end_ssc){
				$count_ssc+=$tarray[2];
			}
	}
	my $avg_lsc = $count_lsc/length($cplens{lsc});
	my $avg_ssc = $count_ssc/length($cplens{ssc});
	my $avg_ir = $count_ir/length($cplens{irb});

	print $SUMMARY "Average Large Single Copy Coverage:\t$avg_lsc\nAverage Inverted Repeat Coverage:\t$avg_ir\nAverage Small Single Copy Coverage:\t$avg_ssc\n";

}
###########
sub identify_cp_regions{
	my $temp_cpgenome;
	my $tcpid;
	open my $file, "<", $_[0]; #cp genome full
	while(<$file>){
        	chomp;
        	if(/>/){
                $tcpid = substr($_,1);
                next;
        	}
        else{
                $temp_cpgenome .= $_;
        }
	}	

	my $lsc;
	my $ssc;
	my $irb;
	my $ira;

	# The assembly is expected to end inside IRa, so the reverse complement of
	# its last 21 bases marks the start of IRb. If that 21-mer is not found the
	# assembly has no detectable IR (or does not end in one); report that
	# instead of scanning off the end of the sequence (which looped forever).
	return undef if length($temp_cpgenome) < 42;
	my $boundary1= substr(reverse($temp_cpgenome), 0, 21);
	$boundary1 =~ tr/ATCGatcg/TAGCtagc/;
	my $start_irb = index($temp_cpgenome, $boundary1);
	return undef if $start_irb < 0;

	$lsc = substr($temp_cpgenome, 0, $start_irb);

	my $i = $start_irb;

	my $irb_end = substr($temp_cpgenome, $i, 21);
	$irb_end = reverse($irb_end);
	$irb_end =~ tr/ATCGatcg/TAGCtagc/;

	# walk forward while the reverse complement of the current 21-mer still occurs
	until(length($irb_end) < 21 || index($temp_cpgenome, $irb_end) < 0){
        	$i++;
        	$irb_end = substr($temp_cpgenome, $i, 21);
        	$irb_end = reverse($irb_end);
        	$irb_end =~ tr/ATCGatcg/TAGCtagc/;
	}
	return undef if $i + 21 > length($temp_cpgenome);
	$i--;
	$irb_end = substr($temp_cpgenome, $i, 21);
	$irb = substr($temp_cpgenome, $start_irb, ($i+21-$start_irb));
	my $ira_seq = $irb_end;
	$ira_seq = reverse($ira_seq);
	$ira_seq =~ tr/ATCGatcg/TAGCtagc/;
	my $ira_start = index($temp_cpgenome, $ira_seq);
	$ssc = substr($temp_cpgenome, $i+21, $ira_start-($i+21));
	$ira= substr($temp_cpgenome, $ira_start);
        my %return_cp;
	$return_cp{"lsc"}=$lsc;
	$return_cp{"ssc"}=$ssc;
	$return_cp{"irb"}=$irb;
	return \%return_cp;
}	
###########

sub reassemble_low_coverage{
	my $final_seq = $_[0];
	my $coverage_file = $_[1];
	my %break_points;
	open my $tcov, "<", $coverage_file;
	while(<$tcov>){
		chomp;
		my @tarray = split/\s+/;
		$break_points{$tarray[0]}=$tarray[1];

	}

	my %new_substrings;
	my $cass_seq;
	open my $cassembly, "<", $final_seq;
	while(<$cassembly>){
		chomp;
		if(/>/){
			next;
		}
		else{
			$cass_seq .= $_;   # was '=', which kept only the last line of a wrapped FASTA
		}
	}
	# Keep the stretches between low-coverage regions. $c_start is the first
	# base after the previous bad region (0 before any). The old code tested
	# truthiness, so a bad region starting at position 0 was never skipped.
	my $c_start = 0;
	for my $starts (sort {$a <=> $b} keys %break_points){
		if($starts > $c_start){
			$new_substrings{$c_start}{$starts-1} = substr($cass_seq, $c_start, $starts-$c_start);
		}
		$c_start = $break_points{$starts}+1;
	}
	if($c_start < length($cass_seq)){
		$new_substrings{$c_start}{length($cass_seq)-1} = substr($cass_seq, $c_start);
	}

	close($cassembly);
	close($tcov);

	open my $new_sub, ">", $name . "_removed_lowcoverage_contigs.fsa";
	for my $new_pos (sort {$a<=>$b} keys %new_substrings){
		for my $new_end (keys %{$new_substrings{$new_pos}}){
			print $new_sub ">$new_pos\-$new_end\n$new_substrings{$new_pos}{$new_end}\n";
		}
	}

	my $new_seqfile = $name . "_removed_lowcoverage_contigs.fsa";
	return($new_seqfile)





}
        

########## USAGE BELOW ##########
=pod

=head1 Fast-Plast: Rapid de novo assembly and finishing for whole chloroplast genomes

fast-plast.pl

=head1 USAGE

    fast-plast.pl [-1 <paired_end_file1> -2 <paired_end_file2> || -single <singe_end_file>] -name <sample_name> [options] 
or
    fast-plast.pl -help
	-1 <filenames>		File with forward paired-end reads. Multiple files can be designated with a comma-delimited list. 
				Read files should be in matching order with other paired end files.
	-2 <filenames>		File with reverse paired-end reads. Multiple files can be designated with a comma-delimited list. 
				Read files should be in matching order with other paired end files.
	-s <filenames>		File with unpaired reads. Multiple files can be designated with a comma-delimited list.

	PAIRED END AND SINGLE END FILES CAN BE PROVIDED SIMULTAENOUSLY.

	-n <sample_name>	Name for current assembly. We suggest a species name/accession combination as Fast-Plast will use 
				this name as the FASTA ID in the final assembly.

Advanced options:

	--threads		Number of threads used by Fast-Plast.  [Default = 4]
	--adapters		Files of adapters used in making sequencing library. Users can select "Nextera" for Nextera adapters, "TruSeq" for TruSeq adapters, leave the default (NEB), or provide their own. [Default = NEB-PE]
	--bowtie_index		Order for sample to draw references for mapping. If order exists, then all available samples for that order will be used. 
				A two-word term ("Genus species" or Genus_species) selects that species exactly and makes its first accession the
				scaffolding and strand-check reference.
				If order does not exist in default set or the terms "all" or "GenBank" are given, one exemplar from each available order is used 
				to build the Bowtie2 indicies. [default="All"]
	--user_bowtie		User supplied bowtie2 indices. If this option is used, bowtie_index is ignored.
	--posgenes		User defined genes for identification of single copy/IR regions and orientation. Useful when major rearrangments are present in user plastomes.
	--coverage_analysis 	Flag to run the coverage analysis of a final chloroplast assembly.
	--min_region_length 	Minimum length of the LSC, IR and SSC when the plastome is split into regions. [default = 10000; if no split is found, 5000 and 2500 are tried unless this option is set]
	--min_gene_recovery	Percent of the angiosperm chloroplast gene set that must be found before the plastome is oriented. Lower it for reduced plastomes (parasitic or mycoheterotrophic plants). [default = 75]
	--spades_only_assembler	Run SPAdes without read error correction (the behaviour before 1.3.1). Error correction is on by default.
	--min_length_trim	Minimum acceptable length for reads after trimming. [default = 140 for reads of 150 bp or longer, otherwise 90% of the read length]
	--target_depth		Cap on plastid depth, estimated from a pilot mapping of the first reads; excess reads are not used. 0 disables. [default = 300]
	--posgenes		FASTA of genes used for LSC/SSC/IR identification and orientation. [default = bundled angiosperm gene set]
	--scaffold_reference	Reference plastome (FASTA) for RagTag scaffolding, overriding automatic selection.
	--no_rescue		Keep only concordantly mapped read pairs. By default pairs with one mate mapped, or mapped but not concordantly, are also used, which lets the assembly cross sequence the reference lacks.
	--no_ir			The plastome has no inverted repeat (clovers and other IR-lacking legumes, conifers). The plastome is built from the SPAdes contigs as one circle
				that starts at the trnH-GUG upstream of psbA; afin and scaffolding run only if that fails. Without this flag a single contig
				with no IR is closed into such a circle as a last fallback.

=head1 DESCRIPTION

Fast-Plast is a pipeline that leverages existing and novel programs to quickly assemble, orient, and verify whole chloroplast genome sequences. For most datasets with sufficient data, Fast-Plast is able to produce a full-length de novo chloroplast genome assembly in approximately 30 minutes with no user mediation. 

Currently, Fast-Plast is written to accomodate Illumina data, though most data types could be used with a few changes.

Fast-Plast uses a de novo assembly approach by combining the de bruijn graph-based method of SPAdes with an iterative seed-based assembly implemented in afin to close gaps of contigs with low coverage. The pipeline then identifies regions from the quadripartite structure of the chloroplast genome, assigns identity, and orders them according to standard convention. A coverage analysis is then conducted to assess the quality of the final assembly. 

=head1 REQUIREMENTS

Fast-Plast requires fastp, bowtie2, SPAdes, and BLAST+.

If you use the coverage analysis to verify the assembly, then Jellyfish 2 and R will be needed. We highly recommend the coverage analysis to check the Fast-Plast assembly. 

afin requires a c++ complier with c++11 support and zlib.h.  zlib.h is a standard base library for most *nix systems. See https://github.com/mrmckain/Fast-Plast for help with installation.

Fast-Plast is coded to use 4 threads during the fastp, bowtie2, SPAdes, and afin steps. This can simply be changed by the user if this number is not available.

Memory requirements will vary based on the size of your data set. Expect to use 1.5-2x the memory for the size of your reads files. If your data set is exceptionally large, we have found success in reducing the dataset to 50 million reads and running them through Fast-Plast.

=head1 INSTALLATION

All required programs should be in the user's path. 

To install afin:

		cd afin
		make

=head1 VERSION

Run C<fast-plast.pl --version> to print the installed version.





=cut
