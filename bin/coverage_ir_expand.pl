#!/usr/bin/env perl
use strict;
use warnings;

# coverage_ir_expand.pl -- rebuild a plastome from one contig that carries a
# single IR copy.
#
# Usage: coverage_ir_expand.pl <contig.fa> <out.fa> <report.txt> <reads.fq> [reads.fq ...]
# Exit 0 = rebuilt (out.fa written), 2 = not applicable / not supported (no output),
# 3 = rebuilt with a gap (out.fa written: SC1 + IR + 100 N + revcomp(IR)).
#
# Exit 3 is for a contig that ends in the IR: afin stops at the far end of
# the IR, where the walk can turn either way (into the second single-copy
# region, or back round into the first), so when that region is short (an IR
# expanded over most of the SSC) the contig may be SC1 + IR with nothing
# after it. The second single-copy region is then missing, not just its
# junction; the caller fills the gap from the SPAdes contigs and the reads
# (fill_only mode of irless_closure.pl). A contig that starts in the IR is
# reverse-complemented first, so the same case applies.
#
# afin can return a whole plastome as one contig LSC-IR-SSC: the two IR copies
# collapse into one in the assembly graph, so the walk passes through the IR
# once. Such a contig has no inverted repeat, and sequence_based_ir_id.pl
# cannot find an IR in it. The reads still show the IR: its k-mers are covered
# by reads from both copies, about twice the single-copy depth. This script
#   1. finds the IR: from the contig's own ends when they run on into the other
#      IR copy (each end is then the reverse complement of one end of the IR,
#      >= $MIN_SELF bp), otherwise as the longest stretch at >= $IR_RATIO x the
#      median k-mer coverage, bridging dips of up to $MAX_DIP windows (length
#      $MIN_IR..$MAX_IR). Coverage alone misplaces the IR when part of it is
#      poorly covered (AT-rich IR sequence in a library with GC bias);
#   2. stops (exit 2) if the contig already holds a second, inverted copy of it;
#   3. trims overhangs: a contig end that continued into the other IR copy is
#      the reverse complement of part of the IR (>= $MIN_OVH bp, found inside
#      the IR stretch);
#   4. places the IR ends exactly where reads join a contig end to the reverse
#      complement of the IR (the two junctions the rebuilt circle adds: end of
#      the second single-copy region -> second IR copy -> start of the first);
#      each needs >= $MIN_JUNCTION supporting reads and a clear best position;
#   5. writes SC1 + IR + SC2 + revcomp(IR).
# The output is one linear sequence holding both IR copies, for the usual
# orientation step.

my $K            = 31;
my $WIN          = 500;
my $IR_RATIO     = 1.6;
my $MIN_IR       = 8000;
my $MAX_IR       = 50000;
my $MIN_OVH      = 25;
my $MIN_SELF     = 200;    # contig-end overhang long enough to place an IR end by sequence alone
my $SEARCH       = 2500;   # +/- bases around the coverage step searched for the exact IR end
my $MIN_JUNCTION = 3;

my ($in, $out, $report, @reads) = @ARGV;
@reads or die "Usage: $0 <contig.fa> <out.fa> <report.txt> <reads.fq> [reads.fq ...]\n";

open my $rep, ">", $report or die "ERROR: cannot write $report: $!\n";
sub stop { print $rep "NOT_APPLIED\t$_[0]\n"; close $rep; print STDERR "coverage_ir_expand.pl: not applied: $_[0]\n"; exit 2; }

my (@ids, %seq);
{
	open my $f, "<", $in or die "ERROR: cannot read $in: $!\n";
	my $id;
	while(<$f>){
		chomp;
		if(/^>(\S+)/){ $id = $1; push @ids, $id; $seq{$id} = ""; }
		elsif(defined $id){ $seq{$id} .= uc $_; }
	}
	close $f;
}
stop("expects one contig, found " . scalar(@ids)) unless @ids == 1;
my $C = $seq{$ids[0]};
# An N gap left by scaffolding is carried through: its K-mers have no read
# support, which reads as a short dip in the coverage, and the caller fills
# the gap afterwards. (Refusing such contigs left the IR unrebuilt, and a
# small repeat was then taken for the IR.)
my $had_n = ($C =~ /N/) ? 1 : 0;
my $L = length $C;
stop("contig too short ($L bp)") if $L < 3 * $MIN_IR;

sub rc { my $s = reverse $_[0]; $s =~ tr/ACGTN/TGCAN/; return $s; }

# all read k-mers, both strands
my %cnt;
for my $fq (@reads){
	open my $f, "<", $fq or die "ERROR: cannot read $fq: $!\n";
	while(<$f>){
		my $s = <$f>; <$f>; <$f>;
		last unless defined $s;
		chomp $s; $s = uc $s;
		for my $r ($s, rc($s)){
			for(my $i = 0; $i + $K <= length $r; $i++){
				$cnt{substr($r, $i, $K)}++;
			}
		}
	}
	close $f;
}
sub sup { return $cnt{$_[0]} || 0; }

# ---- 1. coverage step -------------------------------------------------------
my @cov = map { sup(substr($C, $_, $K)) } 0 .. $L - $K;
sub median { my @s = sort { $a <=> $b } @_; return @s ? $s[int(@s / 2)] : 0; }
my @w;
for(my $i = 0; $i < @cov; $i += $WIN){
	my $j = $i + $WIN - 1; $j = $#cov if $j > $#cov;
	push @w, median(@cov[$i .. $j]);
}
my $M = median(@w);
stop("no read coverage on the contig") unless $M > 0;
my @hi = map { $_ >= $IR_RATIO * $M ? 1 : 0 } @w;
# runs of high windows, merged across dips of up to $MAX_DIP windows (AT-rich or
# otherwise poorly covered stretches inside the IR); the longest merged run is the IR
my $MAX_DIP = 4;
my @runs;
for my $i (0 .. $#hi){
	next unless $hi[$i];
	if(@runs && $i - $runs[-1][1] - 1 <= $MAX_DIP){ $runs[-1][1] = $i; }
	else{ push @runs, [$i, $i]; }
}
my ($bs, $be) = (-1, -1);
for my $r (@runs){ ($bs, $be) = @$r if $bs < 0 || $r->[1] - $r->[0] > $be - $bs; }

# ---- 1b. IR ends from the contig's own ends ---------------------------------
# A contig end that ran on into the other IR copy is the reverse complement of
# one end of the IR, so it places that IR end without any coverage signal:
#   start of contig = revcomp(first bases of the IR)  -> IR start
#   end of contig   = revcomp(last bases of the IR)   -> IR end
# Walk in from the end in $CHUNK bp steps while the chunk's reverse complement
# is found elsewhere in the contig; the innermost matching chunk marks the IR end.
my $CHUNK = 100;
sub self_overhang {
	my ($from_end) = @_;
	my ($ov, $where, $miss) = (0, -1, 0);
	for(my $p = 0; $p + $CHUNK <= $L / 3; $p += $CHUNK){
		my $at = $from_end ? $L - $p - $CHUNK : $p;
		my $q = index($C, rc(substr($C, $at, $CHUNK)));
		# not the chunk itself (a hairpin), and on the far side of it
		my $ok = $q >= 0 && ($from_end ? $q + $CHUNK <= $at : $q >= $at + $CHUNK);
		if($ok){ $ov = $p + $CHUNK; $where = $q; $miss = 0; }
		else{ last if ++$miss >= 2; }
	}
	return ($ov, $where);
}
my ($sov1, $sq1) = self_overhang(0);
my ($sov2, $sq2) = self_overhang(1);
my ($s0, $e0);
my @placed;
if($sov1 >= $MIN_SELF){ $s0 = $sq1; push @placed, "start"; }
if($sov2 >= $MIN_SELF){ $e0 = $sq2 + $CHUNK; push @placed, "end"; }
unless(defined $s0 && defined $e0){
	stop(sprintf("no stretch at >= %.1fx the median k-mer coverage (%d)", $IR_RATIO, $M)) if $bs < 0;
	$s0 = $bs * $WIN unless defined $s0;
	$e0 = ($be + 1) * $WIN unless defined $e0;
}
$e0 = $L if $e0 > $L;
stop("IR ends out of order (start $s0, end $e0)") unless $s0 < $e0;
# the IR runs to an end of the contig: nothing follows it there
my $sc2_missing = 0;
my $flip_note = "";
if($s0 <= $WIN && $L - $e0 > $WIN){
	# starts in the IR: turn the contig round so the IR is at its end
	$C = rc($C);
	@cov = reverse @cov;
	@w = reverse @w;
	($s0, $e0) = ($L - $e0, $L - $s0);
	$flip_note = "; contig reverse-complemented (it started in the IR)";
}
$sc2_missing = 1 if $L - $e0 <= $WIN && $s0 > $WIN;
my $irlen0 = $e0 - $s0;
stop((@placed ? "IR stretch" : "high-coverage stretch") . " is $irlen0 bp, not IR-sized ($MIN_IR-$MAX_IR)") if $irlen0 < $MIN_IR || $irlen0 > $MAX_IR;
my $placed_by = @placed == 2 ? "IR placed from both contig ends" : @placed ? "IR $placed[0] placed from the contig end, the other end from coverage" : "IR placed from coverage";
my $ratio;
{
	my ($w1, $w2) = (int($s0 / $WIN), int(($e0 - 1) / $WIN)); $w2 = $#w if $w2 > $#w;
	$ratio = median(@w[$w1 .. $w2]) / $M;
}

# ---- 2. already two copies? ------------------------------------------------
{
	my $mid = substr($C, $s0 + int($irlen0 / 2) - 500, 1000);
	my $rcm = rc($mid);
	stop("the contig already holds an inverted copy of the IR") if index($C, $rcm) >= 0;
}

# ---- 3. overhangs into the other IR copy ----------------------------------
# A contig end that ran on into the other IR copy is the reverse complement of
# part of the IR. Walk in from each end in $CHUNK bp steps while the chunk's
# reverse complement is found in the IR stretch; one failing chunk (a SNP or an
# afin error in the overhang) is tolerated, two in a row end the overhang. An
# exact prefix match stopped at the first difference and left IR sequence at
# the contig end, which then gave a false junction inside the IR.
my $irzone = substr($C, ($s0 > $SEARCH ? $s0 - $SEARCH : 0), $irlen0 + 2 * $SEARCH);
sub overhang {
	my ($from_end) = @_;
	my $max = $from_end ? $L - $e0 : $s0;          # cannot reach into the IR stretch itself
	my ($ov, $miss) = (0, 0);
	for(my $p = 0; $p + $CHUNK <= $max; $p += $CHUNK){
		my $chunk = $from_end ? substr($C, $L - $p - $CHUNK, $CHUNK) : substr($C, $p, $CHUNK);
		if(index($irzone, rc($chunk)) >= 0){ $ov = $p + $CHUNK; $miss = 0; }
		else{ last if ++$miss >= 2; }
	}
	# extend base by base past the last whole chunk
	while($ov + 1 <= $max){
		my $seg = $from_end ? substr($C, $L - $ov - 1, 25) : substr($C, $ov + 1 - 25, 25);
		last if $ov + 1 < 25 || index($irzone, rc($seg)) < 0;
		$ov++;
	}
	return $ov >= $MIN_OVH ? $ov : 0;
}
my $ov1 = overhang(0);
my $ov2 = $sc2_missing ? 0 : overhang(1);
my $Ct = substr($C, $ov1, $L - $ov1 - $ov2);
my ($s1, $e1) = ($s0 - $ov1, $e0 - $ov1);
my $Lt = length $Ct;

# ---- 4. exact IR ends from the junction reads ------------------------------
# The circle adds two junctions:
#   end of the contig -> revcomp(IR end):   Ct[.. t] + rc(Ct[e-16 .. e-1])
#   revcomp(IR start) -> start of contig:   rc(Ct[s .. s+15]) + Ct[h ..]
# afin stops a contig where reads thin out or turn noisy, so the last/first
# bases can be wrong or run a few bases into the other IR copy. Each end is
# therefore searched jointly over a trim of the contig tip (0..$MAX_TRIM) and
# the IR boundary position; the smallest trim whose junction support is at
# least half the best is taken. Support must reach $MIN_JUNCTION reads and
# $MIN_JUNCTION_FRAC of the single-copy k-mer count, and the best boundary
# must be clear of the runner-up. The single-copy count is the median of the
# whole contig or, when lower, of the $LOCAL bp of single-copy sequence that
# the junction adjoins: where reads were recruited with a distant reference,
# a poorly conserved contig end is covered well below the contig median, and
# its junction cannot be expected to do better than the sequence beside it.
my $MAX_TRIM = 300;
my $MIN_JUNCTION_FRAC = 0.2;
sub best_junction {
	my ($kmer_at, $from, $to) = @_;   # $kmer_at->(trim, pos)
	my %best_by_trim;                 # trim -> [pos, support, second-best support]
	for my $t (0 .. $MAX_TRIM){
		my ($bp, $bs, $b2) = (undef, 0, 0);
		for my $p ($from .. $to){
			my $k = $kmer_at->($t, $p); next unless defined $k;
			my $c = sup($k);
			if($c > $bs){ ($b2, $bs, $bp) = ($bs, $c, $p); } elsif($c > $b2){ $b2 = $c; }
		}
		$best_by_trim{$t} = [$bp, $bs, $b2] if defined $bp;
	}
	my $max = 0; $max < $_->[1] and $max = $_->[1] for values %best_by_trim;
	return () unless $max;
	for my $t (sort { $a <=> $b } keys %best_by_trim){
		my ($bp, $bs, $b2) = @{$best_by_trim{$t}};
		return ($t, $bp, $bs, $b2) if $bs >= $max / 2;
	}
	return ();
}
my $LOCAL = 500;
sub need_at {
	my ($from) = @_;                 # start of the $LOCAL bp of single-copy sequence in $Ct
	$from = 0 if $from < 0;
	my $to = $from + $LOCAL - $K; $to = $Lt - $K if $to > $Lt - $K;
	my $depth = $M;
	if($to > $from){ my $m = median(map { sup(substr($Ct, $_, $K)) } $from .. $to); $depth = $m if $m < $depth; }
	my $need = int($MIN_JUNCTION_FRAC * $depth);
	return $need > $MIN_JUNCTION ? $need : $MIN_JUNCTION;
}
if($sc2_missing){
	# Only the junction second IR copy -> first single-copy region exists in
	# the circle as the contig gives it; the IR runs on to the contig end.
	my $lo_s = $s1 - $SEARCH; $lo_s = $MAX_TRIM + 15 if $lo_s < $MAX_TRIM + 15;
	my $hi_s = $s1 + $SEARCH; $hi_s = $Lt - 16 if $hi_s > $Lt - 16;
	my ($ts, $s, $ss, $ss2) = best_junction(sub { my ($t, $p) = @_; return rc(substr($Ct, $p, 16)) . substr($Ct, $t, 15); }, $lo_s, $hi_s);
	stop("the IR runs to the contig end, and there is no read support for the junction second IR copy -> first single-copy region") unless defined $s;
	my $need_s = need_at($ts);
	stop("the IR runs to the contig end, and the junction second IR copy -> first single-copy region has $ss reads (need $need_s)") if $ss < $need_s;
	stop("IR start ambiguous (junction support $ss vs $ss2)") if $ss2 >= $ss / 2;
	$Ct = substr($Ct, $ts);
	$s -= $ts;
	my $IR = substr($Ct, $s);
	my $irlen = length $IR;
	stop("IR from the junction to the contig end is $irlen bp, not IR-sized") if $irlen < $MIN_IR || $irlen > $MAX_IR;
	my $new = $Ct . ("N" x 100) . rc($IR);
	open my $o, ">", $out or die "ERROR: cannot write $out: $!\n";
	print $o ">$ids[0]_IR_rebuilt\n";
	for(my $i = 0; $i < length $new; $i += 80){ print $o substr($new, $i, 80), "\n"; }
	close $o;
	printf $rep "GAPPED\tcontig %d bp ends in the IR, second single-copy region missing; IR %d bp from the junction (%d reads) to the contig end (%.2fx median k-mer coverage %d; $placed_by$flip_note); overhang removed %d bp, tip trimmed %d bp; SC1 %d bp; rebuilt %d bp with 100 N where the second single-copy region goes\n",
		$L, $irlen, $ss, $ratio, $M, $ov1, $ts, $s, length $new;
	close $rep;
	printf STDERR "coverage_ir_expand.pl: IR %d bp at the contig end; rebuilt %d bp with a gap for the second single-copy region\n", $irlen, length $new;
	exit 3;
}
my $lo_e = $e1 - $SEARCH; $lo_e = 16 if $lo_e < 16;
my $hi_e = $e1 + $SEARCH; $hi_e = $Lt - $MAX_TRIM - 15 if $hi_e > $Lt - $MAX_TRIM - 15;
my ($te, $e, $se, $se2) = best_junction(sub { my ($t, $p) = @_; return substr($Ct, $Lt - $t - 15, 15) . rc(substr($Ct, $p - 16, 16)); }, $lo_e, $hi_e);
my $lo_s = $s1 - $SEARCH; $lo_s = $MAX_TRIM + 15 if $lo_s < $MAX_TRIM + 15;
my $hi_s = $s1 + $SEARCH; $hi_s = $Lt - 16 if $hi_s > $Lt - 16;
my ($ts, $s, $ss, $ss2) = best_junction(sub { my ($t, $p) = @_; return rc(substr($Ct, $p, 16)) . substr($Ct, $t, 15); }, $lo_s, $hi_s);
# The second single-copy region can be cut short: afin stopped inside it, so
# the contig is SC1 + IR + part of SC2 and the end junction (end of SC2 ->
# second IR copy) is not in it. If the other junction is well supported, the
# IR end is placed at the step down from IR to single-copy k-mer coverage, and
# the rest of SC2 is left as a gap for the caller to fill (exit 3).
{
	my $s_ok = defined $s && $ss >= need_at($ts) && $ss2 < $ss / 2;
	my $e_ok = defined $e && $se >= need_at($Lt - $te - $LOCAL) && $se2 < $se / 2;
	if($s_ok && !$e_ok){
		my $Cg = substr($Ct, $ts);
		my $sg = $s - $ts;
		my $eg = $e1 - $ts;
		my $Lg = length $Cg;
		my @cg = map { sup(substr($Cg, $_, $K)) } 0 .. $Lg - $K;
		my $W2 = 300;
		my ($best, $bscore, $bhi, $blo);
		my $lo_p = $eg - $SEARCH; $lo_p = $sg + $MIN_IR if $lo_p < $sg + $MIN_IR;
		my $hi_p = $eg + $SEARCH; $hi_p = $Lg - $W2 if $hi_p > $Lg - $W2;
		for(my $p = $lo_p; $p <= $hi_p; $p++){
			my ($a1, $a2, $b1, $b2) = ($p - $K - $W2 + 1, $p - $K, $p - $K + 1, $p - $K + $W2);
			next if $a1 < 0 || $b2 > $#cg;
			my $hi = median(@cg[$a1 .. $a2]); my $lo = median(@cg[$b1 .. $b2]);
			my $sc = $hi - $lo;
			($best, $bscore, $bhi, $blo) = ($p, $sc, $hi, $lo) if !defined $bscore || $sc > $bscore;
		}
		stop("second single-copy region incomplete and no step from IR to single-copy coverage near the IR end") unless defined $best && $bhi >= 1.5 * $blo && $blo > 0;
		my $IR = substr($Cg, $sg, $best - $sg);
		my $irlen = length $IR;
		stop("second single-copy region incomplete; IR from the junction to the coverage step is $irlen bp, not IR-sized") if $irlen < $MIN_IR || $irlen > $MAX_IR;
		my $new = $Cg . ("N" x 100) . rc($IR);
		open my $o, ">", $out or die "ERROR: cannot write $out: $!\n";
		print $o ">$ids[0]_IR_rebuilt\n";
		for(my $i = 0; $i < length $new; $i += 80){ print $o substr($new, $i, 80), "\n"; }
		close $o;
		printf $rep "GAPPED\tcontig %d bp; second single-copy region incomplete (no read support for its junction to the second IR copy%s); IR %d bp from the junction (%d reads) to the coverage step (%.0f -> %.0f k-mer depth; $placed_by$flip_note); overhangs removed %d + %d bp, tip trimmed %d bp; SC1 %d bp, partial SC2 %d bp; rebuilt %d bp with 100 N for the rest of SC2%s\n",
			$L, (defined $e ? ", best $se reads" : ""), $irlen, $ss, $bhi, $blo, $ov1, $ov2, $ts, $sg, $Lg - $best, length $new, ($had_n ? "; the contig already held N" : "");
		close $rep;
		printf STDERR "coverage_ir_expand.pl: IR %d bp, second single-copy region incomplete; rebuilt %d bp with a gap\n", $irlen, length $new;
		exit 3;
	}
}
stop("no read support for the junction second single-copy region -> second IR copy") unless defined $e;
stop("no read support for the junction second IR copy -> first single-copy region") unless defined $s;
my ($need_e, $need_s) = (need_at($Lt - $te - $LOCAL), need_at($ts));
stop("junction second single-copy region -> second IR copy has $se reads (need $need_e)") if $se < $need_e;
stop("junction second IR copy -> first single-copy region has $ss reads (need $need_s)") if $ss < $need_s;
stop("IR end ambiguous (junction support $se vs $se2)") if $se2 >= $se / 2;
stop("IR start ambiguous (junction support $ss vs $ss2)") if $ss2 >= $ss / 2;
stop("IR ends out of order (start $s, end $e)") unless $s < $e;
# drop the trimmed tips (they are wrong or belong to the other IR copy)
$Ct = substr($Ct, $ts, $Lt - $ts - $te);
($s, $e) = ($s - $ts, $e - $ts);
$Lt = length $Ct;
my $IR = substr($Ct, $s, $e - $s);
my $irlen = length $IR;
stop("IR from the junctions is $irlen bp, not IR-sized") if $irlen < $MIN_IR || $irlen > $MAX_IR;

# ---- 5. check the single-copy ends -------------------------------------------
# Each single-copy region must start and end at single-copy depth. IR-level
# coverage there means IR sequence was left in an SC (a wrong IR end).
{
	my $SC_END = 1000;
	my @cov2 = map { sup(substr($Ct, $_, $K)) } 0 .. length($Ct) - $K;
	my @checks = (["SC1 start", 0], ["SC1 end", $s - $SC_END], ["SC2 start", $e], ["SC2 end", length($Ct) - $K - $SC_END]);
	for my $c (@checks){
		my ($what, $from) = @$c;
		$from = 0 if $from < 0;
		my $to = $from + $SC_END - 1; $to = $#cov2 if $to > $#cov2;
		next if $to <= $from;
		my $m = median(@cov2[$from .. $to]);
		stop(sprintf("%s is at %.2fx the single-copy k-mer depth (IR left in a single-copy region)", $what, $m / $M)) if $m >= 1.5 * $M;
	}
}

# ---- 6. rebuild ------------------------------------------------------------
my $new = $Ct . rc($IR);
open my $o, ">", $out or die "ERROR: cannot write $out: $!\n";
print $o ">$ids[0]_IR_rebuilt\n";
for(my $i = 0; $i < length $new; $i += 80){ print $o substr($new, $i, 80), "\n"; }
close $o;
printf $rep "APPLIED\tcontig %d bp; IR %d-%d of the trimmed contig (%d bp, %.2fx median k-mer coverage %d; $placed_by); overhangs removed %d + %d bp, tips trimmed %d (start) + %d (end) bp; junction reads %d (end) %d (start); SC1 %d bp, SC2 %d bp; rebuilt %d bp\n",
	$L, $s + 1, $e, $irlen, $ratio, $M, $ov1, $ov2, $ts, $te, $se, $ss, $s, $Lt - $e, length $new;
close $rep;
printf STDERR "coverage_ir_expand.pl: IR %d bp (%.2fx coverage), rebuilt %d bp\n", $irlen, $ratio, length $new;
exit 0;
