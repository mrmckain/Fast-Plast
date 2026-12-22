#!/usr/bin/env perl
use strict;
use warnings;

# irless_closure.pl -- finish a plastome that has no inverted repeat.
#
# Usage: irless_closure.pl <contig.fa> <out.fa> <report.txt> <name> [key=value ...]
#   spades=<contigs.fasta>  SPAdes contigs of the same reads, used to join the
#                           contig ends and to fill N gaps
#   genes=<genes.fa>        gene set with psbA entries (>psbA_...), used to pick
#                           the tRNA the plastome starts at
#   max_ir=<bp>             refuse a circle holding a longer inverted repeat
#   graph=1                 first build the circle from the SPAdes contigs alone;
#                           <contig.fa> is then the fallback and may be "none"
#   ref=<reference.fa>      reference plastome, used to choose between circles
#                           that differ in the order of the single-copy contigs
#   reads=<fq>[,<fq>...]    reads of the same library. SPAdes sometimes writes
#                           neighbouring contigs with no overlap at all (seen at
#                           the ends of an IR contig); with reads given, a contig
#                           whose end overlaps no other may be joined straight on
#                           to one whose start at least 3 reads run
#                           across to from it.
#   fill_only=1             only fill the N runs (step 1 below) and write the
#                           contig with them filled; no closing, no new start,
#                           no IR test. For plastomes that have an IR, where
#                           scaffolding left Ns between contigs that abut,
#                           overlap, or are joined through the SPAdes graph.
#                           Exit 0 when at least one gap was filled.
# Exit 0 = closed (out.fa written), 2 = not closed (no output). The first line
# of report.txt starts APPLIED or NOT_APPLIED, followed by a tab and a note.
#
# Plastomes of the inverted-repeat-lacking clade of legumes (Trifolium,
# Medicago, Pisum, Cicer ...), of conifers and of a few other lineages carry
# one copy of what is elsewhere the IR. There is no LSC/IR/SSC structure to
# orient by, so the usual finishing step has nothing to work on. What has to
# be done instead is to close the single contig into a circle and give it a
# fixed start.
#
# Closing. Clover plastomes hold dispersed repeats of 0.5-3 kb, longer than a
# read pair. SPAdes returns each repeat once, as its own contig, and the
# single-copy stretches between them as others; afin cannot leave such a
# repeat (two ways out, equally covered), so the contig Fast-Plast builds
# tends to stop at one, and scaffolding leaves Ns at others. The SPAdes
# contigs overlap each other by k bases, so they form a small graph, and a
# missing stretch is a walk through it. This script
#   1. fills each N run in the contig with the walk through the SPAdes contigs
#      that starts in the sequence left of the gap and reaches the sequence
#      right of it (a gap is left as it is if there is no such walk or more
#      than one of similar length);
#   2. closes the circle: either the two ends of the contig already overlap
#      (afin extended it right round; found from seeds shared by the two ends
#      and checked base by base), or the same kind of walk joins the end of
#      the contig to its start.
# A walk must connect both sides, which is what decides between the two ways
# out of a repeat.
#
# Start. The circle is turned so that psbA lies on the reverse strand and is
# started at the first base of the tRNA just upstream of it, trnH-GUG, read
# as it is at the start of the large single-copy region of plastomes that
# have an IR (GGCGAACGACG...). If psbA is not found the best trnH-GUG is used;
# if neither is found the circle is left as cut and the note says so.
#
# Last, the longest inverted repeat in the circle is measured. With max_ir
# given (Fast-Plast passes it when --no_ir was not), a circle with a longer
# one is refused: it is a plastome with an IR that failed to orient for some
# other reason, not an IR-less one.
#
# The idea follows two scripts written for clover plastomes in 2021
# (lucky_break.pl and clover_closure.pl: cut the contig at trnH, let afin
# join the pieces across the old contig ends, keep trnH to trnH).

my $K            = 31;     # seed length (end overlap and walks)
my $SEED_STEP    = 25;     # distance between end-overlap seeds
my $SEED_SPAN    = 3000;   # end-overlap seeds are taken from the first this-many bp
my $MIN_VOTES    = 3;      # seeds that must agree on the circle length
my $MIN_OVERLAP  = 100;    # shortest end overlap accepted without a walk
my $MIN_IDENT    = 0.98;   # identity required of overlaps and anchors
my $MIN_CIRCLE   = 20000;  # nothing shorter is called a plastome
my $ANCHOR_SLIDE = 300;    # an anchor may sit this far in from a gap edge or contig tip
my $ANCHOR_CHECK = 150;    # bases compared around an anchor
my $MAX_WALK     = 30000;  # longest stretch a walk may add
my $MAX_DEPTH    = 12;     # most SPAdes contigs in one walk
my $RB_SLIDE     = 100;    # read bridge: anchors may sit this far back from a gap edge
my $MIN_ABUT     = 3;      # reads that must run across a join of two contigs that do not overlap
my $MAX_STEPS    = 5000;   # walk extensions tried per gap
my $MAX_JOIN     = 400;    # longest overlap between two SPAdes contigs
my $MAX_INDEX    = 3_000_000;  # SPAdes bases indexed (largest contigs first)
my $GRAPH_MIN_COV    = 0.3;    # SPAdes contigs below this share of the usual depth are ignored
my $GRAPH_MIN_ANCHOR = 500;    # shortest contig fixed in place as single-copy
my $GRAPH_MAX_ANCHORS = 12;
my $MAX_DIRECT   = 5000;   # a circle repeating a longer stretch than this is a redundant scaffold
my $IR_K         = 25;     # k-mer length for the inverted-repeat measure
my $IR_GAP       = 50;     # inverted-repeat stretches closer than this are merged
my $PSBA_K       = 15;
my $PSBA_REACH   = 3500;   # the start tRNA lies within this distance upstream of the middle of psbA

# trnH-GUG as it reads on the forward strand at the start of the LSC.
my $TRNH = "GGCGAACGACGGGAATTGAACCCGCGCATGGTGGATTCACAATCCACTGCCTTGATCCACTTGGCTACATTCGCC";
my $TRNH_K       = 11;
my $TRNH_IDENT   = 0.80;

my ($contig_fa, $out_fa, $report, $name, @opts) = @ARGV;
die "Usage: irless_closure.pl <contig.fa> <out.fa> <report.txt> <name> [spades=contigs.fasta] [genes=genes.fa] [max_ir=bp]\n"
	unless defined $name;
my %opt;
for (@opts){ /^(\w+)=(.*)$/ or die "irless_closure.pl: bad option '$_'\n"; $opt{$1} = $2; }
my $max_ir = $opt{max_ir};

open my $REP, ">", $report or die "irless_closure.pl: cannot write $report: $!\n";
sub finish {
	my ($ok, $note) = @_;
	print $REP ($ok ? "APPLIED" : "NOT_APPLIED"), "\t$note\n";
	close $REP;
	exit($ok ? 0 : 2);
}
sub revcomp { my $s = reverse $_[0]; $s =~ tr/ACGTacgt/TGCAtgca/; return $s; }
sub same_frac {       # identity of two strings over their common length
	my ($x, $y) = @_;
	my $l = length($x) < length($y) ? length($x) : length($y);
	return 0 unless $l;
	return ((substr($x, 0, $l) ^ substr($y, 0, $l)) =~ tr/\0//) / $l;
}
sub read_fasta {
	my ($file) = @_;
	local $_;                 # callers may be inside a map or for over their own data
	my (@ids, @seqs);
	open my $in, "<", $file or return;
	while(<$in>){
		chomp; s/\r$//;
		if(/^>(\S*)/){ push @ids, $1; push @seqs, ""; next; }
		next unless @seqs;
		$seqs[-1] .= uc $_;
	}
	close $in;
	return (\@ids, \@seqs);
}

# ---- the contig -------------------------------------------------------------
# With graph=1 the circle is first built from the SPAdes contigs alone; the
# contig is then only the fallback and may be absent ("none").
my ($seq, $input_len, $contig_problem) = ("", 0);
{
	my ($cids, $cseqs) = -s $contig_fa ? read_fasta($contig_fa) : ();
	if(!$cseqs){ $contig_problem = "there is no contig to close ($contig_fa)"; }
	elsif(@$cseqs != 1){ $contig_problem = "the assembly is " . scalar(@$cseqs) . " contigs, not one"; }
	elsif(length($cseqs->[0]) < $MIN_CIRCLE){ $contig_problem = "the contig is only " . length($cseqs->[0]) . " bp"; }
	else{ $seq = $cseqs->[0]; $input_len = length $seq; }
	finish(0, $contig_problem) if $contig_problem && !$opt{graph};
}

# ---- the SPAdes contigs as a graph ------------------------------------------
# @node holds every contig in both directions (2i forward, 2i+1 reverse);
# %kidx maps each K-mer to the places it occurs, as "node,position" strings.
my (@node, @ncov, %kidx);
my $have_graph = 0;
if($opt{spades} && -s $opt{spades}){
	my ($sids, $sseqs) = read_fasta($opt{spades});
	my $total = 0;
	for my $i (sort { length($sseqs->[$b]) <=> length($sseqs->[$a]) } 0 .. $#{ $sseqs || [] }){
		my $s = $sseqs->[$i];
		next if length($s) <= $K || $s =~ /[^ACGT]/;
		last if $total + length($s) > $MAX_INDEX;
		$total += length $s;
		my ($cov) = $sids->[$i] =~ /_cov_([\d.]+)/;
		push @node, $s, revcomp($s);
		push @ncov, $cov, $cov;
	}
	for my $id (0 .. $#node){
		my $s = $node[$id];
		for(my $i = 0; $i + $K <= length $s; $i++){
			my $k = substr($s, $i, $K);
			$kidx{$k} .= "$id,$i ";
		}
	}
	$have_graph = 1 if @node;
}
sub places { my ($k) = @_; return map { [split /,/] } split / /, ($kidx{$k} // ""); }

# ---- gaps bridged by single reads (reads=) ---------------------------------
# A short gap (a few bases RagTag padded to 100 N, or a stretch SPAdes also
# broke at) is spanned by reads that hold the sequence on both sides of it.
# %read_fill: "left K-mer|right K-mer" -> { fill => reads }.
my (%read_fill, @gap_anchor);
if($opt{reads} && $seq =~ /N/){
	while($seq =~ /N+/g){
		my ($a, $b) = ($-[0], $+[0]);
		my $l0 = $a - 3000; $l0 = 0 if $l0 < 0;
		my $left = substr($seq, $l0, $a - $l0); $left =~ s/^.*N//;
		my $right = substr($seq, $b, 3000); $right =~ s/N.*$//;
		next if length($left) < $RB_SLIDE + $K || length($right) < $RB_SLIDE + $K;
		# anchors stepped back from the gap edges: afin's last bases before a
		# gap are often wrong, and an anchor on them is in no read
		my @la = map { substr($left, length($left) - $K - $_, $K) } grep { $_ % 5 == 0 } 0 .. $RB_SLIDE;
		my @ra = map { substr($right, $_, $K) } grep { $_ % 5 == 0 } 0 .. $RB_SLIDE;
		push @gap_anchor, { key => substr($left, -$K) . "|" . substr($right, 0, $K), la => \@la, ra => \@ra,
			lw => substr($left, -$RB_SLIDE), rw => substr($right, 0, $RB_SLIDE) };
	}
}
# ---- joins without overlap, from the reads (reads=) -------------------------
# %abut: node id -> [[id2, reads], ...] for contigs whose end overlaps no other
# contig but runs straight on, in the reads, into the start of id2.
my %abut;
if($opt{reads} && ($have_graph || @gap_anchor)){
	my %dead;
	for my $id ($have_graph ? (0 .. $#node) : ()){
		my $cur = $node[$id]; my $cl = length $cur;
		my $has = 0;
		for my $pl (places(substr($cur, $cl - $K))){
			my ($id2, $pos2) = @$pl;
			next if $id2 == $id;
			my $ov = $pos2 + $K;
			next if $ov > $MAX_JOIN || $ov >= length $node[$id2];
			my $cmp = $ov < $cl ? $ov : $cl;
			if(substr($cur, $cl - $cmp) eq substr($node[$id2], $ov - $cmp, $cmp)){ $has = 1; last; }
		}
		$dead{$id} = 1 unless $has;
	}
	my $h = int($K / 2);
	my %jk;                    # junction K-mer -> [id, id2]
	for my $id (keys %dead){
		my $tail = substr($node[$id], -$h);
		for my $id2 (0 .. $#node){
			next if $id2 == $id || ($id2 ^ 1) == $id;     # itself, or its own reverse (a hairpin)
			my $k = $tail . substr($node[$id2], 0, $K - $h);
			push @{ $jk{$k} }, [$id, $id2];
		}
	}
	my %sup;
	for my $fq (split /,/, $opt{reads}){
		open my $f, "<", $fq or next;
		while(<$f>){
			my $r = <$f>; <$f>; <$f>;
			last unless defined $r;
			chomp $r; $r = uc $r;
			for my $x ($r, revcomp($r)){
				for my $ga (@gap_anchor){
					# the anchor nearest each gap edge that this read holds
					my ($ol, $i, $or, $j);
					for my $o (0 .. $#{ $ga->{la} }){ my $p = index($x, $ga->{la}[$o]); if($p >= 0){ ($ol, $i) = ($o * 5, $p); last; } }
					next unless defined $i;
					for my $o (0 .. $#{ $ga->{ra} }){ my $p = index($x, $ga->{ra}[$o], $i + 1); if($p >= 0){ ($or, $j) = ($o * 5, $p); last; } }
					next unless defined $j && $j >= $i + $K;
					# the join written the same way whichever anchors the read
					# held: the last $RB_SLIDE bases left of the gap, to the
					# first $RB_SLIDE right of it
					my $join = substr($ga->{lw}, 0, $RB_SLIDE - $ol) . substr($x, $i + $K, $j - $i - $K) . substr($ga->{rw}, $or);
					$read_fill{ $ga->{key} }{$join}++;
				}
				next unless %jk;
				for(my $i = 0; $i + $K <= length $x; $i++){
					my $k = substr($x, $i, $K);
					$sup{$k}++ if $jk{$k};
				}
			}
		}
		close $f;
	}
	for my $k (keys %sup){
		# a read gives the junction once in each direction, and the two
		# directions are separate entries (A end -> B start, rc B -> rc A)
		next if $sup{$k} < $MIN_ABUT;
		push @{ $abut{$_->[0]} }, [$_->[1], $sup{$k}] for @{ $jk{$k} };
	}
	if($ENV{IRLESS_DEBUG}){ print STDERR scalar(keys %dead), " dead-end contig ends; read-supported joins without overlap: ", join(" ", map { my $a = $_; map { "$a>$_->[0]($_->[1])" } @{ $abut{$a} } } sort { $a <=> $b } keys %abut), "\n"; }
}

# A walk from the end of $left to the start of $right. Returns
# (status, trimL, bridge, trimR, note): the join is
#   left minus its last trimL bases + bridge + right minus its first trimR bases.
# status: 'ok', 'none' (no walk) or 'ambiguous'.
sub bridge {
	my ($left, $right, $expected) = @_;
	my ($ll, $rl) = (length $left, length $right);
	# every way of joining the two sides: [bases added net, trimL, bridge, trimR, note]
	my @cand;

	# the two sides may simply overlap
	for(my $off = 0; $off <= $ANCHOR_SLIDE && $off + $K <= $rl; $off += 10){
		my $h = substr($right, $off, $K);
		next if $h =~ /[^ACGT]/;
		my $from = $ll - 2000; $from = 0 if $from < 0;
		my $p = index($left, $h, $from);
		while($p >= 0){
			my $ov = $ll - $p;                       # left[p..] against right[off..]
			if($off + $ov <= $rl && same_frac(substr($left, $p), substr($right, $off, $ov)) >= $MIN_IDENT){
				push @cand, [-$ov - $off, $ov, "", $off, "the two sides overlap by $ov bp"];
			}
			$p = index($left, $h, $p + 1);
		}
	}
	# a fill read straight off single reads that span the gap
	if(%read_fill && $ll >= $K && $rl >= $K){
		my $fills = $read_fill{substr($left, -$K) . "|" . substr($right, 0, $K)};
		if($fills && $ll >= $RB_SLIDE && $rl >= $RB_SLIDE){
			my @f = sort { $fills->{$b} <=> $fills->{$a} || $a cmp $b } keys %$fills;
			my ($n1, $n2) = ($fills->{$f[0]}, @f > 1 ? $fills->{$f[1]} : 0);
			if($n1 >= $MIN_ABUT && $n2 < $n1 / 2){
				my $net = length($f[0]) - 2 * $RB_SLIDE;
				push @cand, [$net, $RB_SLIDE, $f[0], $RB_SLIDE, sprintf("%d bp from %d spanning read%s", $net, $n1, $n1 == 1 ? "" : "s"), $n1];
			}
		}
	}
	WALK: {
	last WALK unless $have_graph;

	# anchor on the right: the first K-mer of $right that the graph knows
	my ($trimR, $H);
	for(my $off = 0; $off <= $ANCHOR_SLIDE && $off + $K <= $rl; $off++){
		my $h = substr($right, $off, $K);
		if($kidx{$h}){ ($trimR, $H) = ($off, $h); last; }
	}
	last WALK unless defined $H;
	my $rcheck = substr($right, $trimR, $ANCHOR_CHECK + $K);

	# anchor on the left: the last K-mer of $left that the graph knows
	my @queue;
	my $trimL;
	for(my $back = 0; $back <= $ANCHOR_SLIDE && $back + $K <= $ll; $back++){
		my $t = substr($left, $ll - $back - $K, $K);
		next unless $kidx{$t};
		for my $pl (places($t)){
			my ($id, $pos) = @$pl;
			my $m = $pos < $ANCHOR_CHECK ? $pos : $ANCHOR_CHECK;
			$m = $ll - $back - $K if $m > $ll - $back - $K;
			next if same_frac(substr($node[$id], $pos - $m, $m + $K), substr($left, $ll - $back - $K - $m, $m + $K)) < $MIN_IDENT;
			# the walk starts K-1 bases back, so an anchor on the right that
			# begins inside the left-hand sequence is still seen
			push @queue, { id => $id, start => $pos + $K, acc => substr($left, $ll - $back - ($K - 1), $K - 1), depth => 1, used => { $id => 1 }, cov => $ncov[$id] // 0 };
		}
		if(@queue){ $trimL = $back + $K - 1; last; }
	}
	last WALK unless @queue;

	my (%found, %fcov, $steps);
	while(my $it = shift @queue){
		last if ++$steps > $MAX_STEPS;
		my $prev = length $it->{acc};
		my $acc = $it->{acc} . substr($node[$it->{id}], $it->{start});
		# does this stretch reach the right-hand anchor?
		my $from = $prev - $K + 1; $from = 0 if $from < 0;
		my $q = index($acc, $H, $from);
		my $hit;
		while($q >= 0){
			if(same_frac(substr($acc, $q), $rcheck) >= $MIN_IDENT){ $hit = $q; last; }
			$q = index($acc, $H, $q + 1);
		}
		if(defined $hit){
			my $b = substr($acc, 0, $hit);
			$found{$b} //= $it->{depth};
			$fcov{$b} = $it->{cov} if !defined $fcov{$b} || $it->{cov} > $fcov{$b};
			next;
		}
		next if length($acc) > $MAX_WALK || $it->{depth} >= $MAX_DEPTH;
		# contigs that carry on from the end of this one
		my $cur = $node[$it->{id}];
		my $cl = length $cur;
		for my $pl (places(substr($cur, $cl - $K))){
			my ($id2, $pos2) = @$pl;
			next if $id2 == $it->{id} || $it->{used}{$id2};
			my $ov = $pos2 + $K;
			next if $ov > $MAX_JOIN || $ov >= length $node[$id2];
			my $cmp = $ov < $cl ? $ov : $cl;
			next unless substr($cur, $cl - $cmp) eq substr($node[$id2], $ov - $cmp, $cmp);
			my $c2 = $ncov[$id2] // 0;
			push @queue, { id => $id2, start => $ov, acc => $acc, depth => $it->{depth} + 1, used => { %{ $it->{used} }, $id2 => 1 }, cov => $c2 < $it->{cov} ? $c2 : $it->{cov} };
		}
		for my $j (@{ $abut{$it->{id}} || [] }){
			my ($id2) = @$j;
			next if $it->{used}{$id2};
			my $c2 = $ncov[$id2] // 0;
			push @queue, { id => $id2, start => 0, acc => $acc, depth => $it->{depth} + 1, used => { %{ $it->{used} }, $id2 => 1 }, cov => $c2 < $it->{cov} ? $c2 : $it->{cov} };
		}
	}
	for my $b (keys %found){
		push @cand, [length($b) - $trimL - $trimR, $trimL, $b, $trimR,
			sprintf("%d bp through %d SPAdes contig%s", length $b, $found{$b}, $found{$b} == 1 ? "" : "s"), $fcov{$b}];
	}
	}
	return ('none', 0, "", 0, $have_graph ? "no walk through the SPAdes contigs joins the two sides" : "the two sides do not overlap and there are no SPAdes contigs to walk through") unless @cand;
	# the same join found more than one way (an overlap, a walk, spanning
	# reads) is one candidate: compare what each makes of the two sides
	{
		my (%seen, @u);
		for my $c (@cand){
			my $joined = substr($left, 0, $ll - $c->[1]) . $c->[2] . substr($right, $c->[3]);
			if(exists $seen{$joined}){
				my $k = $u[$seen{$joined}];
				$k->[4] .= "; also $c->[4]" unless index($k->[4], $c->[4]) >= 0;
				$k->[5] = $c->[5] if defined $c->[5] && (!defined $k->[5] || $c->[5] > $k->[5]);
				next;
			}
			$seen{$joined} = scalar @u;
			push @u, $c;
		}
		@cand = @u;
	}
	# With an expected gap size (the N run RagTag sized from the reference) the
	# join closest to it wins; without one, an overlap of the two sides, then
	# the shortest walk. Two different joins that fit about equally well are
	# left alone.
	my $key = sub {
		my ($c) = @_;
		return abs($c->[0] - $expected) if defined $expected;
		return $c->[2] eq "" ? -1 : length $c->[2];
	};
	@cand = sort { $key->($a) <=> $key->($b) } @cand;
	if($ENV{IRLESS_DEBUG}){ print STDERR "join candidates (expected ", $expected // "none", "): ", join(" | ", map { "net $_->[0] trimL $_->[1] bridge " . length($_->[2]) . " trimR $_->[3] ($_->[4])" } @cand), "\n"; }
	if(@cand > 1){
		my ($k0, $k1) = ($key->($cand[0]), $key->($cand[1]));
		my $close = defined $expected ? ($k1 - $k0 < 50) : ($k0 >= 0 && $k1 < 1.2 * $k0 + 200);
		# two walks of nearly the same length are the two forms of a variant among
		# the reads (a bubble in the graph): the better covered one is the plastome
		if($close && $cand[0][2] ne "" && $cand[1][2] ne "" && abs(length($cand[0][2]) - length($cand[1][2])) <= 0.05 * length($cand[0][2]) + 20
		   && defined $cand[0][5] && defined $cand[1][5] && $cand[0][5] != $cand[1][5]){
			@cand[0, 1] = @cand[1, 0] if $cand[1][5] > $cand[0][5];
			$cand[0][4] .= sprintf(" (a second walk of %d bp, through less well covered contigs, was not used: a variant among the reads)", length $cand[1][2]);
			$close = 0;
		}
		# two walks that differ only by one stretch lying either way round are the
		# two forms of a single-copy region between inverted repeats (the SSC
		# flip-flop of a plastome with an IR): the same plastome, so take one,
		# the same one every time (orientation fixes the SSC direction later)
		if($close && $cand[0][0] == $cand[1][0] && length($cand[0][2]) == length($cand[1][2]) && $cand[0][2] ne $cand[1][2]){
			my ($b0, $b1) = ($cand[0][2], $cand[1][2]);
			my $p = 0; $p++ while $p < length($b0) && substr($b0, $p, 1) eq substr($b1, $p, 1);
			my $q = 0; $q++ while $q < length($b0) - $p && substr($b0, -1 - $q, 1) eq substr($b1, -1 - $q, 1);
			my ($m0, $m1) = (substr($b0, $p, length($b0) - $p - $q), substr($b1, $p, length($b1) - $p - $q));
			# the flipped stretch may reach into the repeat ends it sits between
			my $flip = length($m0) >= 200 && same_frac($m1, revcomp($m0)) >= $MIN_IDENT;
			unless($flip){
				for my $ext (1 .. 3000){
					last if $p - $ext < 0 || $q - $ext < 0 || $ext > $p || $ext > $q;
					my $a0 = substr($b0, $p - $ext, length($b0) - $p - $q + 2 * $ext);
					my $a1 = substr($b1, $p - $ext, length($b1) - $p - $q + 2 * $ext);
					if($a1 eq revcomp($a0)){ $flip = 1; last; }
				}
			}
			if($flip){
				@cand[0, 1] = @cand[1, 0] if $cand[1][2] lt $cand[0][2];
				$cand[0][4] .= sprintf(" (a %d bp stretch fits either way round, as a single-copy region between inverted repeats does; one form taken)", length $m0);
				$close = 0;
			}
		}
		if($close && ($cand[0][2] ne $cand[1][2] || $cand[0][0] != $cand[1][0])){
			return ('ambiguous', 0, "", 0, sprintf("%d different joins fit about equally well (%d and %d bp net)", scalar(@cand), $cand[0][0], $cand[1][0]));
		}
	}
	$cand[0][4] .= " (the scaffold gap was sized at $expected bp)" if defined $expected && abs($cand[0][0] - $expected) > 100;
	# the two sides overlapping in more than one way means a tandem repeat
	my $registers = grep { $_->[2] eq "" } @cand;
	$cand[0][4] .= " (inside a tandem repeat, where they overlap in $registers ways: the number of repeat units is uncertain)" if $cand[0][2] eq "" && $registers > 1;
	return ('ok', @{ $cand[0] }[1 .. 4]);
}

# ---- 0. the circle from the SPAdes contigs alone (graph=1) -------------------
# The single-copy SPAdes contigs are the fixed points; each is joined to the
# next by a walk through the contigs that are not (repeats, and pieces too
# short to place). Every circle that passes through each single-copy contig
# once is found. A repeat present twice in opposite directions allows two
# (the stretch between the copies can lie either way round, as the SSC does
# between the copies of an IR); the one that follows the reference is used.
my ($circle, $close_note, $n);
my $gap_note = "";
my ($graph_fail, $path_note);
sub successors {          # kept nodes whose start overlaps the end of node $id: [id2, overlap]
	my ($id, $keep) = @_;
	my $cur = $node[$id]; my $cl = length $cur;
	my (@out, %seen);
	for my $pl (places(substr($cur, $cl - $K))){
		my ($id2, $pos2) = @$pl;
		next if $id2 == $id || !$keep->[$id2] || $seen{$id2}++;
		my $ov = $pos2 + $K;
		next if $ov > $MAX_JOIN || $ov >= length $node[$id2];
		my $cmp = $ov < $cl ? $ov : $cl;
		next unless substr($cur, $cl - $cmp) eq substr($node[$id2], $ov - $cmp, $cmp);
		push @out, [$id2, $ov];
	}
	return @out;
}
sub graph_circle {
	return "there are no SPAdes contigs" unless $have_graph;
	return "the SPAdes contig names carry no coverage" if grep { !defined } @ncov;
	# usual depth: the length-weighted median over contigs of 1 kb and more
	my @big = sort { $ncov[$a] <=> $ncov[$b] } grep { !($_ & 1) && length($node[$_]) >= 1000 } 0 .. $#node;
	return "no SPAdes contig of 1 kb or more" unless @big;
	my ($tot, $run, $med) = (0, 0);
	$tot += length $node[$_] for @big;
	for (@big){ $run += length $node[$_]; if($run >= $tot / 2){ $med = $ncov[$_]; last; } }
	my @keep = map { $ncov[$_] >= $GRAPH_MIN_COV * $med ? 1 : 0 } 0 .. $#node;
	# single-copy: one way on at each end, and long enough to be worth fixing in place
	my (@succ, @is_anchor, @anchors);
	for my $id (grep { $keep[$_] } 0 .. $#node){ $succ[$id] = [ successors($id, \@keep) ]; }
	for my $id (grep { $keep[$_] && !($_ & 1) } 0 .. $#node){
		next if length($node[$id]) < $GRAPH_MIN_ANCHOR;
		next if @{ $succ[$id] } > 1 || @{ $succ[$id ^ 1] } > 1;
		push @anchors, $id; $is_anchor[$id] = $is_anchor[$id ^ 1] = 1;
	}
	return "only " . scalar(@anchors) . " single-copy SPAdes contig" if @anchors < 2;
	return scalar(@anchors) . " single-copy SPAdes contigs, too many to arrange" if @anchors > $GRAPH_MAX_ANCHORS;
	# links: from the end of each single-copy contig, through the others, to the next single-copy contig
	my %link;                  # {from}{to} = [sequence between, overlap of 'to' with what precedes it]
	for my $from (map { ($_, $_ ^ 1) } @anchors){
		my @queue = ([$from, "", 0, { $from => 1 }]);
		my $steps = 0;
		while(my $it = shift @queue){
			last if ++$steps > $MAX_STEPS;
			my ($id, $acc, $depth, $used) = @$it;
			for my $s (@{ $succ[$id] || [] }){
				my ($id2, $ov) = @$s;
				if($is_anchor[$id2]){
					next if ($id2 >> 1) == ($from >> 1);
					$link{$from}{$id2} = [$acc, $ov] if !$link{$from}{$id2} || length($acc) < length($link{$from}{$id2}[0]);
					next;
				}
				next if $used->{$id2} || $depth >= $MAX_DEPTH;
				my $acc2 = $acc . substr($node[$id2], $ov);
				next if length($acc2) > $MAX_WALK;
				push @queue, [$id2, $acc2, $depth + 1, { %$used, $id2 => 1 }];
			}
		}
	}
	# every circle through all the single-copy contigs (starting with the first
	# one forward), or, where the graph has dead ends, every line through them
	my (@cycles, @paths, %seen_path);
	my $walk; $walk = sub {
		my ($path, $seen, $circular) = @_;
		return if @cycles + @paths >= 64;
		my $cur = $path->[-1];
		if(@$path == @anchors){
			if($circular){ push @cycles, [@$path] if $link{$cur}{$anchors[0]}; }
			else{
				my $rev = join(",", map { $_ ^ 1 } reverse @$path);
				push @paths, [@$path] unless $seen_path{$rev};
				$seen_path{join(",", @$path)} = 1;
			}
			return;
		}
		for my $nx (sort { $a <=> $b } keys %{ $link{$cur} || {} }){
			next if $seen->{$nx >> 1};
			$walk->([@$path, $nx], { %$seen, ($nx >> 1) => 1 }, $circular);
		}
	};
	$walk->([$anchors[0]], { ($anchors[0] >> 1) => 1 }, 1);
	unless(@cycles){
		for my $st (map { ($_, $_ ^ 1) } @anchors){ $walk->([$st], { ($st >> 1) => 1 }, 0); }
	}
	return "the " . scalar(@anchors) . " single-copy SPAdes contigs cannot be joined into one circle or one line" unless @cycles || @paths;
	my $circular = @cycles ? 1 : 0;
	my @cand = $circular ? @cycles : @paths;
	# more than one: the one that follows the reference
	my $pick = 0; my $choice = "";
	if(@cand > 1){
		my @score = map { colinear($cand[$_], $circular) } 0 .. $#cand;
		if(defined $score[0]){
			my @order = sort { $score[$b] <=> $score[$a] || $a <=> $b } 0 .. $#cand;
			$pick = $order[0];
			# a circle or line that follows the reference throughout has every
			# join but one (the wrap past the end of the reference) in order
			my ($top, $all) = ($score[$order[0]], $circular ? scalar(@anchors) : scalar(@anchors) - 1);
			my $tie = $top == $score[$order[1]];
			$choice = $top < $all
				? sprintf("; %d arrangements were possible and none follows the reference throughout (the one used does at %d of %d joins%s): this plastome is arranged differently from the reference, check the order",
					scalar(@cand), $top, $all, $tie ? ", as does another" : "")
				: $tie
				? sprintf("; %d arrangements were possible, the reference does not decide between the best of them, and the first was used: check the order", scalar @cand)
				: sprintf("; %d arrangements were possible and the one that follows the reference was used", scalar @cand);
		}
		else{
			$choice = sprintf("; %d arrangements were possible and there was no reference to choose by, so the first was used: check the order", scalar @cand);
		}
	}
	if(@cand == 1){
		my $sc = colinear($cand[0], $circular);
		my $all = $circular ? scalar(@anchors) : scalar(@anchors) - 1;
		$choice = sprintf("; the order does not follow the reference throughout (%d of %d joins): this plastome is arranged differently from the reference", $sc, $all)
			if defined $sc && $sc < $all;
	}
	my @c = @{ $cand[$pick] };
	my $s = $node[$c[0]];
	my $between = 0;
	for my $i (1 .. $#c){
		my $l = $link{$c[$i - 1]}{$c[$i]};
		$s .= $l->[0] . substr($node[$c[$i]], $l->[1]);
		$between += length $l->[0];
	}
	my $what = sprintf("%d single-copy SPAdes contigs joined through %d bp of repeats and short contigs between them%s", scalar(@anchors), $between, $choice);
	unless($circular){
		# a line: the ends are dead ends of the SPAdes graph (in clovers, a
		# tandem array SPAdes does not cross). It becomes the contig to close.
		$seq = $s; $input_len = length $s; $contig_problem = undef;
		$path_note = "$what; the two ends are dead ends of the SPAdes graph";
		return "the SPAdes contigs give one line, not a circle";
	}
	my $l = $link{$c[-1]}{$c[0]};
	$s .= $l->[0]; $between += length $l->[0];
	$s = substr($s, $l->[1]);        # the end now repeats the start of the first contig
	$circle = $s;
	$close_note = sprintf("built from %d single-copy SPAdes contigs joined through %d bp of repeats and short contigs between them%s", scalar(@anchors), $between, $choice);
	return;
}
# How well a circle of single-copy contigs follows the reference: the number
# of neighbours that lie in the same direction and in reference order.
my %refk;
sub colinear {
	my ($cyc, $circular) = @_;
	return unless $opt{ref} && -s $opt{ref};
	unless(%refk){
		my ($rids, $rseqs) = read_fasta($opt{ref});
		return unless $rseqs && @$rseqs;
		my $r = $rseqs->[0];
		for(my $i = 0; $i + $IR_K <= length $r; $i++){
			my $k = substr($r, $i, $IR_K);
			$refk{$k} = exists $refk{$k} ? -1 : $i;
		}
	}
	my @place;                 # per contig as walked: [direction, reference position]
	for my $id (@$cyc){
		my $s = $node[$id];
		my (@f, @r);
		for(my $i = 0; $i + $IR_K <= length $s; $i += 50){
			my $k = substr($s, $i, $IR_K);
			my $p = $refk{$k}; push @f, $p if defined $p && $p >= 0;
			$p = $refk{revcomp($k)}; push @r, $p if defined $p && $p >= 0;
		}
		my ($dir, $h) = @f >= @r ? (1, \@f) : (-1, \@r);
		return 0 unless @$h;
		my @sorted = sort { $a <=> $b } @$h;
		push @place, [$dir, $sorted[$#sorted / 2]];
	}
	my $best = 0;
	for my $dir (1, -1){
		my ($good, $wraps) = (0, 0);
		for my $i (0 .. ($circular ? $#place : $#place - 1)){
			my ($x, $y) = ($place[$i], $place[($i + 1) % @place]);
			next unless $x->[0] == $dir && $y->[0] == $dir;
			if($dir * ($y->[1] - $x->[1]) > 0){ $good++; } else { $wraps++; }
		}
		$good++ if $wraps == 1;          # the one step past the end of the reference
		$best = $good if $good > $best;
	}
	return $best;
}
if($opt{graph}){
	$graph_fail = graph_circle();
	if(!defined $circle && $contig_problem){
		finish(0, "the SPAdes contigs do not give a circle ($graph_fail) and $contig_problem");
	}
	if(defined $path_note){
		# kept for the caller, which can let afin extend its ends and try again
		open my $po, ">", "$out_fa.path.fa" or finish(0, "cannot write $out_fa.path.fa");
		print $po ">${name}_spades_path\n$seq\n";
		close $po;
	}
}

unless(defined $circle){
# ---- 1. N runs ---------------------------------------------------------------
my @gaps;
while($seq =~ /N+/g){ push @gaps, [$-[0], $+[0]]; }
my ($filled, @gap_notes) = (0);
for my $g (reverse @gaps){
	my ($a, $b) = @$g;
	my $l0 = $a - 3000; $l0 = 0 if $l0 < 0;
	my $left = substr($seq, $l0, $a - $l0);
	my $right = substr($seq, $b, 3000);
	$left =~ s/^.*N//;                 # stay clear of a neighbouring gap
	$right =~ s/N.*$//;
	if(length($left) < 2 * $K || length($right) < 2 * $K){ push @gap_notes, "a gap too close to another was left"; next; }
	# RagTag writes 100 N where it could not size the gap
	my ($st, $tl, $br, $tr, $note) = bridge($left, $right, $b - $a == 100 ? undef : $b - $a);
	if($st eq 'ok'){
		substr($seq, $a - $tl, ($b + $tr) - ($a - $tl)) = $br;
		$filled++;
		push @gap_notes, $note if $note =~ /sized at|second walk/;
	}
	else{ push @gap_notes, "a gap of " . ($b - $a) . " N left ($note)"; }
}
$gap_note = @gaps ? sprintf("; %d of %d N gap%s filled from the SPAdes contigs", $filled, scalar(@gaps), @gaps == 1 ? "" : "s") : "";
$gap_note .= " (" . join("; ", @gap_notes) . ")" if @gap_notes;
$n = length $seq;

if($opt{fill_only}){
	my $note = @gaps ? sprintf("%d of %d N gap%s filled", $filled, scalar(@gaps), @gaps == 1 ? "" : "s") : "no N gaps";
	$note .= " (" . join("; ", @gap_notes) . ")" if @gap_notes;
	finish(0, $note) unless $filled;
	open my $fo, ">", $out_fa or finish(0, "cannot write $out_fa");
	print $fo ">$name\n";
	print $fo substr($seq, $_ * 80, 80), "\n" for 0 .. int((length($seq) - 1) / 80);
	close $fo;
	finish(1, "$note; " . (length($seq) - $input_len >= 0 ? "+" : "") . (length($seq) - $input_len) . " bp");
}

# ---- 2. close the circle -----------------------------------------------------
{
	# 2a. the two ends overlap: seeds from the start, looked up in the second half
	my %votes;
	my $half = int($n / 2);
	my $span = $SEED_SPAN < $half - $K ? $SEED_SPAN : $half - $K;
	for(my $o = 0; $o + $K <= $span; $o += $SEED_STEP){
		my $seed = substr($seq, $o, $K);
		next if $seed =~ /[^ACGT]/;
		my $p = index($seq, $seed, $half);
		while($p >= 0){ $votes{$p - $o}++; $p = index($seq, $seed, $p + 1); }
	}
	my @periods = sort { $votes{$b} <=> $votes{$a} || $b <=> $a } keys %votes;
	for my $cand (@periods[0 .. ($#periods < 4 ? $#periods : 4)]){
		last if $votes{$cand} < $MIN_VOTES;
		my $o = $n - $cand;
		next if $o < $MIN_OVERLAP || $cand < $MIN_CIRCLE;
		my $id = same_frac(substr($seq, 0, $o), substr($seq, $cand, $o));
		next if $id < $MIN_IDENT;
		# one turn, from the middle of the overlap, away from the contig tips
		$circle = substr($seq, int($o / 2), $cand);
		$close_note = sprintf("the contig ends overlap by %d bp at %.1f%% identity", $o, 100 * $id);
		last;
	}
	# 2b. a walk from the end of the contig to its start
	unless(defined $circle){
		my ($st, $tl, $br, $tr, $note) = bridge(substr($seq, -3000), substr($seq, 0, 3000));
		if($st eq 'ok'){
			$circle = substr($seq, $tr, $n - $tl - $tr) . $br;
			$close_note = "the contig ends are joined by $note";
		}
		else{
			finish(0, defined $path_note
				? "the SPAdes contigs give one $n bp contig ($path_note), and it does not close into a circle"
				: "the $n bp contig does not close into a circle: its ends do not overlap and $note$gap_note");
		}
	}
}
$close_note .= defined $path_note ? "; the contig is $path_note" : " (the SPAdes contigs alone did not give a circle: $graph_fail)" if defined $graph_fail;
}
my $period = length $circle;
finish(0, "the closed circle is only $period bp") if $period < $MIN_CIRCLE;
finish(0, "the closed circle contains bases other than A, C, G, T and N") if $circle =~ /[^ACGTN]/;

# ---- 3. start at the tRNA upstream of psbA -----------------------------------
# psbA: the 1.2 kb window of the circle richest in psbA k-mers (either strand).
sub find_psba {
	my ($c) = @_;
	return unless $opt{genes} && -s $opt{genes};
	my ($gids, $gseqs) = read_fasta($opt{genes});
	return unless $gids;
	my (%sense, %anti, $used);
	for my $i (0 .. $#$gids){
		next unless $gids->[$i] =~ /^psbA(_|$)/i;
		last if ++$used > 300;
		my $s = $gseqs->[$i]; my $r = revcomp($s);
		for(my $j = 0; $j + $PSBA_K <= length $s; $j++){
			$sense{substr($s, $j, $PSBA_K)} = 1;
			$anti{substr($r, $j, $PSBA_K)} = 1;
		}
	}
	return unless %sense;
	my $p = length $c;
	my $bin = 200; my $nb = int($p / $bin) + 1;
	my (@fs, @fa);
	my $cc = $c . substr($c, 0, $PSBA_K - 1);
	for(my $i = 0; $i < $p; $i++){
		my $k = substr($cc, $i, $PSBA_K);
		$fs[int($i / $bin)]++ if $sense{$k};
		$fa[int($i / $bin)]++ if $anti{$k};
	}
	my ($best, $bpos, $bstrand) = (0);
	for my $strand ("+", "-"){
		my $f = $strand eq "+" ? \@fs : \@fa;
		for my $b0 (0 .. $nb - 1){
			my $sum = 0;
			$sum += ($f->[($b0 + $_) % $nb] // 0) for 0 .. 5;
			($best, $bpos, $bstrand) = ($sum, ($b0 * $bin + 3 * $bin) % $p, $strand) if $sum > $best;
		}
	}
	return unless $best >= 150;
	return $bpos;                     # middle of psbA
}
# trnH-GUG on either strand of the circle (the circle is extended so a copy
# across the cut is seen). Seeds of $TRNH_K bp pick the candidate places; each
# is then aligned with gaps allowed, because the tRNA differs by a base or two
# in length between lineages (73 bp in Arabidopsis). Returns
# [start, strand, identity, aligned length], best first.
sub align_trnh {
	my ($q, $s) = @_;      # all of $q against any stretch of $s; edit distance
	my ($ql, $sl) = (length $q, length $s);
	my @prev = (0) x ($sl + 1);
	my @pstart = (0 .. $sl);
	for my $i (1 .. $ql){
		my @row = ($i); my @start = (0);
		my $qc = substr($q, $i - 1, 1);
		for my $j (1 .. $sl){
			my $best = $prev[$j - 1] + ($qc eq substr($s, $j - 1, 1) ? 0 : 1); my $st = $pstart[$j - 1];
			if($prev[$j] + 1 < $best){ $best = $prev[$j] + 1; $st = $pstart[$j]; }
			if($row[$j - 1] + 1 < $best){ $best = $row[$j - 1] + 1; $st = $start[$j - 1]; }
			$row[$j] = $best; $start[$j] = $st;
		}
		@prev = @row; @pstart = @start;
	}
	my $end = 0;
	for my $j (1 .. $sl){ $end = $j if $prev[$j] < $prev[$end]; }
	return ($prev[$end], $pstart[$end], $end);      # edits, start, end (exclusive)
}
sub find_trnh {
	my ($c) = @_;
	my $tl = length $TRNH;
	my $pad = 10;
	my $cc = $c . substr($c, 0, $tl + 2 * $pad);
	my (@hits, %seen);
	for my $strand ("+", "-"){
		my $q = $strand eq "+" ? $TRNH : revcomp($TRNH);
		my %diag;
		for(my $i = 0; $i + $TRNH_K <= $tl; $i++){
			my $kmer = substr($q, $i, $TRNH_K);
			my $p = index($cc, $kmer);
			while($p >= 0){ $diag{$p - $i}++; $p = index($cc, $kmer, $p + 1); }
		}
		for my $d (sort { $diag{$b} <=> $diag{$a} || $a <=> $b } keys %diag){
			my $w0 = $d - $pad; $w0 = 0 if $w0 < 0;
			my $win = substr($cc, $w0, $tl + 2 * $pad);
			next if length($win) < $tl - $pad;
			my ($edits, $st, $en) = align_trnh($q, $win);
			my $id = 1 - $edits / $tl;
			next if $id < $TRNH_IDENT;
			my $pos = ($w0 + $st) % length($c);
			next if $seen{"$strand $pos"}++;
			next if grep { $_->[1] eq $strand && abs($_->[0] - $pos) < $tl } @hits;
			push @hits, [$pos, $strand, $id, $en - $st];
		}
	}
	return sort { $b->[2] <=> $a->[2] || $a->[0] <=> $b->[0] } @hits;
}

my $start_note;
my $psba_pos = find_psba($circle);
my @trnh = find_trnh($circle);
my $chosen;
if(defined $psba_pos){
	# the trnH-GUG next to psbA: psbA begins within $PSBA_REACH of it, on the
	# side the tRNA runs towards when read as GGCGAACGACG...
	my @near;
	for my $h (@trnh){
		my ($pos, $strand, $id, $alen) = @$h;
		my $d = $strand eq "+" ? ($psba_pos - $pos) % $period : ($pos + $alen - $psba_pos) % $period;
		push @near, [@$h, $d] if $d <= $PSBA_REACH;
	}
	@near = sort { $a->[4] <=> $b->[4] } @near;
	if(@near){
		$chosen = $near[0];
		$start_note = sprintf("starts at the trnH-GUG upstream of psbA (%.0f%% identical to the reference tRNA)", 100 * $chosen->[2]);
	}
}
if(!$chosen && @trnh){
	$chosen = $trnh[0];
	$start_note = sprintf("starts at trnH-GUG (%.0f%% identical to the reference tRNA; %s%s)", 100 * $chosen->[2],
		defined $psba_pos ? "no trnH-GUG lies just upstream of psbA, so check the start" : "psbA was not located",
		@trnh > 1 ? "; " . scalar(@trnh) . " trnH-like sequences, the best was used" : "");
}
if($chosen){
	my ($pos, $strand, $tid, $alen) = @$chosen;
	if($strand eq "-"){
		my $end = ($pos + $alen) % $period;      # first base after the tRNA
		$circle = revcomp($circle);
		$pos = ($period - $end) % $period;
	}
	$circle = substr($circle, $pos) . substr($circle, 0, $pos);
}
else{
	$start_note = "trnH-GUG was not found, so the start point is where the contig was cut";
}

# ---- 4. longest inverted repeat ---------------------------------------------
my $doubled = $circle . substr($circle, 0, $IR_K - 1);
my %kpos;
for(my $i = 0; $i < $period; $i++){ $kpos{substr($doubled, $i, $IR_K)} = 1; }
my ($longest, $run_start, $last_hit) = (0, undef, undef);
for(my $i = 0; $i < $period; $i++){
	my $k = substr($doubled, $i, $IR_K);
	next if $k =~ /N/;
	my $rc = revcomp($k);
	next unless $kpos{$rc} && $rc ne $k;
	if(defined $last_hit && $i - $last_hit <= $IR_GAP){ $last_hit = $i; }
	else{ $run_start = $i; $last_hit = $i; }
	my $len = $last_hit - $run_start + $IR_K;
	$longest = $len if $len > $longest;
}
# the same for a stretch present twice in the same direction: no plastome
# holds one of several kb, a scaffold built from overlapping contigs does
{
	my %count;
	for(my $i = 0; $i < $period; $i++){ $count{substr($doubled, $i, $IR_K)}++; }
	my ($dlong, $ds, $dl) = (0);
	for(my $i = 0; $i < $period; $i++){
		my $k = substr($doubled, $i, $IR_K);
		next if $k =~ /N/ || $count{$k} < 2;
		if(defined $dl && $i - $dl <= $IR_GAP){ $dl = $i; }
		else{ $ds = $i; $dl = $i; }
		$dlong = $dl - $ds + $IR_K if $dl - $ds + $IR_K > $dlong;
	}
	finish(0, "the $period bp circle repeats a stretch of about $dlong bp, so the contig it was closed from holds the same sequence twice") if $dlong > $MAX_DIRECT;
}
if(defined $max_ir && $longest > $max_ir){
	finish(0, "the contig closes into a $period bp circle but holds an inverted repeat of about $longest bp, so it is not a plastome without an IR");
}

open my $out, ">", $out_fa or finish(0, "cannot write $out_fa");
print $out ">$name\n$circle\n";
close $out;
my $n_left = ($circle =~ tr/N//);
finish(1, sprintf("%d bp circle%s; %s%s; %s; longest inverted repeat %d bp%s",
	$period, $close_note =~ /^built from/ ? "" : " from a $input_len bp contig", $close_note, $gap_note, $start_note, $longest, $n_left ? "; $n_left N remain" : ""));
