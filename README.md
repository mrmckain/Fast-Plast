Fast-Plast: Rapid de novo assembly and finishing for whole chloroplast genomes
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.973887.svg)](https://doi.org/10.5281/zenodo.973887)
=============
<b>Authors</b>: Michael R. McKain, <a href="https://github.com/afinit/afin">Mark Wilson</a><br>
</br>
Version 1.3.6<br>
</br>
<b>Contact</b>: https://github.com/mrmckain

<img src="https://github.com/mrmckain/Fast-Plast/blob/master/extras/Fast-Plast_Logo.png" width="256" alt="fast-plast_logo" align="middle">

<h1>Description</h1>

Fast-Plast is a pipeline that leverages existing and novel programs to quickly assemble, orient, and verify whole chloroplast genome sequences. For most datasets with sufficient data, Fast-Plast is able to produce a full-length de novo chloroplast genome assembly in less than 20 minutes with no user mediation. In addition to a chloroplast sequence, Fast-Plast identifies chloroplast genes present in the final assembly.

Currently, Fast-Plast is written to accomodate Illumina data, although most data types could be used.

Fast-Plast uses a de novo assembly approach by combining the De Bruijn graph-based method of SPAdes with an iterative seed-based assembly implemented in afin to close gaps of contigs with low coverage. When more than one contig remains, the pipeline uses RagTag to order and orient the contigs against a closely related reference plastome and then re-extends with afin to close the joins. The pipeline then identifies regions from the quadripartite structure of the chloroplast genome, assigns identity, and orders them according to standard convention. A coverage analysis is then conducted to assess the quality of the final assembly.

<h1>What's new in 1.3.0</h1>

Version 1.3.0 modernizes the pipeline's dependencies and installation and moves the reference database out of the repository. In brief:

* Read trimming now uses <b>fastp</b> in place of Trimmomatic.
* Gzipped reads are streamed through <b>pigz</b> (falling back to gzip), which is faster and handles multi-member gzip transparently.
* Scaffolding now uses <b>RagTag</b> (reference-guided ordering/orienting) in place of SSPACE, removing the SSPACE and Bowtie1 dependencies. afin then re-extends the ordered scaffold to close gaps.
* Tools are resolved from your <b>PATH</b> at runtime (with optional per-tool environment overrides), so Fast-Plast installs cleanly from conda and no longer bakes absolute paths into the driver script.
* The bundled GenBank plastome reference set is now hosted on <b>Zenodo</b> and fetched on demand, rather than shipped in the repository. Reference headers are bare accessions, with taxonomy stored in a companion metadata table.

See the <a href="#changelog">Changelog</a> for details.

<h1>Dependencies</h1>

Fast-Plast requires a number of commonly used bioinformatics programs. The simplest way to obtain them is via conda (see Installation); they can also be installed by hand as long as each is available on your `PATH`.

* Perl 5.x which has been installed with threading enabled (see <a href="https://perlmaven.com/how-to-build-perl-from-source-code">How to build perl from source</a>, if needed).
* <a href="https://github.com/OpenGene/fastp">fastp</a> (initial read cleaning)
* <a href="https://zlib.net/pigz/">pigz</a> (parallel decompression of gzipped reads; gzip is used as a fallback)
* <a href="http://bowtie-bio.sourceforge.net/bowtie2/index.shtml">Bowtie2</a> (read reduction to only chloroplast-like reads)
* <a href="http://bioinf.spbau.ru/spades">SPAdes</a> (initial assembly)
* <a href="https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE_TYPE=BlastDocs&DOC_TYPE=Download">BLAST+</a> (multiple checks for gene content)
* <a href="https://github.com/malonge/RagTag">RagTag</a> (reference-guided scaffolding when a single contig is not obtainable)
* <a href="https://github.com/lh3/minimap2">minimap2</a> (required by RagTag)
* <a href="https://www.r-project.org/">R</a> (required to plot coverage)

<h3>afin</h3>

* c++ complier with c++11 support and zlib.h.  zlib.h is a standard base library for most Unix systems but can be obtained <a href="http://www.zlib.net/">here</a>.

<h3>Coverage Analysis</h3>

* <a href="http://www.genome.umd.edu/jellyfish.html#Release">Jellyfish 2</a><br>
* R

Memory requirements will vary based on the size of your data set. Expect to use 1.5-2x the memory for the size of your reads files. If your data set is exceptionally large, we have found success in reducing the dataset to 5-10 million reads and running them through Fast-Plast.

<h1>Installation</h1>

Fast-Plast has been tested on Linux but should be compatible with any flavor that can handle dependencies.

Clone the Github repository:

    git clone https://github.com/mrmckain/Fast-Plast.git

<h3>Dependencies via conda (recommended)</h3>

All external dependencies are available through conda (bioconda). From the cloned repository, an environment file is provided:

    conda env create -f environment.yml
    conda activate fast-plast

This installs fastp, pigz, Bowtie2, SPAdes, BLAST+, RagTag, minimap2, Jellyfish 2, and R. With the environment active, every tool is on your `PATH` and Fast-Plast will find it automatically.

<h3>Compiling afin</h3>

afin is the compiled C++ core and must be built once:

    cd afin
    make
    cd ..

Instructions for direct compilation of afin can also be found <a href="https://github.com/mrmckain/Fast-Plast/tree/master/afin">here</a>.

<h3>Reference database</h3>

The GenBank plastome reference set is no longer shipped in the repository (it is too large). It is hosted on Zenodo and installed with the provided fetch script:

    bin/fetch_plastome_db.sh

This downloads the database archive, verifies it against a checksum, and installs `GenBank_Plastomes` and `GenBank_Plastomes.metadata.tsv` into `bin/`, where Fast-Plast expects them. Run it once after cloning. See <a href="#reference-database">Reference Database</a> below for details.

<h3>Tool resolution and overrides</h3>

Fast-Plast locates each external tool on your `PATH` at runtime. If a tool is installed somewhere unusual, or you want to pin a specific build, you can override any tool without editing the script by exporting an environment variable, for example:

    export FP_FASTP=/opt/fastp/bin/fastp
    export FP_BLAST=/opt/blast/bin/blastn
    export FP_SPADES=/opt/spades/bin/spades.py

Corresponding variables exist for the other tools (`FP_BOWTIE2`, `FP_JELLYFISH`, `FP_PIGZ`, `FP_AFIN`, and so on). The location of the reference data can be overridden with `FASTPLAST_SHARE`.

<h1>Input</h1>

<h3>Reads</h3>
Input files are in FASTQ format. The data are not expected to be adapter trimmed or quality filtered, though this will not impede the assembly.

Fast-Plast was built for genome survey sequence (aka genome skimming or low-pass genome sequencing) data. Sequence capture data can be used but needs to be normalized first.  If your data are from a sequence capture experiment (aka target enrichments or anchored phylogenomics), we suggest using the normalization method packaged with <a href="https://github.com/trinityrnaseq/trinityrnaseq/wiki">Trinity</a>, <a href="http://ged.msu.edu/papers/2012-diginorm/">khmer</a>, or <a href="https://sourceforge.net/projects/bbmap/">bbnorm</a>.

<h3>Bowtie Index</h3>

Fast-Plast is packaged (via the Zenodo download above) with a large set of whole chloroplast genomes from GenBank, spanning a wide range of diversity including marine algae, angiosperms, ferns, and more. To choose references for read mapping, use the `--bowtie_index` option with a taxon of interest; Fast-Plast will pull all matching members and build a Bowtie2 index. If your taxon is not present, or you pass "All" or "GenBank", Fast-Plast uses one representative sequence from each order present. "All" is the default.

Example:

    --bowtie_index Poales

This will use all available Poales plastomes in the data set.

Any of the following taxonomic levels is accepted for `--bowtie_index`: genus, species epithet, tribe (if applicable), subfamily (if applicable), family, and order. Multiple taxa may be given as a comma-separated list. Matching is case-insensitive. A two-word term names a species exactly, for example `--bowtie_index "Sorghum bicolor"` (or `Sorghum_bicolor`): every accession of that species is used for the index, and the first of them also serves as the reference for scaffolding and the afin strand check, which skips the search of the whole database for a reference. This is the fastest and most specific setting when the species, or a very close relative, is already in the database. `--scaffold_reference` still takes precedence if given.

The taxa and accessions currently available are enumerated in the companion metadata table, `bin/GenBank_Plastomes.metadata.tsv` (installed by the fetch script). This table is the authoritative, versioned record of database contents; consult it (or the Zenodo record) for the current set of orders, families, and genera rather than a static list.

<h3>User Provided Bowtie Index</h3>

A user-made bowtie index can be provided using the --user_bowtie option. The full path to the index should be given. If this option is used, the --bowtie_index option will be ignored.

<h3>Name</h3>

The --name option should be used with each run. This simply gives a prefix to all files. The default is "Fast-Plast".

<h1 id="reference-database">Reference Database</h1>

The reference plastome database is distributed separately from the code, on Zenodo, and consists of two files:

* `GenBank_Plastomes` — a FASTA of whole chloroplast genomes whose headers are bare, unique accessions (e.g. `>NC_000932.1`). Short accession headers are compact and avoid BLAST identifier-length limits.
* `GenBank_Plastomes.metadata.tsv` — a tab-separated table mapping each accession to its taxonomy (`accession`, `genus`, `species`, `tribe`, `subfamily`, `family`, `order`, `source`). Ranks that are genuinely not assigned are recorded as `NA`.

Fast-Plast reads taxonomy from this metadata table for both per-order representative sampling and `--bowtie_index` taxon selection. (For backward compatibility, if the metadata table is absent, Fast-Plast falls back to reading taxonomy from legacy rich-format headers.)

<h3>Installing / updating the database</h3>

    bin/fetch_plastome_db.sh

fetches the current release, verifies its checksum, and installs both files into `bin/`. To pin or change the release, edit the version, URL, and checksum at the top of the script.

<h3>Maintainer tools</h3>

Two scripts in `bin/` are used to build a new database release and are not needed for normal runs:

* `normalize_plastome_db.pl` — converts a legacy rich-header FASTA into the accession-header FASTA plus the metadata table.
* `repair_taxonomy.py` — re-fetches taxonomy for accessions with missing ranks directly from NCBI (accession → TaxId → lineage) using Biopython. Requires network access and an NCBI-registered email.

<h1>Output</h1>

Fast-Plast produces a number of files that allow the user to trace the steps of the pipeline. From the directory where Fast-Plast is called, three files and a new directory will be produced.  The directory will be named by the --name option. The three files include:

<b>name_Fast-Plast_Progress.log</b><br>
Gives time and results for each step in the pipeline. Information regarding paramters chosen based on reads (such as kmer size) and chloroplast gene content will be found here.

<b>name_result_out.log</b><br>
Contains the STDOUT from all programs.

<b>name__results_error.log</b><br>
Contains the STDERR from all programs.

<h2>Directory Hierarchy</h2>
<b>name_Plastome_Summary.txt</b><br>
Provides information on the number of reads, reads mapped, assembly size, chloroplast region size, and average coverage of each region.

<h3>1_Trimmed_Reads</h3>
For paired-end data, three trimmed read files will be made. Files ending in *trimmed_P1.fq and *trimmed_P2.fq are still paired-end.  The files ending in *trimmed_UP.fq is single-end. If only single end files are used, then only the *trimmed_UP.fq file will be found. Per-library fastp reports (JSON/HTML/log) are also written here.

<h3>2_Bowtie_Mapping</h3>
Fast-Plast created bowtie index files will be found in this directory. Reads that mapped to the bowtie index are in the files map_pair_hits.1.fq, map_pair_hits.2.fq, and map_hits.fq for paired-end and single-end respectively. The paired files hold the concordantly mapped pairs and, after them, the rescued pairs: pairs with one mate mapped and the other not, and pairs with both mates mapped but not concordantly (taken from name.sam). A mate that does not map lies in sequence the reference lacks, so without these pairs the assembly breaks wherever the sample differs from the reference by more than a read length, however deep the library is; `--no_rescue` leaves them out.

<h3>3_Spades_Assembly</h3>
The directory "spades_iter1" will contain the SPAdes assembly and standard SPAdes output files.

<h3>4_Afin_Assembly</h3>
The file "filtered_spades_contigs.fsa" contains contigs from the SPAdes assemblies that fall within the range of minus one standard deviation of the weigthed mean coverage to plus 2.5 standard deviations.

Output from afin is the files *_afin_iter0.fa, *_afin_iter1.fa, *_afin_iter2.fa, and *_afin.log.  The log file demonstrates the steps afin took in the extension and assembly process.

Chloroplast_gene_composition_of_afin_contigs_nested_removed.txt contains information regarding the chloroplast gene content of the each contig found *_afin_iter2.fa.

If only single end data were used and more than one contig is found, Fast-Plast will quit here. The final output will be available in Final_Assembly.

<h4>Scaffolding</h4>
After each afin run, Fast-Plast places the afin contigs on the reference plastome (the `--scaffold_reference` if given, otherwise the best BLAST match among the bundled plastomes) and checks for strand switches within a contig. afin extends through repeats by following the branch with the most reads; where a short repeat also occurs at the IR boundary that is the double-coverage IR branch, and the contig downstream of the join comes out inverted. A flagged contig is reported in the progress log, the summary file and `4_Afin_Assembly/<contigs>.strand_check.txt`; the run continues, but the assembly should be checked before use. The IR (which maps to both strands by definition) and an SSC in the opposite orientation to the reference (a normal isomer) are recognised and not flagged.

If more than one contig is found in the afin assembly and paired-end reads were used, RagTag is invoked to order and orient the contigs against a reference plastome, and afin then re-extends the ordered scaffold to close the joins. These results are found in the `Scaffolding/` subdirectory, including the chosen reference (`scaffold_reference.fsa`) and the RagTag output (`ragtag_out/`). By default the reference is selected automatically as the best BLAST match among the bundled plastomes; a specific reference can be supplied with `--scaffold_reference` (see Usage). If more than one contig/scaffold remains in the final output, this is the last step of the pipeline and results are found in Final_Assembly.

<h3>5_Plastome_Finishing</h3>
If a single contig was found through either contig assembly or scaffolding, this directory will be created to contain files associated with identification of the large single copy, small single copy, and inverted repeats. If these are not present, this will be the last step of the pipeline and results of the single (unorientated) contig from the assembly steps will be found in Final_Assembly.

<h4>Plastomes without an inverted repeat</h4>
Plastomes of clovers and the other IR-lacking legumes (*Trifolium*, *Medicago*, *Pisum*, *Cicer*), of conifers and of a few other lineages have no inverted repeat, so there is no LSC, IR and SSC to find. `--no_ir` finishes them with `bin/irless_closure.pl` as one circle that starts at the first base of the trnH-GUG upstream of psbA (the start of the LSC in plastomes that have an IR).

With `--no_ir` the plastome is first built from the SPAdes contigs alone, before afin is run. Clover plastomes hold dispersed repeats of 0.5-3 kb, longer than a read pair: SPAdes returns each repeat once, as its own contig, and afin cannot leave one (two ways out, equally covered), so the afin and RagTag steps tend to give redundant or unordered contigs. The SPAdes contigs overlap each other by k bases and form a small graph. The single-copy contigs are fixed in place and joined through the repeats between them, and every circle that passes through each single-copy contig once is found. A repeat present twice allows more than one (the stretch between two inverted copies can lie either way round); the one that follows the reference (`--scaffold_reference`) is used, and the note says when none does. If the SPAdes graph has dead ends (in clovers, a tandem array of ~110 bp units that SPAdes does not cross), the contigs give a line; afin extends its two ends and the circle is closed where they overlap. Only if this does not give a circle are afin and scaffolding run as usual, and the single contig they give is closed the same way: its ends overlap, or a walk through the SPAdes contigs joins them, and N gaps left by scaffolding are filled by such walks.

The note in the progress log, the summary file and `<name>_irless_closure.txt` says how the circle was built or closed, which arrangement was chosen, which tRNA it starts at and the longest inverted repeat it holds. There is no `*_CP_pieces.fsa`, and the coverage summary gives one average for the whole plastome. A join inside a tandem repeat is reported as such: the number of repeat units there cannot be settled with short reads.

Without `--no_ir` the closure of the single afin contig is tried only as a last fallback, after no IR has been found and the single-IR-copy rebuild has not applied, and a circle holding an inverted repeat longer than 5 kb is refused. Use a reference of the same species for `--user_bowtie` and `--scaffold_reference` where one exists: clover plastomes are rearranged between species.

<h3>Final_Assembly</h3>
The final assembly will be found in this directory. If the pipeline was able to fully assemble and orientate the plastome, the files *_CP_pieces.fsa (plastome split into LSC, SSC, and IR), *_FULLCP.fsa (final assembly), and Chloroplast_gene_composition_of_final_contigs.txt (all chloroplast genes found in final assembly) will be present. The file Chloroplast_gene_composition_of_final_contigs.txt will always be made for the final assembly regardless of where Fast-Plast stops.

<h3>Coverage_Analysis</h3>
The coverage analysis option should also be used to ensure accurate assembly of the plastome. Multiple files associated with the coverage estimation process will be present in this directory. The three most important files are:

<b>name.coverage_25kmer.txt</b><br>
Contains 25-mer sequence, start position, and coverage across final assembly.

<b>name_coverage.pdf</b><br>
Graphical representation of name.coverage_25kmer.txt. Red circles indicate a coverage of 0 and potential assembly issue.

<b>name_problem_regions_plastid_assembly.txt</b><br>
Identified stretches of the assembly greater than 25 base pairs that have a coverage of 0. If this file is empty, the assembly is accepted.

Other files include the mapped reads from the Bowtie2 run (map_hits*) and those associated with Bowtie2 and Jellyfish.

<h3>4.5_Reassemble_Low_Coverage</h3>
If regions of low coverage are identified after the Coverage Analysis, then these regions are removed, the contig broken into pieces, and reassembled from the afin step. All of the reassembly steps (Afin Assembly and Plastome Finishing) will be conducted in this directory.

<h3>Final_Assembly_Fixed_Low_Coverage</h3>
The final reassembled plastome, chloroplast regions, and chloroplast gene recovery will be in this directory.

<h3>Coverage_Analysis_Reassembly</h3>
Coverage analysis and results of the reassembled plastome will be in this directory.

<h1>Usage</h1>

<h3>General Syntax</h3>

<code>fast-plast.pl [-1 <paired_end_file1> -2 <paired_end_file2> || --single <single_end_file>] -name <sample_name> [options]</code>


<h3>Example with Paired-End Data</h3>

	perl fast-plast.pl -1 sample_R1_001.fastq.gz -2 sample_R2_001.fastq.gz --name Urochloa_fusca-37 --bowtie_index Poales --coverage_analysis --clean light

In this example, one pair-end library is being used for assembly. The default adapters (NEB) are used for trimming, Poales species are used for the Bowtie2 index, the coverage analysis is invoked, and a light cleaning is done after completition.

<h3>Example with Single End Data</h3>

	perl fast-plast.pl --single sample_R1_001.fastq.gz --name Chionachne_koenigii-TK057 --adapters TruSeq --bowtie_index All --coverage_analysis

In this example, one single end library is being used for assembly. The TruSeq adapters are used for trimming, a representative from each order is used for the Bowtie2 index, the coverage analysis is invoked, and no cleaning is done.

<h3>Example with Mixed Libraries</h3>

	perl fast-plast.pl -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz --single sample_SE_R1_001.fastq --name Monocymbium_ceresiiforme-TK203 --user_bowtie /path/to/androplast --coverage_analysis --clean deep

In this example, one single end library and one paired-end library are being used for assembly. The default adapters (NEB) are used for trimming, a user-defined Bowtie2 index (base name given) is used for the Bowtie2 index, the coverage analysis is invoked, and a deep cleaning is done after completion.

<h3>Example with Coverage Analysis Only</h3>

    perl fast-plast.pl -1 sample_R1_001.fastq.gz -2 sample_R2_001.fastq.gz --name Schizachyrium_scoparium-TK686R --only_coverage /path/to/Schizachyrium_scoparium-TK686R_FULLCP.fsa --min_coverage 2 &

In this example, a paired end library is being used.  The --only_coverage option is used with the path to the fasta file of the chloroplast genome provided. A minimum coverage of 2 is used.



Definitions:

		-1 <filenames>		File with forward paired-end reads. Multiple files can be designated with a comma-delimited list.
					Read files should be in matching order with other paired end files.
		-2 <filenames>		File with reverse paired-end reads. Multiple files can be designated with a comma-delimited list.
					Read files should be in matching order with other paired end files.
		--single <filenames>	File with unpaired reads. Multiple files can be designated with a comma-delimited list.

		**PAIRED END AND SINGLE END FILES CAN BE PROVIDED SIMULTANEOUSLY.**

		-n <sample_name>	Name for current assembly. We suggest a species name/accession combination as Fast-Plast will use 
					this name as the FASTA ID in the final assembly. [Default = Fast-Plast]

		Advanced options:

		--min_length_trim	Acceptable minimum length for reads after trimming for adapters and quality. [Default = 140 for reads of 150 bp or longer; otherwise 90% of the sampled read length]
		--subsample		Number of reads to subsample. Reads will be evenly pulled from all files. 
		--target_depth		Cap on plastid depth. The first 500,000 records of each file are trimmed and mapped to estimate the plastid fraction;
					if the whole library would exceed this depth, only as many reads as reach it are used (taken from the head of each file).
					Skipped when --subsample is given. 0 disables. [Default = 300]
		--threads		Number of threads used by Fast-Plast.  [Default = 4]
		--min_coverage		Lowest acceptable coverage for 25-mer sliding window during coverage analysis. [Default = 0.15 * mean window coverage, capped at 100. Runs of low windows whose sequence is >= 85% AT (or GC) or contains a homopolymer of 10+ bases are reported as low-complexity coverage dropouts, not problems.]
  		--min_filter_spades	Minimum coverage allowed for SPAdes contig to be passed to afin. Only recommended to change if default is not working. [Default is one standard deviation of weigthed average length of contigs.]
		--spades_only_assembler	Run SPAdes without read error correction (the behaviour before 1.3.1). Error correction is on by default; it is cheap on the
					mapped read subset and closes breaks caused by indel errors in homopolymer runs.
		--adapters		[NEB|Nextera|TruSeq] Adapters used in making the sequencing library. NEB, Nextera, and TruSeq options 
					available. Also accepts the path to a user created FASTA file of adapters. [Default = NEB]
		--bowtie_index		Taxon used to pick references for the bowtie2 index. If the taxon is in the database, all matching samples are used. 
					If it is not present, or the terms "all" or "GenBank" are given, one exemplar from each available order is used. 
					Multiple taxa may be given as a comma-separated list. Accepted levels: genus, species epithet, tribe (if applicable), 
					subfamily (if applicable), family, and order. [default="All"]
		--user_bowtie		User supplied bowtie2 indices. If this option is used, bowtie_index is ignored.
		--scaffold_reference	Path to a reference plastome (FASTA) to use for RagTag scaffolding, overriding automatic reference selection. 
					Useful when a close relative is known. May also be set with the FP_REFERENCE environment variable.
		--coverage_analysis 	Flag to run the coverage analysis of a final chloroplast assembly. [Recommended]
		--skip          	Flag to skip trimming. Must include option "trim". [--skip trim]
		--only_coverage         Option allows user to run coverage analysis directly on a provided chloroplast genome. [requires: 
					read files, chloroplast genome sequence]
		--clean 		[light|deep] The "light" option will remove all bowtie indices, BLAST databases, SAM files, 
					Jellyfish dumps, and Jellyfish kmer files. The "deep" option will remove all directories except for the 
					Final Assembly and Coverage Analysis directories. All files in the "light" option will also be removed. 
					Clean will only be invoked if a fully successful assembly is made. 
		--no_rescue		Keep only concordantly mapped read pairs. By default pairs with one mate mapped, or mapped but not 
					concordantly, are also used, which lets the assembly cross sequence the reference lacks.
		--min_region_length	Minimum length of the LSC, IR and SSC when the plastome is split into regions. [default = 10000; if no 
					split is found, 5000 and 2500 are tried unless this option is set]
		--min_gene_recovery	Percent of the angiosperm chloroplast gene set that must be found before the plastome is oriented. 
					Lower it for reduced plastomes (parasitic or mycoheterotrophic plants). [default = 75]
		--no_ir			The plastome has no inverted repeat (clovers and other IR-lacking legumes, conifers). The plastome is built 
					from the SPAdes contigs as one circle that starts at the trnH-GUG upstream of psbA; afin and scaffolding run 
					only if that fails. Without this flag a single contig with no IR is closed into such a circle as a last fallback.
		--posgenes		User defined genes for identification of single copy/IR regions and orientation. Useful when major 
					rearrangments are present in user plastomes. This is a fairly advanced option; please contact if you are interested
					in using it.


<h1 id="changelog">Changelog</h1>

* Unreleased <br>
    --Plastomes without an inverted repeat: new `--no_ir` and `bin/irless_closure.pl`. The plastome is built from the SPAdes contigs (single-copy contigs joined through the repeats between them, in the order the reference gives; afin extends the ends where the SPAdes graph has dead ends) and started at the trnH-GUG upstream of psbA. If that fails, the single afin contig is closed into a circle instead (its ends overlap, or a walk through the SPAdes contigs joins them; N gaps are filled the same way). Without `--no_ir` this closure is a last fallback when no IR is found, and a circle with an inverted repeat over 5 kb is refused. <br>
    --The coverage summary no longer divides by zero when there is no `*_CP_pieces.fsa`. <br>
    --Read recruitment keeps pairs that bowtie2 does not report as concordant but that have a mate on the reference: one mate mapped and the other not, or both mapped but not concordantly. Only concordant pairs were kept before, so coverage fell to zero within a read length of any sequence the reference lacks and the assembly broke there at any depth. `--no_rescue` restores the old behaviour. <br>
    --Single-IR-copy rebuild (`bin/coverage_ir_expand.pl`): the IR is placed from the contig's own ends when they run on into the other IR copy, and from the coverage step only otherwise; the coverage step misplaced the IR when part of it was covered at single-copy depth. The junction-read requirement now follows the depth of the single-copy sequence beside the junction when that is below the contig median. <br>
    --Orientation: when no LSC/IR/SSC split is found with the default `--min_region_length` of 10000, 5000 and 2500 are tried (unless the option was set), so a plastome with a small single-copy region under 10 kb is oriented. A split whose IR region is two copies of a short inverted repeat with single-copy sequence between them is now refused; on clover contigs such a split passed the structure test and only the gene-recovery threshold stopped it. New `--min_gene_recovery` (default 75, the value that was fixed before) for reduced plastomes; when a split is refused for its gene content the log and summary now say so and name the option. <br>
    --Tested on three *Phoradendron leucarpum* libraries (Viscaceae; 129.8 kb, SSC 9.9 kb, about 60% of the angiosperm gene set) with only *Viscum*, *Korthalsella* and other Santalales plastomes as the reference: 1.3.6 left two gaps and no oriented plastome in each; all three now finish in one run with `--min_gene_recovery 50`, and 14 further libraries of the same sequencing run finish with one of those plastomes added to the reference (17 of 17, 129.7-129.8 kb, no gaps, coverage check clean). <br>

* 20-November-2026 Fast-Plast v.1.3.6 <br>
    --Fixes a v1.3.5 regression: the single-IR-copy rebuild ran on every one-contig assembly, including contigs the normal orientation step already finishes, and on some it left part of the IR in a single-copy region (plastomes ~2.4 kb short with a ~24.2 kb IR; 6 of 48 Hosta/Agavoideae libraries). Use v1.3.6, not v1.3.5. <br>
    --The rebuild (`bin/coverage_ir_expand.pl`) is now a fallback: it runs only when orientation fails, and orientation is then retried. <br>
    --Contig-end overhangs into the other IR copy are found in 100 bp chunks that tolerate one mismatching chunk (an exact prefix match stopped at the first SNP or afin error and left IR sequence at the contig end). <br>
    --The rebuild is refused when either single-copy region starts or ends at >= 1.5x single-copy k-mer depth (IR left in a single-copy region). <br>
    --Tested on 14 libraries: the 6 affected by v1.3.5 are identical to their v1.3.4 assemblies; of 7 v1.3.4 orientation failures, 5 finish (3 identical to earlier assemblies, 2 within 1 bp), 2 still fail (a junction with almost no read coverage; a plastome with a 33 kb IR and 9 kb SSC). <br>
* 20-November-2026 Fast-Plast v.1.3.5 <br>
    --One contig with a single IR copy: afin can return a whole plastome as one contig that passes through the IR once (LSC-IR-SSC; the two IR copies collapse in the assembly graph). It has no inverted repeat, so orientation failed. New `bin/coverage_ir_expand.pl` finds the IR as the stretch at about twice the single-copy k-mer coverage, removes contig-end overhangs into the other IR copy, places the IR ends with reads spanning the two missing junctions (trimming up to 300 bp of an unreliable contig tip), and writes SC1 + IR + SC2 + revcomp(IR) for the usual orientation step. It refuses (nothing changes) when the contig already holds both IR copies, the high-coverage stretch is not IR-sized, or junction support is below 20% of the single-copy k-mer depth. Applied before plastome finishing and after the low-coverage reassembly. <br>
    --Tested on 12 Hosta/Agavoideae libraries: every one-contig single-IR-copy assembly (Hos001, 006, 007, 009, 016, Bowiea; Hos005 when the junction is covered) became a complete plastome, identical to the earlier assembly where one existed (Hos006 rotated by 78 bp; Hos005 differs by 1 bp in a 4x-coverage stretch). <br>
* 18-November-2026 Fast-Plast v.1.3.4 <br>
    --Collapsed IR: a single afin contig holding a complete plastome with one IR copy (e.g. ~120 kb in grasses, ~131 kb in Hosta) is now split into LSC/IR/SSC. `sequence_based_ir_id.pl` merges adjacent regions of the same type after dropping regions under 300 bp (a short inverted repeat between the IR and LSC had split the IR interior), and removes only the exact short region. <br>
    --SPAdes contig filter keeps contigs at 0.25x-5x of the length-weighted median coverage; the mean-1SD to mean+2.5SD window discarded real IR (high coverage) and single-copy (low coverage) contigs. <br>
    --Scaffolding: a stale `.fai` and the previous RagTag output are cleared before each round (RagTag otherwise wrote an empty scaffold file); when one contig spans the reference origin RagTag is rerun on a rotated reference; contigs that overlap on the reference are spliced (`bin/ragtag_tiling_plan.pl` + `extras/windowed_assembly/tile_scaffold.pl`) when that leaves fewer N runs than the RagTag gap-joined scaffold. <br>
    --New `bin/strand_switch_check.pl`: a segment inverted between the two copies of the short LSC/IR inverted repeat (an afin misjoin) is turned round in place, or the contig is cut and re-scaffolded. <br>
    --K-mer choice: when no k reaches 50x expected k-mer coverage, the floor drops to 20x instead of reverting to the read-length table (a 56x library now gets 55,77,95 rather than 55,87,121). <br>
    --Strand check: an SSC in the opposite orientation to the reference is reported as the normal isomer; the IR copies are taken from the reference itself, so a BLAST hit spanning SSC+IR is no longer flagged as a misjoin. <br>
    --A single-IR-copy contig no longer crashes the IR split (empty split file) or the low-coverage repair (no oriented plastome); the finished plastome is kept and the log says the repair failed. <br>
    --Tiling: contigs RagTag leaves unplaced because they align to both IR copies now fill the gap left at one IR copy (an IR-sized N run before). <br>
    --Developed on 269 Johnsongrass libraries; release tested on 9 Hosta/Agavoideae libraries: 7 complete; the other 2 are mixed libraries (two plastomes, ~360 variable sites) and finish full length with N left at two length-variable repeats. <br>
* 27-September-2026 Fast-Plast v.1.3.3 <br>
    --Coverage analysis: the low-coverage threshold (0.15 x mean) is capped at 100x, and low-coverage runs in extremely AT-rich or homopolymer sequence are reported as low-complexity dropouts (`<name>_low_complexity_dropouts.txt`) instead of problem regions. A 5,900x library had flagged seven AT-microsatellite dips at up to 456x as problems. <br>
    --`--bowtie_index` accepts a two-word species name (`"Sorghum bicolor"` or `Sorghum_bicolor`): all accessions of that species build the index and the first becomes the scaffolding and strand-check reference, skipping the database-wide reference search. <br>
    --The afin extension length is passed as an integer. <br>
    --Depth cap: a pilot of the first 500,000 records per file is trimmed and mapped before the full trimming step, the plastid fraction is extrapolated to the whole library, and if all reads would exceed `--target_depth` (default 300x) only as many as reach it are used. Deep libraries run several times faster and avoid coverage artifacts; shallow ones are untouched. The bowtie2 index is now built before trimming. <br>

* 24-September-2026 Fast-Plast v.1.3.2 <br>
    --SPAdes k-mers are chosen from expected k-mer coverage over the mapped reads: the top k is the largest odd k up to 127 that keeps at least 50x expected k-mer coverage (each read of length L contributes L-k+1 k-mers over a nominal 150 kb plastome), on a 55,77,99,127 ladder. Pogonachne racemosa (237x, reads mostly trimmed to 100-120 bp) gets 55,77,99; Dichanthium parajpyeanum (1109x, clean 151 bp reads) gets 55,77,99,127, with which SPAdes leaves 3 large contigs instead of 13. The length-based choice below is the fallback when too few reads map. <br>
    --SPAdes k-mers are now chosen after trimming, from the 25th percentile of trimmed read lengths, instead of from the longest raw read. A 151 bp library whose reads mostly trim to 100-120 bp now gets 55,69,87 rather than 55,87,121; a library that trims cleanly is unchanged. The sampled length distribution is written to the progress log. <br>
    --afin: extension now stops at a branch (a position where a second base is supported by at least 25% of the reads, `-a/--max_ambiguity`), and every contig fusion must be supported by reads extending unambiguously across the junction from at least one side. On Pogonachne racemosa this prevents a fusion through a 476 bp repeat that inverted 25 kb of the LSC. Also fixed: an early stop permanently shortened later extensions of the same contig, and the afin makefile did not rebuild objects when a header changed. <br>
    --After every afin run, the contigs are placed on the reference plastome and any contig whose segments map to both strands is flagged in the log, the summary and `<contigs>.strand_check.txt`. afin can fuse through a short repeat and invert everything downstream; the IR and the SSC orientation isomer are recognised and not flagged. <br>

* 24-September-2026 Fast-Plast v.1.3.1 <br>
    --`--version` and `--help` no longer require the external tools to be installed; dependencies are resolved after option parsing. <br>
    --SPAdes read error correction is now on by default (Fast-Plast previously passed `--only-assembler`); it closes contig breaks at homopolymer runs. `--spades_only_assembler` restores the old behaviour. <br>
    --Read length is now sampled from decompressed reads; gzipped input previously produced wrong SPAdes k-mer and afin extension settings. <br>
    --`--min_length_trim` defaults to 90% of the read length for reads shorter than 150 bp (a flat 140 discarded every read from 75/100 bp libraries). <br>
    --`--subsample` no longer invents a single-end library for paired-end runs. <br>
    --`--min_filter_spades` is honored (it was silently ignored), and SPAdes contigs with identical coverage values are no longer collapsed. <br>
    --`--posgenes` parses and its gene set is actually used for orientation and gene-recovery checks. <br>
    --`--bowtie_index` matches whole taxon names (so `Poa` no longer pulls every Poaceae), and a taxon with no matches falls back to one representative per order as documented. <br>
    --`--clean deep` removes the intermediate directories (it used `rmdir`, which cannot remove non-empty directories). <br>
    --`--threads` is passed to afin. <br>
    --Every external tool is checked for a non-zero exit status and the run stops at the failing step; `--only_coverage` and coverage-problem runs exit 0 instead of 255. <br>
    --Low-coverage reassembly branch fixed (jellyfish was given a bogus path) and a low-coverage run reaching the end of the genome is now reported. <br>
    --SPAdes is launched by its own shebang rather than `python`; jellyfish is only required when a coverage analysis is requested; RagTag is resolved at startup (`FP_RAGTAG`). <br>
    --Missing reference database is reported at startup with the fetch command. <br>
    --Adapter keyword matching anchored (a path containing "neb" is no longer replaced with the bundled NEB file). <br>
    --IR identification (`sequence_based_ir_id.pl`) uses a k-mer set lookup: ~0.1 s instead of ~1 min per call, identical output. <br>
    --BLAST database of the reference plastomes is built once beside the database and reused across runs. <br>
    --Progress log is flushed as it is written, so `tail -f` works. <br>

* 2026 Fast-Plast v.1.3.0 <br>
    --Read trimming switched from Trimmomatic to fastp; `--min_length_trim` now sets fastp's minimum length. <br>
    --Gzipped reads streamed through pigz (fallback gzip); multi-member gzip handled correctly. <br>
    --Scaffolding switched from SSPACE to RagTag (reference-guided ordering/orienting), followed by afin re-extension to close joins. SSPACE and Bowtie1 dependencies removed. <br>
    --Added `--scaffold_reference` (and `FP_REFERENCE`) to supply a scaffolding reference directly. <br>
    --External tools are now resolved from `PATH` at runtime, with optional `FP_*` environment overrides, in place of paths baked in at install. Conda/bioconda installation supported (`environment.yml`). <br>
    --Reference plastome database moved to Zenodo and fetched with `bin/fetch_plastome_db.sh`. Database headers are now bare accessions with taxonomy in a companion metadata table (`GenBank_Plastomes.metadata.tsv`); `--bowtie_index` selection reads taxonomy from this table (with legacy header fallback). Maintainer tools `normalize_plastome_db.pl` and `repair_taxonomy.py` added. <br>

* 14-June_2022 Fast-Plast v.1.2.9 <br>
    --Minimum length of trim reads option added to pass to Trimmomatic.
   <br>
    --Afin reduced to one iteration. Afin now uses mapped reads to complete plastome instead of all reads.
   <br>
	
* 28-June_2018 Fast-Plast v.1.2.8 <br>
    --Output directory of BLAST database for gene identification changed to user working directory.
    <br>

* 07-Jan_2018 Fast-Plast v.1.2.7 <br>
    --added capacity for multiple taxa to be used for bowtie_index. These should be a comma separated list. Any of the following taxonomic levels is accepted for bowtie_index: genus, species epithet, tribe (if applicable), subfamily (if applicable), family, and order.
    <br>

* 01-June_2017  Fast-Plast v.1.2.6 <br>
    --skip parameter added. Allows users to skip the trimming step when "trim" option is include. Syntax: --skip trim
    <br>

* 21-May-2017 Fast-Plast v.1.2.5 <br>
    --only_coverage option added.  Allows users to provide a chloroplast genome and reads to run the coverage analysis portion of Fast-Plast.
    <br>
    --Coverage used by Fast-Plast is printed to log and summary files.

* 24-April-2017 Fast-Plast v.1.2.4 <br>
    --N's allowed in coverage and IR/SC identification from scaffolding. 
    <br>
    --Faster runs of afin after initial coverage analysis. 
    <br>
    --Minimum coverage for coverage analysis no longer defaulted as 0.  Now estimated as 0.25 of average coverage across plastome.
    <br>
    --General bug fixes accuracy.

* 31-March-2017 Fast-Plast v.1.2.3 <br>
	--Subsampling option added to allow for faster completion.

* 16-March-2017 Fast-Plast v.1.2.2 <br>
	--Nextera and TruSeq adapter options added from Trimmomatic adapter set.
	<br>
	--Cleaning option added to remove large files.
	<br>
	--More genes added to angiosperm chloroplast gene list.

* 10-March-2017 Fast-Plast v.1.2.0<br>
	--Added orignal code to identify low coverage areas, split assembly, and reassemble. This portion of the pipeline is still in alpha.<br>
	--Summary gives information on numbers of trimmed reads, reads mapped, size of plastome and its regions, and average coverage of regions.

* 07-March-2017	First Release Fast-Plast v.1.1.0




<h1>References</h1>

* Bankevich, A., S. Nurk, D. Antipov, A. A. Gurevich, M. Dvorkin, A. S. Kulikov, V. M. Lesin, S. I. Niklenko, S. Pham, A. D. Prjibelski, A. V. Pyshkin, A. V. Sirotkin, N. Vyahhi, G. Tesler, M.A. Alexkseyev, and P. A. Pevzner. 2012. SPAdes: a new genome assembly algorithm and its applications to single-cell sequencing. <i>J. Comp. Biol.</i>, 19(5):455-477.
* Chen, S., Y. Zhou, Y. Chen, and J. Gu. 2018. fastp: an ultra-fast all-in-one FASTQ preprocessor. <i>Bioinformatics</i>, 34(17):i884-i890.
* Langmead, B. and S. Salzberg. 2012. Fast gapped-read alignment with Bowtie 2. <i>Nature Methods</i>, 9:357-359.
* Marçais, G. and C. Kingsford. 2011. A fast, lock-free approach for efficient parallel counting of occurrences of k-mers. <i>Bioinformatics</i>, 27:764-770.
* Alonge, M., L. Lebeigle, M. Kirsche, K. Jenike, S. Ou, S. Aganezov, X. Wang, Z. Lippman, M. Schatz, and S. Soyk. 2022. Automated assembly scaffolding using RagTag elevates a new tomato system for high-throughput genome editing. <i>Genome Biology</i>, 23:258.
* Li, H. 2018. Minimap2: pairwise alignment for nucleotide sequences. <i>Bioinformatics</i>, 34(18):3094-3100.
