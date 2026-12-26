<!-- Generated from manuscript.src.md by docs/paper/number_refs.py; edit the source. -->
# Partitioned PGGB pangenome graphs, paralog collapse and path-walk variant calling in segmental duplications

Nhat Quang Tran, Dang Khoi Vu, Michael Olufemi, Alexander W. Lehr, Ali Rizvi

[MISSING: affiliations, corresponding author and e-mail; authors to supply]

Draft for submission as a Research article (target journal: Genome Biology, pending the authors' decision). Revised 2026-12-13 from the draft of 2026-11-28. Every number in this text is produced by the ledger scripts in `docs/paper/ledger/` from result files committed to the code repository; `docs/paper/paper-ledger.md` maps each number to its file. Citation numbers are assigned by `docs/paper/number_refs.py` against `docs/paper/references-verified.md`.

## Abstract

**Background.** PGGB pangenome graphs grow costly with cohort size and region length. Building a region in chunks and joining the chunk graphs is a common workaround, and HPRC release 2 laced its PGGB graph from partitions, but in the sources we searched we found no measurement of what partitioning changes. Segmental duplications (SDs), where paralogous copies can be merged, are where it matters most.

**Results.** With HPRC release 2 assemblies we built monolithic and partitioned graphs of four regions and a 31 Mb chromosome arm and scored them against assembly-derived and GIAB truth sets. Outside SDs, zero-overlap chunks matched the monolithic graph within PGGB's own run-to-run variation, hotspot cuts gave no detectable advantage over random cuts, and peak memory fell from 12.1 GB to 0.97 GB per job at similar CPU time. Inside SDs, monolithic graphs merged paralogs and their `vg deconstruct` calls scored below chunked graphs (in-SD F1 0.869 against 0.947 at 22q11.2). Calling each haplotype along its own graph path scored 0.942 on the monolithic graph, and on HPRC's released graph it recovered most 22q11.2 SD variants missing from the released calls. In a pre-registered test on 11 held-out people, PanGenie panels from path-walk calls genotyped 22q11.2 SDs better than deconstruct-derived panels from the same graph in all 11 (median F1 gain 0.060), at a cost of 0.004-0.022 F1 outside SDs. An earlier pre-registered test had failed, most likely from a coverage-estimation fault.

**Conclusions.** Partition PGGB builds to save memory, and call variants inside SDs along haplotype paths.

**Keywords:** pangenome graph; PGGB; segmental duplication; paralog; variant calling; genotyping; PanGenie; pre-registration

## Background

A pangenome graph represents many haplotypes of a region as one structure in which each haplotype is a path through shared and divergent sequence. PGGB builds such graphs without a reference backbone [1]. It aligns every haplotype against every other with wfmash [2], induces a graph from the transitive closure of aligned bases with seqwish [3], and smooths the result with smoothxg [4], followed by normalisation and graph statistics [5]. The all-to-all step grows with the square of the number of haplotypes, and graph induction and smoothing run over the full input. Human cohorts now press on both limits: HPRC release 1 assembled 47 individuals [6], and release 2 reports 460 haplotypes [7].

Graph resources therefore partition the genome. Minigraph-Cactus graphs are built per chromosome [8], and Progressive Cactus divides multiple-genome alignment along a guide tree [9]. nf-core/pangenome spreads wfmash alignment across a cluster but induces a single graph from the combined alignments [10]. impg partitions a cohort into homologous windows, builds one graph per window and laces the graphs back together [11]. HPRC release 2 ran PGGB on impg's pairwise alignments, and its released PGGB VCF is a laced product [7]. The impg documentation states that it makes no accuracy comparison against a whole-graph build, notes that partitioning does not cap the memory of the laced graph, and asks users to measure on their own data [11]. In our reading of the release 2 preprint's main text and methods (supplementary notes not read), its variant benchmark covers the Minigraph-Cactus graph and does not evaluate the partitioned PGGB graph [7]. A search of PubMed, bioRxiv and the web in November and December 2026 (Additional file 1) found no measurement of how partitioned PGGB graphs differ from monolithic builds; this is a statement about the sources searched, and the impg authors' own manuscript, which we could not find, may contain one.

Partitioning raises three questions. The first is whether the joins between chunk graphs leave artefacts. The second is whether the position of the cuts matters; population genetics suggests cutting at recombination hotspots, where haplotype blocks end. The third concerns segmental duplications (SDs). Segmental duplications (SDs) are stretches of 1 kb or more copied elsewhere in the genome at high identity [MISSING: citation for the SD definition]. Paralogous copies can lie hundreds of kilobases apart, carry high SNV density and exchange sequence by interlocus gene conversion [12,13], and the duplication-rich regions 17q21.31 and 22q11.2 carry common structural haplotypes and recurrent rearrangements [14,15,16,17,18]. A graph builder can merge paralogous copies into one node sequence. A cut can place the copies in different chunks, which may keep them apart, or split a haplotype's copy from the reference copy it should align to.

We answer these questions with controlled comparisons on real assemblies, and then follow the SD result to its source. Every chunked graph is compared with a monolithic graph built from the same input with the same parameters, and both are scored against truth sets: dipcall-style calls from HPRC's assembly-to-reference alignments [19,20] and, for HG002 and NA12878, the GIAB benchmarks [21,22]. We find that partitioning is safe outside SDs and saves memory, that monolithic graphs merge paralogs, and that for haplotypes in the graph most of the accuracy difference we measured arose in the step that turns the graph into a VCF. A caller that walks each haplotype's own path recovers most of it, on our graphs and on HPRC's released graph, and its calls make better genotyping panels for people outside the graph in a pre-registered test. We also report three approaches that did not help, two problems in the PGGB toolchain that affect any user, and the size of PGGB's run-to-run variation.

## Results

### Study design

We built graphs of four GRCh38 regions from HPRC release 2 assemblies (Table 1): 1 Mb of chr21 (chr21:20-21 Mb), 10 Mb of chr21 (20-30 Mb), the 31 Mb chr21 long arm (15-46 Mb), and two SD-rich regions, 17q21.31 (chr17:45.4-46.6 Mb) and 22q11.2 (chr22:18.6-21.5 Mb, LCR22A-D). Each haplotype's slice of a region was cut out of its assembly through its alignment to GRCh38, and each cut was projected onto every haplotype through a colinear chain, so that adjacent chunks meet exactly on every haplotype (Methods). We compare four kinds of layout: fixed windows with a 50 kb overlap (the original pipeline), fixed zero-overlap windows (`windows0` in tables), zero-overlap cuts at recombination hotspots from haploblocks.org (`hotspots`), and random zero-overlap cuts. We use "chunk" for one piece of a region built as its own graph, and "chunked" or "partitioned" for the joined result. Experiments ran in stages, each designed after the previous stage corrected or narrowed a claim; Additional file 1 lists them in order with their questions and result files. Four later tests were pre-registered: their samples, metrics and kill rules were committed to the repository before the run (Methods). One genotyping test and an alignment filter failed, the second genotyping test passed, and an excess-copy map passed its primary rule narrowly but added nothing beyond the SD annotation.

Two monolithic PGGB builds of the same input are not identical, so every comparison needs a noise floor. At four haplotypes on 1 Mb of chr21, three monolithic builds differed by up to 9 nodes and 47 bp of node sequence; at 10 to 40 haplotypes, pairs differed by 6 to 87 nodes; and at 100 haplotypes of 17q21.31 two builds differed by 205 nodes and 3.2 kb (Table 2). We therefore replicated the main comparisons and treat differences of this size as noise.

### Zero-overlap partitioning reproduces the monolithic graph outside duplications

A pilot on 1 Mb of chr21 suggested that hotspot cuts gave graphs closer to the monolithic graph than fixed windows: three overlapping fixed windows added 4,723 bp of node sequence and 14 nodes, against 14 bp and 5 nodes for three hotspot chunks. The difference came from the overlap, not from the hotspots. Fixed windows with a 50 kb overlap added 4,723 bp near the cuts in all three replicates, and the same fixed windows without overlap added 0 bp (Fig. 1a). Before testing placement we fixed a decision rule: hotspot cuts would count as better only if they beat at least 19 of 20 random zero-overlap cut sets. They beat 14 of 20 on extra node sequence, and their truvari F1 against the monolithic calls (0.9985) sat at the median of the random sets (0.9984; range 0.9960-0.9999) (Fig. 1b). The hotspot positions did coincide with hotspots in five independent recombination maps (Additional file 1), so the null result concerns their usefulness as cuts. Each random set was built once, at four haplotypes.

Seams stayed clean as haplotypes were added. With three zero-overlap chunks of 1 Mb of chr21 at 10, 20 and 40 haplotypes, the node sequence within 10 kb of a cut differed from the monolithic graph by -2 to +5 bp across two replicates, and every haplotype path spelled the same sequence as in the monolithic graph. Ten small hotspot chunks (51-271 kb) added about 100 bp near the cuts, which is the cost of many small PGGB runs rather than of the seams.

Against truth, chunking cost no accuracy outside duplications. On 1 Mb of chr21 the monolithic, windows0 and hotspot graphs all scored F1 0.981 against the assembly-derived truth calls of HG00673 and HG00733, in both replicates. On 10 Mb (one build per layout), layouts of 25, 10 and 4 chunks all scored 0.979, the same as the monolithic graph. On the 31 Mb arm with six haplotypes (one build per layout), 29 hotspot-bounded chunks of about 1 Mb and 31 fixed 1 Mb windows matched the monolithic graph at F1 0.976, and HG002 scored 0.980 on both haplotypes against GIAB's Q100 v5.0q benchmark in all three graphs; all 28 and 30 seams passed and all seven paths were identical to the monolithic graph's (Table 3).

### Partitioning saves memory at little CPU cost

Chunk size set the CPU overhead. On 10 Mb of chr21, 400 kb chunks used 1.51 times the CPU of the monolithic build, 1 Mb chunks 1.22 times and 2.5 Mb chunks 1.06 times; small PGGB runs carry a fixed cost. On 1 Mb at 40 haplotypes, three chunks used 0.98 to 1.05 times the monolithic CPU across layouts and two replicates, the longest chunk took 39 to 42% of the monolithic wall time, and peak memory was 970 MB per chunk against 2,335 and 2,359 MB for the monolithic build.

The 31 Mb arm shows the case for partitioning (Fig. 1c,d; Table 3). At six haplotypes the hotspot chunks used 1.05 times the monolithic CPU (2.88 against 2.75 CPU-hours), while the longest chunk took 3.4 min and 0.97 GB against 48.8 min and 12.1 GB for the monolithic build. At 20 and 40 haplotypes the monolithic build did not finish on a 4-vCPU, 16 GB runner (the result files do not record why), while no chunk needed more than 1.50 and 2.96 GB. Cost per Mb per haplotype was 48 to 57 CPU-seconds up to 20 haplotypes and 73 at 40.

At 100 haplotypes of 17q21.31 (E6), PGGB's sparse-mapping option `-x auto`, which keeps a fraction of the all-to-all mappings (0.457 at 101 sequences), cut CPU time to 0.48 and 0.70 of the monolithic build in two replicates but left peak memory at 0.98 and 1.00; three zero-overlap chunks cut peak memory to 0.39 and CPU time to 0.71 and 0.75 (Table 4). By a rule fixed before the runs (a change counts only if it exceeds twice the difference between two monolithic replicates, in both replicate pairs, with the same sign), `-x auto` did not change in-SD F1 under either caller; it enlarged the graph by 6.4 to 6.7%. Sparsification saved time and partitioning saved memory. This agrees with the impg documentation's caution that partitioning cannot cap the memory needed to hold a laced graph [11]: the saving we report is per build job, and the joined graph still has to fit wherever it is used.

### Inside SDs, monolithic graphs merge paralogs and chunked graphs score higher under deconstruct calling

In 17q21.31 and 22q11.2 with four haplotypes, chunked graphs carried 6.5 to 6.7% more node sequence than monolithic graphs in two replicates, and the gap grew with haplotype count, to 1.50 times at 100 haplotypes of 17q21.31. To see why, we counted for every haplotype path the bases it spells through a node it has already visited (Methods). A path can revisit a node only if the graph has merged two copies of a sequence from the same haplotype, so this share measures collapse onto paralogs and repeats. With `-p 90`, 10.5% (17q21.31) and 9.0% (22q11.2) of path sequence revisited nodes in the monolithic graphs, against 4.4% and 2.4% in windows0 graphs, in both replicates. PGGB's recommended human settings (`-p 98 -s 10000 -k 47`) reduced but did not remove the difference (one replicate: 6.4% and 7.7% against 2.6% and 2.3%). On the 31 Mb arm, where SDs are a small share of sequence, no path revisited more than 0.11% of its length at six haplotypes, or 0.53% at 40.

Against truth, chunked graphs scored higher inside SDs when variants were called with `vg deconstruct`, the standard PGGB route described in the next section. With six haplotypes (HG00673, HG00733 and HG002) at `-p 98 -s 10000 -k 47`, two replicates each, the windows0 graph of 22q11.2 reached F1 0.968 overall and 0.947 inside SDs, against 0.944 and 0.869 for the monolithic graph; in 17q21.31 (four scored haplotypes) windows0 reached 0.939 and 0.918 against 0.857 and 0.789 (Table 5; Fig. 2a). Against GIAB Q100, which covers only part of the LCR22s, HG002 scored 0.982 in both 22q11.2 graphs. At the looser `-p 90` the 22q11.2 gap was larger (0.960 against 0.903 with four haplotypes and `-a 10000`), and in 17q21.31 at `-p 90` the SV result was mixed (Additional file 1).

Two follow-up designs that steered cuts around SDs did worse. Building the chunks that share a duplication as one job (`sdgroup`) undid most of the gain: at `-p 90` in 22q11.2 its in-SD F1 was 0.760 against 0.937 for windows0 and 0.719 for the monolithic graph (scored with `-a 100000`, as in that stage), and its paths revisited 11.5% of their length, more than the monolithic graph's 9.0%. Adding a cut between two paralogous copies that windows0 had placed in one chunk (`sdsplit`) was no better than a control cut of the same offset placed in a chunk with no paralog pair: in 22q11.2 it gained 0.003 to 0.004 in-SD F1 at `-p 90`; in 17q21.31 it cut in-SD recall from 0.876 to 0.541 at `-p 98` in both replicates and added about 114 kb of node sequence, while the control cut changed nothing. Haplotype sequence is assigned to chunks by its projected reference position, and where a haplotype's copies do not line up one-to-one with GRCh38, a cut between paralogs can strand sequence in a chunk without the copy it should align to.

### Calling along haplotype paths closes most of the gap

PGGB's own pipeline calls variants with `vg deconstruct` against a reference path [1,23], then filters the VCF with `vcfbub` [24] and realigns alleles with `vcfwave` [25]. Deconstruction walks the graph's bubbles (sites where paths diverge and rejoin, called snarls in vg) and reports each haplotype's traversal of a bubble as an allele relative to the reference traversal; `vcfbub` drops or keeps nested bubbles by size. When paralogous copies are merged, the reference path itself passes through the same nodes more than once. vg deconstruct handles such sites with a context-matching step (`-c`, default context 10,000 in the pinned vg v1.71.0, active in all our runs; its `-u` option was not tested), but a haplotype's variant can still be assigned to the wrong reference copy, and hundreds of kilobases of variation can nest under one bubble.

We tested whether the errors lay in the graph or in this read-out with a caller that does not use bubbles (E1; Methods). For each haplotype it takes the path's node occurrences shared with the GRCh38 path as anchors, picks for each repeated node the reference visit that fits the haplotype's order with a heaviest colinear chain, and aligns the sequence between chained anchors to call SNVs, indels and sequence-resolved SVs. For a haplotype in the graph this resembles calling its assembly against GRCh38, as dipcall does [19], with anchors taken from the graph instead of from an alignment. That is also how the truth sets are made, so agreement with them is partly expected; the planted-variant test below and the held-out genotyping tests are the checks that do not share this circularity.

On the six-haplotype 22q11.2 monolithic graph at `-p 98` (one build), path-walk calling raised in-SD F1 from 0.868 (deconstruct) to 0.942, close to deconstruct on the chunked graph (0.946) (Fig. 2b; Table 5). The same held at HPRC's two graph settings, `-p 98 -k 311` (0.808 to 0.945, chunked 0.950) and `-p 95 -k 79` (0.812 to 0.947, chunked 0.946). At 17q21.31 the plain caller lost (0.699 against 0.789), because the GRCh38 stretches outside the chain went uncalled; an option that also calls those stretches from the haplotype's own traversal (`--refill-ends`) reached 0.976 against 0.917 for the chunked graph. We designed `--refill-ends` after seeing the 17q21.31 result, so 17q21.31 is in-sample for it. More generally, the caller was developed on these loci and on HG00673, HG00733 and HG002, so every assembly-level path-walk result in this section and the next is in-sample for caller development; only the held-out genotyping tests are not.

With 40 haplotypes (post hoc, one build per arm; E3c), deconstruct still favoured chunked graphs in all four combinations of locus and HPRC setting, by 0.05 to 0.10 in median per-haplotype in-SD F1 (Table 5b). With both graphs called by path-walk, the median paired in-SD F1 difference between chunked and monolithic graphs was -0.0020 to +0.0023, against 0.0028 between two monolithic builds at 17q21.31 (0.0079 per haplotype on average). At 100 haplotypes (E6, two replicate pairs), chunking raised in-SD F1 by 0.095 and 0.132 under deconstruct and by 0.0095 and 0.0135 under path-walk. Most of the SD advantage of chunked graphs is therefore consistent with an advantage under deconstruct calling; a residual of about 0.01 under path-walk at 100 haplotypes was not resolved from build noise. The agreement is not all success: at 17q21.31 with `-p 95`, the same 13 of 40 haplotypes scored below 0.8 by path-walk in both the monolithic and the chunked graph (next sections).

To test copy assignment without alignment-derived truth, we planted 500 paralog-specific variants (SNVs, indels and SVs) into copies of 22q11.2 SDs, rebuilt the monolithic graph and scored each caller against positions fixed before graph construction. Sites were restricted to stretches with an unambiguous alignment to one GRCh38 copy, so the test excludes the most ambiguous copies; it used one seed, one build and monolithic graphs only. Path-walk placed 490 in the right copy, 5 in the wrong copy and missed 5; deconstruct placed 428, 54 and 18. In a second planted set at 17q21.31 (E3, 40 haplotypes, `-p 95 -k 79`), path-walk placed 489 of 500 correctly in both monolithic arms, with and without the alignment filter.

### HPRC release 2's released calls miss over 40% of alignment-detectable variants in two SDs

We scored HPRC release 2's released PGGB VCF (`p98-k311`) for HG00673, HG00733 and HG002 against our assembly-derived truth at five SD-rich loci (E2; Table 6). As released, every record included, the calls scored in-SD F1 0.696 at 22q11.2, 0.644 at SMN1/SMN2, 0.822 at 17q21.31, 0.913 at 7q11.23 and 0.819 at 16p11.2. The shortfall came mostly from missed calls: in-SD recall was 0.573 at 22q11.2 and 0.546 at SMN1/SMN2 (0.505 and 0.529 after `vcfbub -l 0 -a 10000`, the filter we apply to our own graphs). Outside SDs the filtered calls scored 0.955 to 0.971 at the first three loci. At 16p11.2 the same filter dropped in-SD F1 to 0.255, the bubble trap described below. These are six haplotypes from three people (four at 17q21.31) in one scoring run, against alignment-derived truth, so we describe the released calls as omitting variants that assembly alignment detects, not as wrong.

Path-walk calling on the released graph (E1b) recovered most of what the VCF omitted at 22q11.2. We streamed the released chromosome graphs, cut out each locus with the paths of GRCh38 and the three samples, and called them as above. At 22q11.2 in-SD recall rose from 0.51 to 0.985 (F1 0.960). At 17q21.31 path-walk with `--refill-ends` reached in-SD recall 0.975. At SMN2 the first version of the caller found none of the 65 truth variants, because one haplotype carried a large inverted block that a forward-strand-only anchoring step could not see; after we fixed that step, path-walk found all 65, against 56 in the filtered released VCF. The fix was made after the diagnosis, so SMN2 is a post hoc result. 7q11.23 and 16p11.2 were not re-called.

The released graph shows the same signature as our monolithic graphs. For every node of the released graph at each locus, we placed each traversal on GRCh38 through the release's own alignment of that haplotype and counted the loci one node's traversals reach (E2b, descriptive). In SD windows 0.69 (22q11.2) and 0.64 (17q21.31) of node sequence lay on nodes placed at two or more GRCh38 loci, against 0.007 and 0.0005 outside SDs. Merged paralogs and misplaced alignments would both produce this pattern, and the measurement cannot tell them apart.

### Path-walk panels genotype 22q11.2 SDs better in held-out people

Assembly-level calling only helps people whose assemblies are in the graph. Most people are genotyped from short reads against a panel of known haplotypes, for example with PanGenie [26]. We built one monolithic 22q11.2 graph from 20 HPRC samples (40 haplotypes, `-p 98 -s 10000 -k 47`), made two PanGenie panels from it, one from deconstruct calls and one from path-walk calls, and genotyped people whose assemblies were not in the graph, from 1000 Genomes 30x reads [27], scoring against their own assembly-derived truth.

On development data with reads from the region only, the path-walk panel scored higher inside SDs for both people tested (truvari F1 0.947 against 0.914 for HG00733, 0.942 against 0.909 for HG00673, and 0.951 against 0.917 for HG00733 on a second graph). Our internal review of these results, made by an AI model prompted to act as a sceptical reviewer (Additional file 1), named three threats: reads from the region only, an index that ignored the rest of the genome, and truvari scoring that ignores genotype. We pre-registered a test that addressed all three (test 1; Methods): whole-genome reads, a genome-aware index, rtg vcfeval genotype-match F1 [28,29], ten new held-out people drawn by a seeded rule plus HG002 against GIAB Q100, and three kill rules. The claim would be dropped if the median in-SD gain was below 0.01, if the 95% bootstrap interval of the mean gain included zero, or if HG002 gained 0.005 or less.

Test 1 failed. The median gain was +0.037, but the bootstrap interval of the mean ran from -0.022 to +0.047 and HG002 lost 0.091, so two kill rules fired (Fig. 2c, grey). We dropped the claim and diagnosed the failure on the same development people without scoring anyone new. Eight of eleven people genotyped poorly even outside SDs, mostly on zygosity. PanGenie estimates read coverage from the largest peak of its histogram of graph k-mer counts, and for these eight the peak was at 1 (for three of them, on re-streamed reads). The most likely explanation, which the fix below supports but does not isolate, is that with an index covering all of chr22, reads recruited from elsewhere on the chromosome hit graph k-mers once or twice and outnumbered the region's own k-mers. An index masked with N outside the region (plus its SD partners and every panel k-mer found elsewhere in GRCh38) moved the estimate to 25-38 for all 11 development people, and outside-SD genotype concordance to 0.970-0.987. We chose this fix on development data with the in-SD gains visible, which the second pre-registration states.

We then pre-registered test 2 with that one change to the index, ten new people (two per 1000 Genomes superpopulation, drawn by the same seeded rule) and NA12878 against GIAB HG001 v4.2.1 [22] in place of HG002, which had become a development person. Test 2 passed all three rules (Fig. 2c,d; Table 7). The path-walk panel had higher in-SD genotype-match F1 in all 11 people, with a median gain of +0.060 and a 95% bootstrap interval of the mean gain of +0.038 to +0.080. NA12878 gained +0.011 against a threshold of 0.005, a thin margin on 521 small-variant truth records, which came from fewer false positives (94 to 68) while recall fell slightly (0.910 to 0.889). Outside SDs the path-walk panel was 0.004 to 0.022 F1 worse in all 11 people, so the gain is specific to SDs and has a cost elsewhere. Test 2 covers one locus and one panel graph, and the comparison is between two panels from the same graph, not against HPRC's own genotyping panels or dedicated SD genotypers.

### Approaches that did not improve calls

Three further ideas did not improve calls. We report them because each is a natural next step.

*An orthology filter on the alignments (E3, pre-registered).* If merging arises because wfmash aligns a haplotype segment to a paralogous copy, removing alignments that join sequence far apart on GRCh38 should reduce it without partitioning. At 17q21.31 with 40 haplotypes, 6.6% of the `-p 95` alignment joined sequence more than 100 kb apart on GRCh38, which passed a go/no-go threshold of 1% (checked before the plan was frozen). A positional filter removed these alignments and lowered every haplotype's self-revisit share, but raised in-SD path-walk F1 by a median of only 0.004, against a pre-registered bar of 0.05 (spot-check replicate +0.006 against 0.035). We dropped the claim. A post hoc pattern co-occurs with part of the null: 13 of 40 haplotypes, all of the H1 MAPT haplotype, stayed collapsed (in-SD F1 0.60-0.68) in every monolithic `-p 95` arm and in the chunked graph, and 12 of the 13 recovered at `-p 98 -k 311`. On those 13 the filter's median gain was 0.0019; for them the graph, not the caller, was the limit.

*An excess-copy map (E4, pre-registered; passed its primary rule, added nothing beyond the SD annotation).* We asked whether a map built only from HPRC's assembly-to-GRCh38 alignments, the share of haplotypes carrying two or more copies of each 10 kb window, would mark the windows where deconstruct calls disagree most with the truth. It did, narrowly: the stratified AUC was 0.710 against a bar of 0.70 (block-bootstrap interval 0.511-0.823; circular-shift p = 0.0005, the smallest attainable value). But the SD annotation alone scored 0.741, and the map did not separate from it (difference -0.030, interval -0.106 to 0.034). The pass is fragile: without three windows the AUC falls to 0.698, 17q21.31 alone gives 0.686, and the effective sample is about nine duplication blocks. The map showed no sign of ranking path-walk errors (AUC 0.547, reported only).

*Sparsified mapping (E6).* As described above, `-x auto` saves CPU time but not memory.

### Two toolchain problems

The pinned PGGB build (commit 4225c6c, which we initially took for release v0.6.0) passes its default seqwish batch size `-B 10M` without parsing the suffix. Any input sequence longer than about 1 Mb then comes out under-collapsed: rerunning seqwish on the saved 22q11.2 alignments gave 12.5 Mb of node sequence with the default and 4.4 Mb with a numeric batch size. All SD-region and later builds in this study pass a numeric `-B`; the 1 Mb chr21 builds were unaffected.

`vcfbub -l 0 -a 100000`, the filter we first scored with (for its Minigraph-Cactus graphs HPRC release 2 used `-r 100000`, which keeps nested sites [7]), drops every site nested under a top-level bubble whose reference span exceeds 100 kb. When the reference path loops through collapsed paralogs, `vg deconstruct` can place hundreds of kilobases of nested variation under such a bubble. On the six-haplotype 22q11.2 monolithic graph at `-p 98`, F1 was 0.189 with `-a 100000` and 0.944 with `-a 10000`. PGGB sets no default for `-a`; we scored every graph with `-a 10000`, and the 16p11.2 result above shows that even that value can drop most calls at some loci. Drafts of upstream reports for both problems are in the repository.

## Discussion

Partitioning a PGGB build into zero-overlap chunks changed the graph outside SDs by no more than PGGB changes between two runs of the same input, and it cut peak memory per job by an order of magnitude on a chromosome arm at close to the monolithic CPU time. Outside SDs, cut placement made no detectable difference (hotspot against random cuts on 1 Mb at four haplotypes; hotspot against fixed windows on the arm). Inside SDs one badly placed cut could strand sequence (the paralog-split cut at 17q21.31), so fixed windows of about 1 Mb are a sensible default outside SDs, and cuts inside SDs should be checked. At 100 haplotypes the sparse-mapping option saved time but not memory, so the two approaches address different limits and can be combined.

Inside SDs, chunked graphs at first scored higher than monolithic ones, and path revisits showed that monolithic graphs merge paralogous copies. It was tempting to conclude that cuts keep paralogs apart. Two designs built on that idea, grouping duplicated chunks and cutting between paralogs, made things worse or changed nothing. Path-walk calling suggested why. With both graphs read out by path-walk, chunked and monolithic graphs differed by at most 0.0023 in median in-SD F1 at 40 haplotypes, against 0.05 to 0.10 under deconstruct. In the planted test, path-walk placed 490 of 500 paralog-specific variants in the right copy of a monolithic graph, which suggests that haplotype paths usually retain copy identity through merged nodes and that deconstruction against one reference path loses some of it.

This is not universal. At 17q21.31 with `-p 95`, 13 of 40 haplotypes, all of the H1 MAPT haplotype, scored in-SD F1 of 0.60-0.68 by path-walk in the monolithic graph and stayed below 0.8 in the chunked graph; 12 of the 13 recovered only when the graph was rebuilt at `-p 98 -k 311`. For them the graph was the limit, and neither partitioning nor the alignment filter helped. The agreement between path-walk and our truth sets is also partly expected, because both place assembled sequence on GRCh38 by alignment; the planted variants and the held-out genotyping tests carry the evidence that does not depend on this.

For haplotypes in the graph, most of the SD variation missing from HPRC release 2's released VCF at 22q11.2 could be read back from the released graph's paths, so at that locus the larger loss we measured was in the graph-to-VCF step. Re-calling an existing graph is far cheaper than rebuilding it. For people outside the graph, a PanGenie panel made by path-walk calling improved 22q11.2 SD genotyping in all 11 held-out people of a pre-registered test, at a small cost outside SDs.

Dedicated SD genotypers take a different route. Locityper genotypes complex polymorphic genes from targeted haplotype sets [30], and ctyper genotypes sequence-resolved copy-number variation of duplicated genes from pangenome alleles [31]. We did not compare against them, and a head-to-head test is the obvious next experiment. Path-walk calling addresses a different step, the generic graph-to-VCF conversion that every downstream use of a PGGB graph relies on.

Several of our results are negative, and we report the failed first genotyping test, the alignment filter and the paralog cut alongside the positive findings because each looked promising on development data. The first genotyping test is a cautionary example. Its failure most likely came from PanGenie's coverage estimate rather than from the panels, and writing the kill rules down before the run meant the failure was reported and the fix had to be tested on new people.

### Limitations

Most truth sets in this study are calls derived from HPRC's own assembly-to-GRCh38 alignments, restricted to stretches covered by one alignment, which leaves out part of the SD sequence. Path-walk places haplotype sequence on GRCh38 by alignment too, so agreement between them is partly circular. The SD truth is also hard to check: NYGC short-read calls agreed with it at in-SD F1 of 0.421 to 0.687 against 0.949 to 0.962 outside SDs. The planted-variant tests and the two GIAB benchmarks are the independent checks, and they are smaller: the planted variants are one build per locus, GIAB Q100 covers only part of the LCR22s, and NA12878's 521 in-SD records cover the SD sequence that short and linked reads could resolve.

Sample sizes are small where the questions are hardest. The assembly-level comparisons use three people and the caller was developed on them, and the held-out genotyping result covers one locus, 22q11.2, with one panel graph. Plain path-walk lost at 17q21.31, and the end-refill option that fixed it was designed on that locus. The SMN2 result depends on a caller fix made after diagnosis. The masked index in test 2 was chosen with in-SD gains visible on development data, although it was then tested only on new people. Many cost results come from one replicate on shared runners, and the 20- and 40-haplotype monolithic arm builds left no record of why they failed. The genotyping tests used a monolithic panel graph; panels from chunked graphs, which are larger at 100 haplotypes, are untested, so the recommendation to partition applies to construction and assembly-level calling. Our partitions are positional GRCh38 windows, whereas HPRC partitions by transitive homology from CHM13, so our results bear on HPRC's construction only indirectly; a reconstruction of HPRC's genome-wide partitioning (E2c) did not finish within a 6-hour runner job. All builds used one pinned PGGB image, which is not a tagged release.

## Conclusions

Partitioning PGGB builds into zero-overlap chunks is safe outside SDs and makes chromosome-scale builds fit in a few gigabytes per job; choose it for memory. Inside SDs, monolithic PGGB graphs merge paralogs, but for most haplotypes the variants can be read back from the haplotype paths. Path-walk calling brought monolithic graphs close to chunked ones, recovered most of the 22q11.2 SD variants that HPRC release 2's released VCF omits, and gave PanGenie panels that genotyped 22q11.2 SDs better in held-out people. When comparing PGGB graphs, report the run-to-run variation; when scoring SDs, avoid large `vcfbub -a` values; and pass seqwish a numeric batch size.

## Methods

### Assemblies, reads and reference

Assemblies came from HPRC release 2 [7]. For each haplotype, the contig holding a region was found through the release's Minigraph-Cactus GRCh38 chains and extracted with remote `samtools faidx` [32], so no whole assembly was downloaded. Records follow the PanSN naming convention [33]. GRCh38 [34] sequence came from Ensembl release 112. The pilot and the first tiers used both haplotypes of HG00673 and HG00733; scaling experiments added samples drawn at random (seed 1) from release 2 samples whose region lies on a single chain in both haplotypes, in nested sets so that smaller sets are contained in larger ones. Tier 4 and later added HG002 (the Q100 v1.1 assembly [21]). GRCh38 was added to every build, so a build of N haplotypes has N + 1 paths. Short reads were 1000 Genomes 30x NovaSeq CRAMs from the New York Genome Center [27] (NA12878: ERR3239334). Sample lists for every experiment are committed in `pipeline/benchmark/`.

### Projecting cuts and building graphs

Each haplotype contig was aligned to the reference region with minimap2 2.28 (`-x asm5 -c --eqx`) [35] (mappy 2.31 in some stages). `project_chunks.py` keeps primary alignments with MAPQ of at least 20, groups them by contig and strand, and takes the colinear chain with the most aligned reference bases by dynamic programming. Each chunk boundary is projected through this chain, so adjacent chunks meet exactly on every haplotype, and every zero-overlap chunking was checked to concatenate back to the full haplotype sequence base for base.

All graphs were built with PGGB [1] from the image `ghcr.io/pangenome/pggb@sha256:44f3563c5c3e2032c293fe309eed178b754021b07963ca4857e4ae5efda86474` (pggb commit 4225c6c, built 2026-07-24), which bundles wfmash d47b7e3, seqwish v0.7.11-35-gaab5bee, smoothxg v0.8.2-9-g0ea0470 and vg v1.71.0. Early tiers used `-p 90 -s 5000 -K 19 -k 29`; later tiers used PGGB's recommended human settings `-p 98 -s 10000 -k 47`, and E1, E3, E4 and E6 used `-s 10000` with the `-p` and `-k` values that HPRC release 2 [7] gives in the names of its PGGB files, `-p 98 -k 311` and `-p 95 -k 79`. Every build from the SD regions on passed `-B 100000000` to seqwish. A monolithic build is one PGGB run over all haplotypes of a region; a chunked build is one PGGB run per chunk with identical parameters. Chunk graphs were joined by walking each haplotype across adjacent chunks (`seam_position`); a seam passes when every haplotype crosses it, and a joined graph passes when every path spells the same sequence as in the monolithic graph. `impg lace` [11] was used as a second joiner and in the `sdgroup` arm.

### Layouts

Hotspot cuts were boundaries of the haplotype blocks published at haploblocks.org, a resource with no associated publication; `hotspot_chunks.py` merges adjacent blocks shorter than a minimum size (300 kb or 50 kb on 1 Mb, 1 Mb on the arm). To check that these boundaries are recombination hotspots, we compared their distance to hotspots in five GRCh38 maps (HapMap phase II [36], three pyrho population maps [37] and the deCODE sex-averaged map [38]) with 1,000 random sets of positions [MISSING: citation for the stdpopsim catalogue from which the maps were taken]. Random layouts placed two cuts uniformly at random with chunks of at least 200 kb (seed 1). `sdgroup` linked windows0 chunks that share 10 kb or more of hits of at least 5 kb and 90% identity in a self-alignment of the region and built them as one job. `sdsplit` added one cut between two paralogous copies that windows0 had placed in one chunk; its control (`ctrl`) added a cut at the same offset from a chunk boundary in a chunk with no paralog pair (`paralog_cuts.py`).

### Graph comparison and path revisits

Graph size was measured as node count and total node sequence. `seam_metrics.py` places every node at the reference coordinate of the last GRCh38 node before it on any path and splits the node sequence in excess of the monolithic graph into a part within 10 kb of a cut and the rest. Agreement with the monolithic graph used truvari [39] with the monolithic calls as the base. `path_revisits.py` counts, for each path, the bases it spells through a node it has already visited, and reports their share of the path length, pooled over paths.

### Truth sets and scoring

Truth calls for each haplotype were made from HPRC release 2's Winnowmap2 [20] alignments of each assembly to GRCh38 without alternate contigs, following the dipcall approach [19]: a reference base is callable when exactly one alignment of at least 50 kb with MAPQ of 5 or more covers it, and SNVs, insertions and deletions inside callable regions are read from the CIGAR string (`truth_calls.py`). HG002 was also scored against GIAB's HG002 Q100 v5.0q benchmark inside its benchmark regions [21,40], and NA12878 against GIAB HG001 v4.2.1 [22]. Calls were split by overlap with the GIAB v3.3 segmental duplication stratification [41]. Assembly-level calls were scored per haplotype with truvari 5.5.0 [39] (`--pick multi --refdist 500 --pctseq 0.7 --pctsize 0.7`, after left-alignment with bcftools norm [32]); genotyping results were scored per person with rtg vcfeval in genotype-match mode [28] inside the truth's callable regions.

### Variant calling

*Deconstruct.* `vg deconstruct -P GRCh38 -a` [23,42], then `vcfbub -l 0 -a 10000` [24] and `vcfwave` [25], split into one haploid VCF per haplotype. Earlier tiers used `-a 100000`; every SD-region graph was rescored with `-a 10000`.

*Path-walk.* `pipeline/benchmark/frontier/pathwalk_call.py` compares each haplotype path with the GRCh38 path directly. Shared node occurrences are anchors, and a node that GRCh38 visits k times gives k candidate anchors. A heaviest colinear chain picks one reference visit per anchor in the haplotype's order. Between chained anchors the two sequences are aligned, and differences are written as SNVs, indels and sequence-resolved SVs. No snarls are used and no bubbles are popped. Sequence before the first and after the last chained anchor is not called unless `--refill-ends` is set, in which case the GRCh38 stretches outside the chain are called from the haplotype's own traversal of the same nodes. After the SMN2 diagnosis, the anchoring step also searches the reverse strand. [MISSING: the inter-anchor aligner and its parameters, the anchor weights of the heaviest chain, and how `--refill-ends` treats inverted stretches, from the script.]

*Released graph.* HPRC release 2's `p98-k311` chromosome graphs were streamed from S3 twice: the first pass kept segment lengths and the steps of the GRCh38 and sample paths, and the second kept the sequences and links of the nodes needed for a locus (`extract_locus.py`). The locus subgraph was then called by path-walk as above.

*Planted variants.* 500 paralog-specific variants (SNVs, indels and SVs) were inserted into one copy of SD pairs in assembly slices, the monolithic graph was rebuilt, and each caller's output was classified as right copy, wrong copy or missed against the planted positions.

### Held-out genotyping

The panel graph was one monolithic PGGB build (`-p 98 -s 10000 -k 47`) of GRCh38 chr22:18.6-21.5 Mb plus 40 haplotypes from 20 release 2 samples. Two panels were made from it, one from deconstruct calls and one from path-walk calls. Both were converted by the same script into the non-overlapping, phased, multi-allelic bubbles PanGenie requires (`heldout.py bubbles`): records that overlap or lie closer than 31 bp form one bubble, and each haplotype's allele is GRCh38 with that haplotype's records applied. Reads were recruited from every primary read of each person's CRAM in eight shards with BBDuk [43] (k = 31; a read was kept if it shared a 31-mer with the region, its 100 kb flanks or a panel allele, with k-mers seen more than 10 times elsewhere in GRCh38 removed from the recruiting set). PanGenie 4.2.1 [26] genotyped each person against each panel. In test 1 the index covered chr22 plus the 60 genomicSuperDups partner intervals of 22q11.2; in test 2 chr22 was masked with N outside chr22:18,400,001-21,700,000 and one record was added per candidate panel 31-mer found elsewhere in GRCh38 (481,878 records). Genotypes were mapped back to panel records and scored with vcfeval against each person's diploid truth.

### Pre-registration and statistics

Tests 1 and 2, E3 and E4 were each written down with their samples, metrics and kill rules and committed to the repository before the run (test 1: commit 1982a3d, 2026-11-30; test 2: d92232d, 2026-12-11; E3: 5318a8e, 2026-12-12; E4: c98886c, 2026-12-13); deviations were recorded afterwards in the same documents (Additional file 1). The repository was private until 2026-12-11, so the commit history, not a public registry, is the record. Plans were reviewed before freezing by an AI model prompted as a sceptical reviewer. The primary metric of both genotyping tests was the per-person paired difference in in-SD vcfeval genotype-match F1, path-walk panel minus deconstruct panel. The 95% interval of the mean gain came from 10,000 bootstrap resamples of people (seed 20261130). Held-out people were drawn per superpopulation by sorting candidates by name, shuffling with a fixed seed (42), skipping development people and first-degree relatives, and taking the first two with all files online (`select_realistic2.py`). E3 compared a positional orthology filter on one shared PAF against the unfiltered build, by the median per-haplotype paired in-SD F1 difference with a people-bootstrap interval, plus planted-variant and outside-SD rules. E4 used the stratified ROC AUC of the excess-copy map for top-quartile error windows, a 50-window circular moving-block bootstrap and a circular-shift null of 2,000 shifts. E6 fixed its reading rules before its runs but is descriptive. E3c was added after E3 (post hoc) when path-walk was found to call nothing on stitched graphs, whose reference path carries no start coordinate; it re-called the existing E3 graphs. Its reproducibility floors are graph edit distances per Mb between replicate builds, measured with pancat [44] (`rs-pancat-compare`); these count node-boundary edits and are not an accuracy measure. Apart from these, no formal tests were run; descriptive comparisons with fewer than two replicates are marked as such in Additional file 1.

### Compute

Early tiers ran one build at a time on a 4-vCPU, 15 GB cloud machine; Tier 4 and later ran on GitHub-hosted runners (4 vCPU, 16 GB memory), one build per runner. CPU time and peak resident memory came from GNU `time -v`. The wall time of a chunked build is reported as the longest chunk, the wall time with one worker per chunk.

## Declarations

### Availability of data and materials

Code, workflows, result files and the write-ups of every experiment are at https://github.com/khoivd-dot/linear-scaling-pangenome-sv [MISSING: archived release and Zenodo DOI for the submitted version]. HPRC release 2 assemblies, alignments and graphs are available from the HPRC [7]; 1000 Genomes high-coverage reads from the International Genome Sample Resource [27]; GIAB benchmarks from the NIST GIAB FTP site [22,40]. No new sequence data were generated.

### Use of AI tools

[MISSING: authors to confirm the wording. Draft: "Experiment code, analysis scripts, the evidence ledger and drafts of this manuscript were produced with the assistance of Anthropic's Claude models working under the authors' direction. The authors designed or approved every experiment and pre-registration, reviewed the analyses, and take responsibility for the content."]

### Competing interests

[MISSING: authors to declare]

### Funding

[MISSING: authors to declare]

### Authors' contributions

[MISSING: authors to supply, for example in CRediT form]

### Acknowledgements

We thank the Human Pangenome Reference Consortium, the Genome in a Bottle Consortium and the 1000 Genomes Project for making their data openly available. [MISSING: other acknowledgements]

## References

1. Garrison E, Guarracino A, Heumos S, Villani F, Bao Z, Tattini L, et al.. Building pangenome graphs. Nat Methods. 2024;21(11):2008-12. doi:10.1038/s41592-024-02430-3
2. Guarracino A, Mwaniki N, Marco-Sola S, Garrison E. wfmash: a pangenome-scale aligner [software]. Zenodo; v0.9.2, 2021. doi:10.5281/zenodo.6949373. https://github.com/waveygang/wfmash
3. Garrison E, Guarracino A. Unbiased pangenome graphs. Bioinformatics. 2023;39(1):btac743. doi:10.1093/bioinformatics/btac743
4. smoothxg: linearize and simplify variation graphs using blocked partial order alignment [software]. https://github.com/pangenome/smoothxg
5. Guarracino A, Heumos S, Nahnsen S, Prins P, Garrison E. ODGI: understanding pangenome graphs. Bioinformatics. 2022;38(13):3319-26. doi:10.1093/bioinformatics/btac308
6. Liao WW, Asri M, Ebler J, Doerr D, Haukness M, Hickey G, et al.. A draft human pangenome reference. Nature. 2023;617(7960):312-24. doi:10.1038/s41586-023-05896-x
7. Lucas JK, Hebbar P, Liao WW, Macias-Velasco JF, Novak AM, Asri M, et al. HPRC2: A human pangenome reference with near-complete coverage of common genetic variation. bioRxiv. 2026 Jul 22 [preprint, v1; corresponding author Paten B]. doi:10.64898/2026.07.21.739710
8. Hickey G, Monlong J, Ebler J, Novak AM, Eizenga JM, Gao Y, et al.. Pangenome graph construction from genome alignments with Minigraph-Cactus. Nat Biotechnol. 2024;42(4):663-73. doi:10.1038/s41587-023-01793-w
9. Armstrong J, Hickey G, Diekhans M, Fiddes IT, Novak AM, Deran A, et al.. Progressive Cactus is a multiple-genome aligner for the thousand-genome era. Nature. 2020;587(7833):246-51. doi:10.1038/s41586-020-2871-y
10. Heumos S, Heuer ML, Hanssen F, Heumos L, Guarracino A, Heringer P, et al.. Cluster-efficient pangenome graph construction with nf-core/pangenome. Bioinformatics. 2024;40(11):btae609. doi:10.1093/bioinformatics/btae609
11. Guarracino A, Kille B, Garrison E. impg: implicit pangenome graph [software]. https://github.com/pangenome/impg
12. Vollger MR, Guitart X, Dishuck PC, Mercuri L, Harvey WT, Gershman A, et al.. Segmental duplications and their variation in a complete human genome. Science. 2022;376(6588):eabj6965. doi:10.1126/science.abj6965
13. Vollger MR, Dishuck PC, Harvey WT, DeWitt WS, Guitart X, Goldberg ME, et al.. Increased mutation and gene conversion within human segmental duplications. Nature. 2023;617(7960):325-34. doi:10.1038/s41586-023-05895-y
14. Zody MC, Jiang Z, Fung HC, Antonacci F, Hillier LW, Cardone MF, et al.. Evolutionary toggling of the MAPT 17q21.31 inversion region. Nat Genet. 2008;40(9):1076-83. doi:10.1038/ng.193
15. Steinberg KM, Antonacci F, Sudmant PH, Kidd JM, Campbell CD, Vives L, et al.. Structural diversity and African origin of the 17q21.31 inversion polymorphism. Nat Genet. 2012;44(8):872-80. doi:10.1038/ng.2335
16. Boettger LM, Handsaker RE, Zody MC, McCarroll SA. Structural haplotypes and recent evolution of the human 17q21.31 region. Nat Genet. 2012;44(8):881-5. doi:10.1038/ng.2334
17. Pastor S, Tran O, Jin A, Carrado D, Silva BA, Uppuluri L, et al.. Optical mapping of the 22q11.2DS region reveals complex repeat structures and preferred locations for non-allelic homologous recombination (NAHR). Sci Rep. 2020;10(1):12235. doi:10.1038/s41598-020-69134-4
18. Vervoort L, Dierckxsens N, Sousa Santos M, Meynants S, Souche E, Cools R, et al.. Multiple paralogs and recombination mechanisms contribute to the high incidence of 22q11.2 deletion syndrome. Genome Res. 2025;35(4):786-97. doi:10.1101/gr.279331.124
19. Li H, Bloom JM, Farjoun Y, Fleharty M, Gauthier L, Neale B, et al.. A synthetic-diploid benchmark for accurate variant-calling evaluation. Nat Methods. 2018;15(8):595-7. doi:10.1038/s41592-018-0054-7
20. Jain C, Rhie A, Hansen NF, Koren S, Phillippy AM. Long-read mapping to repetitive reference sequences using Winnowmap2. Nat Methods. 2022;19(6):705-10. doi:10.1038/s41592-022-01457-8
21. Hansen NF, Dwarshuis N, Ji HJ, Rhie A, Loucks H, Logsdon GA, et al. A complete diploid human genome benchmark for personalized genomics. Cell. 2026;189(16):4857-75.e31. doi:10.1016/j.cell.2026.06.016. Preprint: bioRxiv 2025 Sep 21, doi:10.1101/2025.09.21.677443
22. Wagner J, Olson ND, Harris L, Khan Z, Farek J, Mahmoud M, et al.. Benchmarking challenging small variants with linked and long reads. Cell Genom. 2022;2(5):100128. doi:10.1016/j.xgen.2022.100128
23. Hickey G, Heller D, Monlong J, Sibbesen JA, Sirén J, Eizenga J, et al.. Genotyping structural variants in pangenome graphs using the vg toolkit. Genome Biol. 2020;21(1):35. doi:10.1186/s13059-020-1941-7
24. vcfbub [software, no paper]. https://github.com/pangenome/vcfbub
25. Garrison E, Kronenberg ZN, Dawson ET, Pedersen BS, Prins P. A spectrum of free software tools for processing the VCF variant call format: vcflib, bio-vcf, cyvcf2, hts-nim and slivar. PLoS Comput Biol. 2022;18(5):e1009123. doi:10.1371/journal.pcbi.1009123
26. Ebler J, Ebert P, Clarke WE, Rausch T, Audano PA, Houwaart T, et al.. Pangenome-based genome inference allows efficient and accurate genotyping across a wide spectrum of variant classes. Nat Genet. 2022;54(4):518-25. doi:10.1038/s41588-022-01043-w
27. Byrska-Bishop M, Evani US, Zhao X, Basile AO, Abel HJ, Regier AA, et al.. High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. Cell. 2022;185(18):3426-40.e19. doi:10.1016/j.cell.2022.08.004
28. Cleary JG, Braithwaite R, Gaastra K, Hilbush BS, Inglis S, Irvine SA, et al.. Comparing variant call files for performance benchmarking of next-generation sequencing variant calling pipelines. bioRxiv. 2015 Aug 2. doi:10.1101/023754
29. Krusche P, Trigg L, Boutros PC, Mason CE, De La Vega FM, Moore BL, et al.. Best practices for benchmarking germline small-variant calls in human genomes. Nat Biotechnol. 2019;37(5):555-60. doi:10.1038/s41587-019-0054-x
30. Prodanov T, Plender EG, Seebohm G, Meuth SG, Eichler EE, Marschall T. Locityper enables targeted genotyping of complex polymorphic genes. Nat Genet. 2025;57(11):2901-8. doi:10.1038/s41588-025-02362-4. Preprint: bioRxiv 2025 Feb 14, doi:10.1101/2024.05.03.592358 (title there: "Locityper: targeted genotyping of complex polymorphic genes")
31. Ma W, Chaisson MJP. Genotyping sequence-resolved copy number variation using pangenomes reveals paralog-specific global diversity and expression divergence of duplicated genes. Nat Genet. 2025;57(11):2909-19. doi:10.1038/s41588-025-02346-4
32. Danecek P, Bonfield JK, Liddle J, Marshall J, Ohan V, Pollard MO, et al.. Twelve years of SAMtools and BCFtools. Gigascience. 2021;10(2):giab008. doi:10.1093/gigascience/giab008
33. Garrison E. PanSN-spec: Pangenome Sequence Naming (sample#haplotype#contig) [specification]. https://github.com/pangenome/PanSN-spec
34. Schneider VA, Graves-Lindsay T, Howe K, Bouk N, Chen HC, Kitts PA, et al.. Evaluation of GRCh38 and de novo haploid genome assemblies demonstrates the enduring quality of the reference assembly. Genome Res. 2017;27(5):849-64. doi:10.1101/gr.213611.116
35. Li H. Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics. 2018;34(18):3094-100. doi:10.1093/bioinformatics/bty191
36. International HapMap Consortium (Frazer KA, Ballinger DG, Cox DR, et al.). A second generation human haplotype map of over 3.1 million SNPs. Nature. 2007;449(7164):851-61. doi:10.1038/nature06258
37. Spence JP, Song YS. Inference and analysis of population-specific fine-scale recombination maps across 26 diverse human populations. Sci Adv. 2019;5(10):eaaw9206. doi:10.1126/sciadv.aaw9206
38. Kong A, Thorleifsson G, Gudbjartsson DF, Masson G, Sigurdsson A, Jonasdottir A, et al.. Fine-scale recombination rate differences between sexes, populations and individuals. Nature. 2010;467(7319):1099-103. doi:10.1038/nature09525
39. English AC, Menon VK, Gibbs RA, Metcalf GA, Sedlazeck FJ. Truvari: refined structural variant comparison preserves allelic diversity. Genome Biol. 2022;23(1):271. doi:10.1186/s13059-022-02840-6
40. HG002 Q100 assembly v1.1 and GIAB v5.0q small-variant (smvar) and stvar benchmark [dataset]. https://github.com/marbl/HG002 ; https://ftp.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/
41. Dwarshuis N, Kalra D, McDaniel J, Sanio P, Alvarez Jerez P, Jadhav B, et al.. The GIAB genomic stratifications resource for human reference genomes. Nat Commun. 2024;15(1):9029. doi:10.1038/s41467-024-53260-y
42. Garrison E, Sirén J, Novak AM, Hickey G, Eizenga JM, Dawson ET, et al.. Variation graph toolkit improves read mapping by representing genetic variation in the reference. Nat Biotechnol. 2018;36(9):875-9. doi:10.1038/nbt.4227
43. Bushnell B. BBTools (BBMap, BBDuk) [software]. https://sourceforge.net/projects/bbmap/
44. Dubois S, Zytnicki M, Lemaitre C, Faraut T. Pairwise graph edit distance characterizes the impact of the construction method on pangenome graphs. Bioinformatics. 2025;41(6):btaf291. doi:10.1093/bioinformatics/btaf291. Preprint: bioRxiv 2024 Dec 11, doi:10.1101/2024.12.06.627166. Software: https://github.com/dubssieg/rs-pancat-compare (AGPL-3.0)

## Figure legends

**Figure 1. Chunk seams and the cost of building a chromosome arm.** **a**, Extra node sequence of stitched graphs relative to the monolithic graph within 10 kb of a cut, chr21:20-21 Mb, four haplotypes plus GRCh38, three replicates; only the 50 kb-overlap windows add sequence. **b**, Truvari F1 of each chunked graph's calls against the monolithic graph's calls; hotspot layouts fall inside the spread of 20 random zero-overlap cut sets. **c**, CPU-seconds per Mb per haplotype on the 31 Mb chr21 long arm at 6, 20 and 40 haplotypes. **d**, Peak memory of the largest job; the monolithic build produced no graph at 20 and 40 haplotypes on a 16 GB runner. Source data: `docs/figures/source-data/`. [Draft uses README Figure 1, `docs/figures/figure-1.png`.]

**Figure 2. Accuracy inside segmental duplications.** **a**, In-SD truth F1 of monolithic, windows0, paralog-split (sdsplit) and control-cut (ctrl) graphs at 22q11.2 and 17q21.31, two replicates. **b**, Path-walk calling of the monolithic graph against vg deconstruct calls of the monolithic and chunked graphs. **c**, In-SD vcfeval genotype-match F1 of PanGenie genotypes for 11 held-out people with the standard (deconstruct) and path-walk panels. **d**, Paired gain per person with the pre-registered summary (median +0.060; 95% bootstrap interval of the mean +0.038 to +0.080). [Draft uses README Figure 2, `docs/figures/figure-2.png`; panel c to add test 1 in grey.]

## Tables

**Table 1. Regions.** Coordinates are GRCh38.

| Region | Coordinates | Used for |
|---|---|---|
| chr21, 1 Mb | chr21:20,000,000-21,000,000 | pilot, seams, cut placement, scaling to 40 haplotypes |
| chr21, 10 Mb | chr21:20,000,000-30,000,000 | chunk size |
| chr21 long arm | chr21:15,000,000-46,000,000 | chromosome-arm scale at 6, 20 and 40 haplotypes |
| 17q21.31 | chr17:45,400,000-46,600,000 | SD region (MAPT inversion region) |
| 22q11.2 | chr22:18,600,000-21,500,000 | SD region (LCR22A-D); held-out genotyping |
| SMN1/SMN2, 7q11.23, 16p11.2 | locus intervals in `pipeline/benchmark/frontier/` | audit of released HPRC calls (E2) |

**Table 2. Run-to-run variation of PGGB on identical input.**

| Comparison | Difference |
|---|---|
| chr21 1 Mb, 4 haplotypes, three monolithic builds: spread of nodes ; node sequence (bp) | 9 ; 47 |
| chr21 1 Mb, 10 haplotypes, two monolithic builds: nodes ; bp | 87 ; 54 |
| chr21 1 Mb, 20 haplotypes: nodes ; bp | 18 ; 32 |
| chr21 1 Mb, 40 haplotypes: nodes ; bp | 6 ; 68 |
| 22q11.2, 4 haplotypes, `-p 90`: nodes ; bp | 183 ; 167 |
| 17q21.31, 100 haplotypes, `-p 98 -k 311`, monolithic | 205 nodes, 3.2 kb |
| same, monolithic with `-x auto` | 25 nodes, 1.3 kb |
| same, three zero-overlap chunks | 73 nodes, 1.7 kb |
| same, graph edit distance per Mb between replicates: monolithic ; `-x auto` ; chunked | 880 ; 913 ; 300 |

Graph edit distance counts node-boundary edits (pancat) and is not a measure of accuracy.

**Table 3. The 31 Mb chr21 long arm (chr21:15-46 Mb), one build per layout, `-p 90`.**

| Layout | CPU (h) | Longest job (min) | Peak memory of largest job (GB) | CPU-s per Mb per haplotype | Truth F1 (HG00673, HG00733, HG002) | HG002 vs GIAB Q100 F1 (hap1 / hap2) | Seams passed |
|---|---|---|---|---|---|---|---|
| Monolithic, N = 6 | 2.75 | 48.8 | 12.05 | 53.2 | 0.976 | 0.980 / 0.980 | - |
| hotspots1m (29 chunks), N = 6 | 2.88 | 3.4 | 0.97 | 55.7 | 0.976 | 0.980 / 0.980 | 28/28 |
| windows1m (31 chunks), N = 6 | 2.96 | 3.0 | 0.97 | 57.4 | 0.976 | 0.980 / 0.980 | 30/30 |
| hotspots1m, N = 20 | 8.31 | 8.2 | 1.50 | 48.3 | 0.972 | 0.975 / 0.976 | 28/28 |
| hotspots1m, N = 40 | 25.11 | 24.6 | 2.96 | 72.9 | 0.969 | 0.972 / 0.973 | 28/28 |

The monolithic build produced no graph at N = 20 and N = 40 on a 16 GB runner. Truth F1 with `vcfbub -a 100000`; `-a 10000` gives the same values (ledger).

**Table 4. Cost and accuracy at 100 haplotypes of 17q21.31 (E6), `-p 98 -k 311`, two replicates, ratios to the monolithic build.**

| Quantity | `-x auto` | Three chunks |
|---|---|---|
| CPU time | 0.48 and 0.70 | 0.71 and 0.75 |
| Wall time (chunks: longest chunk) | 0.49 and 0.71 | 0.39 and 0.36 |
| Peak memory | 0.98 and 1.00 | 0.39 and 0.39 |
| Graph size | 1.064 and 1.067 | 1.50 and 1.51 |
| Median in-SD F1 change, vg deconstruct (noise band 0.0223) | +0.0030, +0.0269 -> within replicate noise (needs > 0.0446 in both, same sign) | +0.0952, +0.1316 -> beyond noise (needs > 0.0446 in both, same sign) |
| Median in-SD F1 change, path-walk (noise band 0.0054) | -0.0021, +0.0093 -> within replicate noise (needs > 0.0108 in both, same sign) | +0.0095, +0.0135 -> within replicate noise (needs > 0.0108 in both, same sign) |

F1 is scored on the 40 E3 haplotypes inside the 100-haplotype graphs. The noise band is the difference between the two monolithic replicates; a change counts only if it exceeds twice the band in both replicates with the same sign (rule fixed before the runs).

**Table 5. Truth F1 in the SD regions with six haplotypes (HG00673, HG00733, HG002; at 17q21.31 two samples, four haplotypes, are scored). Deconstruct rows: two replicate builds (rep1 / rep2). Path-walk rows: one build.**

| Region, settings, graph, caller | F1, all variants | F1 inside SDs |
|---|---|---|
| 22q11.2, `-p 98 -k 47`, monolithic, deconstruct | 0.944 / 0.943 | 0.869 / 0.868 |
| 22q11.2, `-p 98 -k 47`, windows0, deconstruct | 0.968 / 0.968 | 0.947 / 0.946 |
| 17q21.31, `-p 98 -k 47`, monolithic, deconstruct | 0.857 / 0.854 | 0.789 / 0.785 |
| 17q21.31, `-p 98 -k 47`, windows0, deconstruct | 0.939 / 0.938 | 0.918 / 0.917 |
| 22q11.2, `-p 98 -k 47`, monolithic, path-walk (rep1) |  | 0.942 |
| 22q11.2, `-p 98 -k 311`, monolithic: deconstruct ; path-walk ; windows0 deconstruct |  | 0.808 ; 0.945 ; 0.950 |
| 22q11.2, `-p 95 -k 79`, monolithic: deconstruct ; path-walk ; windows0 deconstruct |  | 0.812 ; 0.947 ; 0.946 |
| 17q21.31, `-p 98 -k 47`, monolithic: plain path-walk ; path-walk `--refill-ends` |  | 0.699 ; 0.976 |

Deconstruct calls filtered with `vcfbub -l 0 -a 10000`. Truth: assembly-derived calls for HG00673 and HG00733, GIAB Q100 v5.0q for HG002 where it has benchmark regions. `--refill-ends` was designed after seeing the 17q21.31 result.

**Table 5b. 40 haplotypes (E3 graphs, one build per arm, post hoc E3c): median per-haplotype in-SD F1, chunked (windows0) vs monolithic.**

| Locus, settings | vg deconstruct: chunked vs monolithic | Path-walk `--refill-ends`: median paired difference, chunked minus monolithic [95% interval over haplotypes] |
|---|---|---|
| 22q11.2, `-p 95 -k 79` | 0.892 vs 0.789 | +0.0023 [+0.0001, +0.0035] |
| 17q21.31, `-p 95 -k 79` | 0.823 vs 0.728 | +0.0023 [-0.0015, +0.0055] |
| 22q11.2, `-p 98 -k 311` | 0.826 vs 0.749 | -0.0020 [-0.0036, +0.0008] |
| 17q21.31, `-p 98 -k 311` | 0.905 vs 0.852 | +0.0021 [-0.0009, +0.0055] |

Path-walk build noise was measured once: two monolithic builds at 17q21.31 `-p 95 -k 79` differed by 0.0079 in in-SD F1 per haplotype on average (mean absolute difference); the median paired difference, the measure used in this table, was 0.0028. The intervals resample haplotypes within one build pair and do not include build-to-build variation.

**Table 6. HPRC release 2 released PGGB calls (`p98-k311`) against assembly-derived truth, HG00673, HG00733 and HG002 (E2, one scoring run).**

| Locus | In-SD F1, as released (every record) | In-SD F1 after `vcfbub -l 0 -a 10000` | In-SD recall after `-a 10000` | F1 outside SDs (`-a 10000`) |
|---|---|---|---|---|
| 22q11.2 | 0.696 | 0.647 | 0.505 | 0.971 |
| SMN1/SMN2 | 0.644 | 0.638 | 0.529 | 0.960 |
| 17q21.31 | 0.822 | 0.710 | 0.637 | 0.955 |
| 7q11.23 | 0.913 | 0.895 | - | 0.953 |
| 16p11.2 | 0.819 | 0.255 | 0.148 | 0.883 |

Path-walk on the released graph (E1b, after the strand fix): 22q11.2 in-SD recall 0.985, F1 0.960; 17q21.31 with `--refill-ends` in-SD recall 0.975, F1 0.955; SMN2 truth variants found 65 of 65 (released VCF after `-a 10000`: 56). 7q11.23 and 16p11.2 were not re-called.

**Table 7. Per-person in-SD genotype-match F1 gain (path-walk panel minus deconstruct panel), pre-registered tests 1 and 2.**

| Test 1 person | Test 1 gain | Test 2 person | Test 2 gain |
|---|---|---|---|
| HG002 | -0.091 | NA12878 | +0.011 |
| NA20870 | +0.084 | NA19468 | +0.123 |
| HG01109 | +0.074 | NA20827 | +0.099 |
| HG00738 | +0.057 | HG00272 | +0.083 |
| HG02984 | +0.054 | HG02293 | +0.080 |
| HG02178 | +0.042 | HG02040 | +0.077 |
| HG00350 | +0.037 | NA18960 | +0.060 |
| HG03654 | +0.023 | HG02622 | +0.044 |
| NA18906 | +0.006 | HG01150 | +0.035 |
| HG02135 | -0.059 | HG03927 | +0.029 |
| HG00320 | -0.073 | HG03804 | +0.008 |
| median | +0.037 | median | +0.060 |
| 95% interval of mean | -0.022 to +0.047 | 95% interval of mean | +0.038 to +0.080 |
| verdict | claim dropped | verdict | claim survives |

Ledger ids: test 1 N-K073-N-K092, test 2 N-K097-N-K112. First row: the GIAB-scored person (HG002 against Q100 v5.0q in test 1; NA12878 against HG001 v4.2.1 in test 2).



## Additional files

**Additional file 1.** Experiment register: every stage in order with its question, design, replicate count, pre-registration status, deviations, result files and write-up (`docs/tiers/`, `docs/frontier/`). [MISSING: to be compiled as a PDF from the repository write-ups.]
