# Partitioned PGGB pangenome graphs, paralog collapse and path-walk variant calling in segmental duplications

Nhat Quang Tran, Dang Khoi Vu, Michael Olufemi, Alexander W. Lehr, Ali Rizvi

[MISSING: affiliations, corresponding author and e-mail; authors to supply]

Draft for submission as a Research article (target journal: Genome Biology, pending the authors' decision). Revised 2026-12-13 from the draft of 2026-11-28. Every number in this text is produced by the ledger scripts in `docs/paper/ledger/` from result files committed to the code repository; `docs/paper/paper-ledger.md` maps each number to its file. Citation keys are resolved by `docs/paper/number_refs.py` against `docs/paper/references-verified.md`.

## Abstract

**Background.** PGGB pangenome graphs grow costly with cohort size and region length. Building a region in chunks and joining the chunk graphs is a common workaround, used for the Human Pangenome Reference Consortium's second-release graph, but we found no published measurement of what partitioning changes, least of all in segmental duplications, where paralogous copies can be merged.

**Results.** With HPRC release 2 assemblies we built monolithic and partitioned graphs of four regions and a 31 Mb chromosome arm and scored them against assembly-derived and GIAB truth sets. Outside duplications, zero-overlap chunks matched the monolithic graph within PGGB's own run-to-run variation, cutting at recombination hotspots made no difference, and peak memory fell from 12.1 GB to 0.97 GB per job at similar CPU time. Inside duplications, monolithic graphs merged paralogs and their `vg deconstruct` calls scored below chunked graphs (in-SD F1 0.869 against 0.947 at 22q11.2). Calling each haplotype along its own path closed that gap (0.942 against 0.946) and recovered most variants missing from HPRC's released calls. In a pre-registered test on 11 held-out people, PanGenie panels built this way genotyped 22q11.2 duplications better than the standard panel in all 11 (median F1 gain 0.060); an earlier pre-registered test had failed on a coverage-estimation fault. An alignment filter and an excess-copy map did not help.

**Conclusions.** Partition PGGB builds to save memory, not to gain accuracy, and call variants inside duplications by walking haplotype paths.

**Keywords:** pangenome graph; PGGB; segmental duplication; paralog; variant calling; genotyping; PanGenie; pre-registration

## Background

A pangenome graph represents many haplotypes of a region as one structure in which each haplotype is a path through shared and divergent sequence. PGGB builds such graphs without a reference backbone [@pggb]. It aligns every haplotype against every other with wfmash [@wfmash], induces a graph from the transitive closure of aligned bases with seqwish [@unbiased], and smooths the result with smoothxg [@smoothxg], followed by normalisation and graph statistics [@odgi]. The all-to-all step grows with the square of the number of haplotypes, and graph induction and smoothing run over the full input. Human cohorts now press on both limits: HPRC release 1 assembled 47 individuals [@hprc1], and the release 2 preprint reports assemblies of 232 individuals [@hprc2].

Graph resources therefore partition the genome. Minigraph-Cactus graphs are built per chromosome [@mc], and Progressive Cactus divides multiple-genome alignment along a guide tree [@cactus]. nf-core/pangenome spreads wfmash alignment across a cluster but induces a single graph from the combined alignments [@nfcore]. impg partitions a cohort into homologous windows, builds one graph per window and laces the graphs back together [@impg], and HPRC release 2 built its explicit PGGB graph this way [@hprc2]. The impg documentation states that it makes no accuracy comparison against a whole-graph build and asks users to measure on their own data [@impg], and in our reading the release 2 preprint benchmarks the Minigraph-Cactus graph but not the accuracy of the partitioned PGGB graph [@hprc2].

Partitioning raises three questions. The first is whether the joins between chunk graphs leave artefacts. The second is whether the position of the cuts matters; population genetics suggests cutting at recombination hotspots, where haplotype blocks end. The third concerns segmental duplications (SDs). Paralogous copies of an SD can lie hundreds of kilobases apart, carry high SNV density and exchange sequence by interlocus gene conversion [@vollger22; @vollger23], and the duplication-rich regions 17q21.31 and 22q11.2 carry common structural haplotypes and recurrent rearrangements [@zody; @steinberg; @boettger; @pastor; @vervoort]. A graph builder can merge paralogous copies into one node sequence. A cut can place the copies in different chunks, which may keep them apart, or split a haplotype's copy from the reference copy it should align to.

We answer these questions with controlled comparisons on real assemblies, and then follow the SD result to its source. Every chunked graph is compared with a monolithic graph built from the same input with the same parameters, and both are scored against truth sets: dipcall-style calls from HPRC's assembly-to-reference alignments [@dipcall; @winnowmap2] and, for HG002 and NA12878, the GIAB benchmarks [@q100; @wagner]. We find that partitioning is safe and saves memory, that monolithic graphs collapse paralogs, and that most of the accuracy lost to collapse is lost in the step that turns the graph into a VCF. A caller that walks each haplotype's own path recovers it, both on our graphs and on HPRC's released graph, and the gain carries over to read-based genotyping in a pre-registered test on held-out people. We also report three approaches that did not help, two problems in the PGGB toolchain that affect any user, and the size of PGGB's run-to-run variation.

## Results

### Study design

We built graphs of four GRCh38 regions from HPRC release 2 assemblies (Table 1): 1 Mb of chr21 (chr21:20-21 Mb), 10 Mb of chr21 (20-30 Mb), the 31 Mb chr21 long arm (15-46 Mb), and two SD-rich regions, 17q21.31 (chr17:45.4-46.6 Mb) and 22q11.2 (chr22:18.6-21.5 Mb, LCR22A-D). Each haplotype's slice of a region was cut out of its assembly through its alignment to GRCh38, and each cut was projected onto every haplotype through a colinear chain, so that adjacent chunks meet exactly on every haplotype (Methods). We compare four kinds of layout: fixed windows with a 50 kb overlap (the original pipeline), fixed zero-overlap windows (`windows0`), zero-overlap cuts at recombination hotspots from haploblocks.org (`hotspots`), and random zero-overlap cuts. Experiments ran in stages, each designed after the previous stage corrected or narrowed a claim; Additional file 1 lists them in order with their questions and result files. Three of the later tests were pre-registered with written kill rules, and we report two of them as failures.

Two monolithic PGGB builds of the same input are not identical. At four haplotypes on 1 Mb of chr21, three monolithic builds differed by up to 9 nodes and 47 bp of node sequence; at 10 to 40 haplotypes, pairs differed by 6 to 87 nodes; and at 100 haplotypes of 17q21.31 two builds differed by 205 nodes and 3.2 kb (Table 2). We therefore replicated the main comparisons and treat differences of this size as noise.

### Zero-overlap partitioning reproduces the monolithic graph outside duplications

A pilot on 1 Mb of chr21 suggested that hotspot cuts gave graphs closer to the monolithic graph than fixed windows: three overlapping fixed windows added 4,723 bp of node sequence and 14 nodes, against 14 bp and 5 nodes for three hotspot chunks. The difference came from the overlap, not from the hotspots. Fixed windows with a 50 kb overlap added 4,723 bp near the cuts in all three replicates, and the same fixed windows without overlap added 0 bp (Fig. 1a). Before testing placement we fixed a decision rule: hotspot cuts would count as better only if they beat at least 19 of 20 random zero-overlap cut sets. They beat 14 of 20 on extra node sequence, and their truvari F1 against the monolithic calls (0.9985) sat at the median of the random sets (0.9984; range 0.9960-0.9999) (Fig. 1b). The hotspot positions were real hotspots in five independent recombination maps (Additional file 1), so the null result is about their usefulness as cuts, not about their position.

Seams stayed clean as haplotypes were added. With three zero-overlap chunks at 10, 20 and 40 haplotypes, the node sequence within 10 kb of a cut differed from the monolithic graph by -2 to +5 bp across two replicates, and every haplotype path spelled the same sequence as in the monolithic graph. Ten small hotspot chunks (51-271 kb) added about 100 bp near the cuts, which is the cost of many small PGGB runs rather than of the seams.

Against truth, chunking cost no accuracy outside duplications. On 1 Mb of chr21 the monolithic, windows0 and hotspot graphs all scored F1 0.981 against the assembly-derived truth calls of HG00673 and HG00733, in both replicates. On 10 Mb, layouts of 25, 10 and 4 chunks all scored 0.979, the same as the monolithic graph. On the 31 Mb arm with six haplotypes, 29 hotspot-bounded chunks of about 1 Mb and 31 fixed 1 Mb windows matched the monolithic graph at F1 0.976, and HG002 scored 0.980 on both haplotypes against GIAB's Q100 v5.0q benchmark in all three graphs; all 28 and 30 seams passed and all seven paths were identical to the monolithic graph's (Table 3).

### Partitioning saves memory at little CPU cost

Chunk size set the CPU overhead. On 10 Mb of chr21, 400 kb chunks used 1.51 times the CPU of the monolithic build, 1 Mb chunks 1.22 times and 2.5 Mb chunks 1.06 times; small PGGB runs carry a fixed cost. On 1 Mb at 40 haplotypes, three chunks used 0.98 to 1.05 times the monolithic CPU across layouts and two replicates, the longest chunk took 39 to 42% of the monolithic wall time, and peak memory was 970 MB per chunk against 2,335 and 2,359 MB for the monolithic build.

The 31 Mb arm shows the case for partitioning (Fig. 1c,d; Table 3). At six haplotypes the hotspot chunks used 1.05 times the monolithic CPU (2.88 against 2.75 CPU-hours), while the longest chunk took 3.4 min and 0.97 GB against 48.8 min and 12.1 GB for the monolithic build. At 20 and 40 haplotypes the monolithic build produced no graph on a 16 GB runner, while no chunk needed more than 1.50 and 2.96 GB. Cost per Mb per haplotype was 48 to 57 CPU-seconds up to 20 haplotypes and 73 at 40.

At 100 haplotypes of 17q21.31 (E6), PGGB's sparse-mapping option `-x auto`, which keeps a fraction of the all-to-all mappings (0.457 at 101 sequences), cut CPU time to 0.48 and 0.70 of the monolithic build in two replicates but left peak memory at 0.98 and 1.00; three zero-overlap chunks cut peak memory to 0.39 and CPU time to 0.71 and 0.75 (Table 4). `-x auto` changed in-SD F1 by less than the difference between two monolithic replicates under both callers, and enlarged the graph by 6.4 to 6.7%. Sparsification saves time and partitioning saves memory.

### Inside duplications, monolithic graphs collapse paralogs and chunked graphs score higher

In 17q21.31 and 22q11.2, chunked graphs carried 6.5 to 6.7% more node sequence than monolithic graphs in two replicates. To see why, we counted for every haplotype path the bases it spells through a node it has already visited (Methods). A path can revisit a node only if the graph has merged two copies of a sequence from the same haplotype, so this share measures collapse onto paralogs and repeats. With `-p 90`, 10.5% (17q21.31) and 9.0% (22q11.2) of path sequence revisited nodes in the monolithic graphs, against 4.4% and 2.4% in windows0 graphs, in both replicates. PGGB's recommended human settings (`-p 98 -s 10000 -k 47`) reduced but did not remove the difference (6.4% and 7.7% against 2.6% and 2.3%). On the 31 Mb arm, where SDs are a small share of sequence, no path revisited more than 0.11% of its length.

Against truth, chunked graphs scored higher inside duplications. With six haplotypes (HG00673, HG00733 and HG002) at `-p 98 -s 10000 -k 47`, two replicates each, the windows0 graph of 22q11.2 reached F1 0.968 overall and 0.947 inside SDs, against 0.944 and 0.869 for the monolithic graph; in 17q21.31 windows0 reached 0.939 and 0.918 against 0.857 and 0.789 (Table 5; Fig. 2a). Against GIAB Q100, which covers only part of the LCR22s, HG002 scored 0.982 in both 22q11.2 graphs. At the looser `-p 90` the 22q11.2 gap was larger (0.960 against 0.903 with four haplotypes and `-a 10000`), and in 17q21.31 at `-p 90` the SV result was mixed (Additional file 1).

Two follow-up designs that tried to steer cuts around duplications did worse. Building the chunks that share a duplication as one job (`sdgroup`) undid most of the gain: at `-p 90` in 22q11.2 its in-SD F1 was 0.760 against 0.937 for windows0 and 0.719 for the monolithic graph (scored with `-a 100000`, as in that stage), and its paths revisited 11.5% of their length, more than the monolithic graph's 9.0%. Adding a cut between two paralogous copies that windows0 had placed in one chunk (`sdsplit`) was no better than a control cut of the same offset placed in a chunk with no paralog pair: in 22q11.2 it gained 0.003 to 0.004 in-SD F1 at `-p 90`; in 17q21.31 it cut in-SD recall from 0.876 to 0.541 at `-p 98` in both replicates and added about 114 kb of node sequence, while the control cut changed nothing. Haplotype sequence is assigned to chunks by its projected reference position, and where a haplotype's copies do not line up one-to-one with GRCh38, a cut between paralogs can strand sequence in a chunk without the copy it should align to.

### Most of the duplication error is in variant read-out, not in the graph

The standard way to call variants from a PGGB graph is `vg deconstruct` against the reference path [@hickey2020], followed by `vcfbub` to pop nested bubbles [@vcfbub] and `vcfwave` to realign alleles [@vcflib]. When paralogous copies are merged, the reference path itself loops through them, and deconstruction against one reference copy can assign a haplotype's variant to the wrong copy or nest hundreds of kilobases of variation under one bubble. We tested whether the errors lay in the graph or in this read-out with a caller that does not use snarls (E1; Methods). For each haplotype it takes the path's node occurrences shared with the GRCh38 path as anchors, picks for each looped node the reference visit that fits the haplotype's order with a heaviest colinear chain, and aligns the sequence between chained anchors to call SNVs, indels and sequence-resolved SVs.

On the six-haplotype 22q11.2 monolithic graph at `-p 98`, path-walk calling raised in-SD F1 from 0.868 (deconstruct) to 0.942, level with deconstruct on the chunked graph (0.946) (Fig. 2b; Table 5). The same held at HPRC's two graph settings, `-p 98 -k 311` (0.808 to 0.945, chunked 0.950) and `-p 95 -k 79` (0.812 to 0.947, chunked 0.946). At 17q21.31 the plain caller lost (0.699 against 0.789), because the GRCh38 stretches outside the chain went uncalled; an option that also calls those stretches from the haplotype's own traversal (`--refill-ends`) reached 0.976 against 0.917 for the chunked graph. We designed `--refill-ends` after seeing the 17q21.31 result, so 17q21.31 is in-sample for it and 22q11.2 and SMN1/SMN2 are the out-of-sample checks.

At 40 haplotypes the chunk advantage disappeared once both graphs were called by path-walk (E3c, post hoc). Across 22q11.2 and 17q21.31 at `-p 95 -k 79` and `-p 98 -k 311`, the median paired in-SD F1 difference between chunked and monolithic graphs was between -0.0020 and +0.0023, while path-walk beat deconstruct on the same chunked graphs by a median 0.015 to 0.098. The SD advantage of chunked graphs in the earlier sections is therefore an advantage under deconstruct calling.

Because both the caller and the truth place haplotype sequence on GRCh38 by alignment, part of this agreement could be circular. We therefore planted 500 paralog-specific variants (SNVs, indels and SVs) into copies of 22q11.2 SDs, rebuilt the monolithic graph and scored copy assignment against a truth known by construction. Path-walk placed 490 in the right copy, 5 in the wrong copy and missed 5; deconstruct placed 428, 54 and 18. In a second planted set at 17q21.31 (E3, 40 haplotypes, `-p 95 -k 79`), path-walk placed 489 of 500 correctly in both graph arms.

### HPRC release 2's released calls omit about half of the variants in some clinically studied duplications

We scored HPRC release 2's released PGGB VCF (`p98-k311`) for HG00673, HG00733 and HG002 against our assembly-derived truth at five SD-rich loci (E2; Table 6). Outside SDs the released calls scored F1 0.955 to 0.971 at 22q11.2, SMN1/SMN2 and 17q21.31. Inside SDs they scored 0.647 at 22q11.2, 0.638 at SMN1/SMN2 and 0.710 at 17q21.31, almost entirely from missed calls: in-SD recall was 0.505 and 0.529 at the first two. At 7q11.23 they scored 0.895. At 16p11.2 the released records scored 0.819, but filtering them with `vcfbub -a 10000` dropped F1 to 0.255, the bubble trap described below. These are six haplotypes from three people, scored against alignment-derived truth, so we describe the released calls as omitting variants that alignment detects, not as wrong.

Path-walk calling on the released graph (E1b) recovered most of what the VCF omitted. We streamed the released chromosome graphs, cut out each locus with the paths of GRCh38 and the three samples, and called them as above. At 22q11.2 in-SD recall rose from 0.51 to 0.985 (F1 0.960). At SMN2 the first version of the caller found none of the 65 truth variants, because one haplotype carried a large inverted block that a forward-strand-only anchoring step could not see; after we fixed that step, path-walk found all 65, against 56 in the released VCF. The fix was made after the diagnosis, so SMN2 is a post hoc result.

The released graph also merges paralogs. For every node of the released graph at each locus, we placed each traversal on GRCh38 through the release's own alignment of that haplotype and counted the loci one node's traversals reach (E2b, descriptive). In SD windows 0.69 (22q11.2) and 0.64 (17q21.31) of node sequence lay on nodes placed at two or more GRCh38 loci, against 0.007 and 0.0005 outside SDs. Merged paralogs and misplaced alignments would both produce this pattern, and the measurement cannot tell them apart.

### Path-walk panels genotype 22q11.2 duplications better in held-out people

Assembly-level calling only helps people whose assemblies are in the graph. Most people are genotyped from short reads against a panel of known haplotypes, for example with PanGenie [@pangenie]. We built one monolithic 22q11.2 graph from 20 HPRC samples (40 haplotypes, `-p 98 -s 10000 -k 47`), made two PanGenie panels from it, one from deconstruct calls and one from path-walk calls, and genotyped people whose assemblies were not in the graph, from 1000 Genomes 30x reads [@1kg], scoring against their own assembly-derived truth.

On development data with reads from the region only, the path-walk panel scored higher inside SDs in each of three comparisons (truvari F1 0.947 against 0.914 for HG00733, 0.942 against 0.909 for HG00673, and 0.951 against 0.917 for HG00733 on a second graph). An independent review of these results named three threats: reads from the region only, an index that ignored the rest of the genome, and truvari scoring that ignores genotype. We pre-registered a test that addressed all three (test 1; Methods): whole-genome reads, a genome-aware index, rtg vcfeval genotype-match F1 [@rtg; @krusche], ten new held-out people drawn by a seeded rule plus HG002 against GIAB Q100, and three kill rules. The claim would be dropped if the median in-SD gain was below 0.01, if the 95% bootstrap interval of the mean gain included zero, or if HG002 gained 0.005 or less.

Test 1 failed. The median gain was +0.037, but the bootstrap interval of the mean ran from -0.022 to +0.047 and HG002 lost 0.091, so two kill rules fired (Fig. 2c, grey). We dropped the claim and diagnosed the failure on the same development people without scoring anyone new. Eight of eleven people genotyped poorly even outside SDs, mostly on zygosity. PanGenie estimates read coverage from the largest peak of its histogram of graph k-mer counts, and for these people the peak was at 1. With an index that covered all of chr22, reads recruited from elsewhere on the chromosome appear to have hit graph k-mers once or twice and outnumbered the region's own k-mers. An index masked with N outside the region (plus its SD partners and every panel k-mer found elsewhere in GRCh38) moved the estimate to 25-38 for all 11 development people, and outside-SD genotype concordance to 0.970-0.987. We chose this fix on development data with the in-SD gains visible, which the second pre-registration states.

We then pre-registered test 2 with that single change, ten new people (two per 1000 Genomes superpopulation, drawn by the same seeded rule) and NA12878 against GIAB HG001 v4.2.1 [@wagner] in place of HG002, which had become a development person. Test 2 passed all three rules (Fig. 2c,d; Table 7). The path-walk panel had higher in-SD genotype-match F1 in all 11 people, with a median gain of +0.060 and a 95% bootstrap interval of the mean gain of +0.038 to +0.080. NA12878 gained +0.011 against a threshold of 0.005, a thin margin on 521 small-variant truth records, which came from fewer false positives (94 to 68) while recall fell slightly (0.910 to 0.889). Outside SDs the path-walk panel was 0.004 to 0.022 F1 worse in all 11 people, so the gain is specific to duplications and has a cost elsewhere.

### What did not help

Three further ideas did not hold up, and we report them because each is a natural next step for a reader.

*An orthology filter on the alignments (E3, pre-registered).* If merging arises because wfmash aligns a haplotype segment to a paralogous copy, removing alignments that join sequence far apart on GRCh38 should reduce it without partitioning. At 17q21.31 with 40 haplotypes, 6.6% of the `-p 95` alignment joined sequence more than 100 kb apart on GRCh38, which passed the pre-registered go/no-go threshold of 1%. A positional filter removed these alignments and lowered every haplotype's self-revisit share, but raised in-SD path-walk F1 by a median of only 0.004, against a pre-registered bar of 0.05 (spot-check replicate +0.006 against 0.035). We dropped the claim. A post hoc pattern explains part of the null: 13 of 40 haplotypes, all of the H1 MAPT haplotype, stayed collapsed (in-SD F1 0.60-0.68) in every monolithic `-p 95` arm and in the chunked graph, and 12 of the 13 recovered at `-p 98 -k 311`.

*An excess-copy map (E4, pre-registered).* We asked whether a map built only from HPRC's assembly-to-GRCh38 alignments, the share of haplotypes carrying two or more copies of each 10 kb window, would mark the windows where deconstruct calls disagree most with the truth. It did, narrowly: the stratified AUC was 0.710 against a bar of 0.70 (block-bootstrap interval 0.511-0.823; circular-shift p = 0.0005, the smallest attainable value). But the SD annotation alone scored 0.741, and the map did not separate from it (difference -0.030, interval -0.106 to 0.034). The map showed no sign of ranking path-walk errors (AUC 0.547, reported only).

*Sparsified mapping (E6).* As described above, `-x auto` saves CPU time but not memory.

### Two toolchain problems

The pinned PGGB build (commit 4225c6c, which we initially took for release v0.6.0) passes its default seqwish batch size `-B 10M` without parsing the suffix. Any input sequence longer than about 1 Mb then comes out under-collapsed: rerunning seqwish on the saved 22q11.2 alignments gave 12.5 Mb of node sequence with the default and 4.4 Mb with a numeric batch size. All SD-region and later builds in this study pass a numeric `-B`; the 1 Mb chr21 builds were unaffected.

`vcfbub -l 0 -a 100000`, the filter we first scored with, drops every site nested under a top-level bubble whose reference span exceeds 100 kb. When the reference path loops through collapsed paralogs, `vg deconstruct` can place hundreds of kilobases of nested variation under such a bubble. On the six-haplotype 22q11.2 monolithic graph at `-p 98`, F1 was 0.189 with `-a 100000` and 0.944 with `-a 10000`. PGGB sets no default for `-a`; we scored every graph with `-a 10000`, and the 16p11.2 result above shows that even that value can drop most calls at some loci. Drafts of upstream reports for both problems are in the repository.

## Discussion

Partitioning a PGGB build into zero-overlap chunks did not change the graph outside duplications by more than PGGB changes between two runs of the same input, and it cut peak memory by an order of magnitude on a chromosome arm at close to the monolithic CPU time. Where to cut did not matter in any comparison, so fixed windows of about 1 Mb are a sensible default, and the memory saving, not accuracy, is the reason to partition. At 100 haplotypes the sparse-mapping option saved time but not memory, so the two approaches address different limits and can be combined.

Inside duplications the picture was at first the reverse of what we expected: chunked graphs scored higher than monolithic ones. Path revisits showed that monolithic graphs merge paralogous copies, and it was tempting to conclude that cuts keep paralogs apart. Two designs built on that idea, grouping duplicated chunks and cutting between paralogs, made things worse or changed nothing. Calling each haplotype along its own path explained why. Once both graphs were read out by path-walk, chunked and monolithic graphs agreed within build noise at both loci and both HPRC settings. The paralogs are merged in the monolithic graph, but each haplotype's path still records which copy it came from; `vg deconstruct` against one looping reference path loses that information, and path-walk keeps it. The orthology filter (E3) fits the same picture: it removed cross-copy alignments and lowered self-revisits without improving the calls, because path-walk could already read the haplotypes correctly from the collapsed graph.

This matters for existing resources. HPRC release 2's released PGGB calls omit about half of the alignment-detectable variants inside the 22q11.2 and SMN1/SMN2 duplications in the three samples we could score, and re-calling the released graph by path-walk recovers most of them without rebuilding anything. The graph is not the bottleneck; the VCF is. For short-read genotyping, a PanGenie panel made by path-walk calling improved 22q11.2 SD genotyping in every one of 11 held-out people in a pre-registered test.

Dedicated SD genotypers take a different route. Locityper genotypes complex polymorphic genes from targeted haplotype sets [@locityper], and ctyper genotypes sequence-resolved copy-number variation of duplicated genes from pangenome alleles [@ctyper]. We did not compare against them, and a head-to-head test is the obvious next experiment. Path-walk calling is complementary: it improves the generic graph-to-VCF step that every downstream use of a PGGB graph relies on.

Several of our results are negative. We report the failed first genotyping test, the orthology filter and the paralog cut alongside the positive findings because each looked promising on development data. The first genotyping test is a cautionary example: its failure came from a coverage-estimation fault, not from the panels, and it would have been easy to explain away. Pre-registration made the failure visible and forced the fix to be tested on new people.

### Limitations

Most truth sets in this study are calls derived from HPRC's own assembly-to-GRCh38 alignments, and the callable filter drops 10 to 25% of SD sequence. Path-walk places haplotype sequence on GRCh38 by alignment too, so agreement between them could be partly circular. The planted-variant tests and the two GIAB benchmarks are the independent checks, and they are smaller: the planted variants are one build per locus, GIAB Q100 covers only part of the LCR22s, and NA12878's 521 in-SD records cover the SD sequence that short and linked reads could resolve.

Sample sizes are small where the questions are hardest. The assembly-level comparisons use three people, and the held-out genotyping result covers one locus, 22q11.2, with one panel graph. Plain path-walk lost at 17q21.31, and the end-refill option that fixed it was designed on that locus. The SMN2 result depends on a caller fix made after diagnosis. The masked index in test 2 was chosen with in-SD gains visible on development data, although it was then tested only on new people. Many cost results come from one replicate on shared runners, and the 20- and 40-haplotype monolithic arm builds left no record of why they failed. Our partitions are positional GRCh38 windows, whereas HPRC partitions by transitive homology from CHM13, so our results bear on HPRC's construction only indirectly; a reconstruction of HPRC's genome-wide partitioning (E2c) did not finish within a 6-hour runner job. All builds used one pinned PGGB image, which is not a tagged release.

## Conclusions

Partitioning PGGB builds into zero-overlap chunks is safe outside duplications and makes chromosome-scale builds fit in a few gigabytes per job; it should be chosen for memory, with cut placement left to convenience. Inside segmental duplications, monolithic PGGB graphs merge paralogs, but the variants are still recoverable from the haplotype paths. Calling by path-walk closes the gap to chunked graphs, recovers variants that HPRC release 2's released VCF omits, and gives PanGenie panels that genotype 22q11.2 duplications better in held-out people. We recommend reporting PGGB's run-to-run variation with any comparison of graphs, scoring duplicated regions with a small `vcfbub -a` or without bubble popping, and passing seqwish a numeric batch size.

## Methods

### Assemblies, reads and reference

Assemblies came from HPRC release 2 [@hprc2]. For each haplotype, the contig holding a region was found through the release's Minigraph-Cactus GRCh38 chains and extracted with remote `samtools faidx` [@samtools], so no whole assembly was downloaded. Records follow the PanSN naming convention [@pansn]. GRCh38 [@grch38] sequence came from Ensembl release 112. The pilot and the first tiers used both haplotypes of HG00673 and HG00733; scaling experiments added samples drawn at random (seed 1) from release 2 samples whose region lies on a single chain in both haplotypes, in nested sets so that smaller sets are contained in larger ones. Tier 4 and later added HG002 (the Q100 v1.1 assembly [@q100]). GRCh38 was added to every build, so a build of N haplotypes has N + 1 paths. Short reads were 1000 Genomes 30x NovaSeq CRAMs from the New York Genome Center [@1kg] (NA12878: ERR3239334). Sample lists for every experiment are committed in `pipeline/benchmark/`.

### Projecting cuts and building graphs

Each haplotype contig was aligned to the reference region with minimap2 2.28 (`-x asm5 -c --eqx`) [@minimap2] (mappy 2.31 in some stages). `project_chunks.py` keeps primary alignments with MAPQ of at least 20, groups them by contig and strand, and takes the colinear chain with the most aligned reference bases by dynamic programming. Each chunk boundary is projected through this chain, so adjacent chunks meet exactly on every haplotype, and every zero-overlap chunking was checked to concatenate back to the full haplotype sequence base for base.

All graphs were built with PGGB [@pggb] from the image `ghcr.io/pangenome/pggb@sha256:44f3563c5c3e2032c293fe309eed178b754021b07963ca4857e4ae5efda86474` (pggb commit 4225c6c, built 2026-07-24), which bundles wfmash d47b7e3, seqwish v0.7.11-35-gaab5bee, smoothxg v0.8.2-9-g0ea0470 and vg v1.71.0. Early tiers used `-p 90 -s 5000 -K 19 -k 29`; later tiers used PGGB's recommended human settings `-p 98 -s 10000 -k 47`, and E1, E3, E4 and E6 used HPRC release 2's settings `-p 98 -s 10000 -k 311` and `-p 95 -s 10000 -k 79` [@hprc2]. Every build from the SD regions on passed `-B 100000000` to seqwish. A monolithic build is one PGGB run over all haplotypes of a region; a chunked build is one PGGB run per chunk with identical parameters. Chunk graphs were joined by walking each haplotype across adjacent chunks (`seam_position`); a seam passes when every haplotype crosses it, and a joined graph passes when every path spells the same sequence as in the monolithic graph. `impg lace` [@impg] was used as a second joiner and in the `sdgroup` arm.

### Layouts

Hotspot cuts were boundaries of the haplotype blocks published at haploblocks.org, a resource with no associated publication; `hotspot_chunks.py` merges adjacent blocks shorter than a minimum size (300 kb or 50 kb on 1 Mb, 1 Mb on the arm). To check that these boundaries are recombination hotspots, we compared their distance to hotspots in five GRCh38 maps (HapMap phase II [@hapmap], three pyrho population maps [@spence] and the deCODE sex-averaged map [@kong]) with 1,000 random sets of positions [MISSING: citation for the stdpopsim catalogue from which the maps were taken]. Random layouts placed two cuts uniformly at random with chunks of at least 200 kb (seed 1). `sdgroup` linked windows0 chunks that share 10 kb or more of hits of at least 5 kb and 90% identity in a self-alignment of the region and built them as one job. `sdsplit` added one cut between two paralogous copies that windows0 had placed in one chunk; its control (`ctrl`) added a cut at the same offset from a chunk boundary in a chunk with no paralog pair (`paralog_cuts.py`).

### Graph comparison and path revisits

Graph size was measured as node count and total node sequence. `seam_metrics.py` places every node at the reference coordinate of the last GRCh38 node before it on any path and splits the node sequence in excess of the monolithic graph into a part within 10 kb of a cut and the rest. Agreement with the monolithic graph used truvari [@truvari] with the monolithic calls as the base. `path_revisits.py` counts, for each path, the bases it spells through a node it has already visited, and reports their share of the path length, pooled over paths.

### Truth sets and scoring

Truth calls for each haplotype were made from HPRC release 2's Winnowmap2 [@winnowmap2] alignments of each assembly to GRCh38 without alternate contigs, following the dipcall approach [@dipcall]: a reference base is callable when exactly one alignment of at least 50 kb with MAPQ of 5 or more covers it, and SNVs, insertions and deletions inside callable regions are read from the CIGAR string (`truth_calls.py`). HG002 was also scored against GIAB's HG002 Q100 v5.0q benchmark inside its benchmark regions [@q100; @hg002], and NA12878 against GIAB HG001 v4.2.1 [@wagner]. Calls were split by overlap with the GIAB v3.3 segmental duplication stratification [@giabstrat]. Assembly-level calls were scored per haplotype with truvari 5.5.0 [@truvari] (`--pick multi --refdist 500 --pctseq 0.7 --pctsize 0.7`, after left-alignment with bcftools norm [@samtools]); genotyping results were scored per person with rtg vcfeval in genotype-match mode [@rtg] inside the truth's callable regions.

### Variant calling

*Deconstruct.* `vg deconstruct -P GRCh38 -a` [@vg; @hickey2020], then `vcfbub -l 0 -a 10000` [@vcfbub] and `vcfwave` [@vcflib], split into one haploid VCF per haplotype. Earlier tiers used `-a 100000`; every SD-region graph was rescored with `-a 10000`.

*Path-walk.* `pathwalk_call.py` compares each haplotype path with the GRCh38 path directly. Shared node occurrences are anchors, and a node that GRCh38 visits k times gives k candidate anchors. A heaviest colinear chain picks one reference visit per anchor in the haplotype's order. Between chained anchors the two sequences are aligned, and differences are written as SNVs, indels and sequence-resolved SVs. No snarls are used and no bubbles are popped. Sequence before the first and after the last chained anchor is not called unless `--refill-ends` is set, in which case the GRCh38 stretches outside the chain are called from the haplotype's own traversal of the same nodes. After the SMN2 diagnosis, the anchoring step also searches the reverse strand.

*Released graph.* HPRC release 2's `p98-k311` chromosome graphs were streamed from S3 twice: the first pass kept segment lengths and the steps of the GRCh38 and sample paths, and the second kept the sequences and links of the nodes needed for a locus (`extract_locus.py`). The locus subgraph was then called by path-walk as above.

*Planted variants.* 500 paralog-specific variants (SNVs, indels and SVs) were inserted into one copy of SD pairs in assembly slices, the monolithic graph was rebuilt, and each caller's output was classified as right copy, wrong copy or missed against the planted positions.

### Held-out genotyping

The panel graph was one monolithic PGGB build (`-p 98 -s 10000 -k 47`) of GRCh38 chr22:18.6-21.5 Mb plus 40 haplotypes from 20 release 2 samples. Two panels were made from it, one from deconstruct calls and one from path-walk calls. Both were converted by the same script into the non-overlapping, phased, multi-allelic bubbles PanGenie requires (`heldout.py bubbles`): records that overlap or lie closer than 31 bp form one bubble, and each haplotype's allele is GRCh38 with that haplotype's records applied. Reads were recruited from every primary read of each person's CRAM in eight shards with BBDuk [@bbtools] (k = 31; a read was kept if it shared a 31-mer with the region, its 100 kb flanks or a panel allele, with k-mers seen more than 10 times elsewhere in GRCh38 removed from the recruiting set). PanGenie 4.2.1 [@pangenie] genotyped each person against each panel. In test 1 the index covered chr22 plus the 60 genomicSuperDups partner intervals of 22q11.2; in test 2 chr22 was masked with N outside chr22:18,400,001-21,700,000 and one record was added per candidate panel 31-mer found elsewhere in GRCh38 (481,878 records). Genotypes were mapped back to panel records and scored with vcfeval against each person's diploid truth.

### Pre-registration and statistics

Tests 1 and 2, E3 and E4 were each written down with their samples, metrics and kill rules and committed to the repository before the run; deviations were recorded afterwards in the same documents (Additional file 1). The primary metric of both genotyping tests was the per-person paired difference in in-SD vcfeval genotype-match F1, path-walk panel minus deconstruct panel. The 95% interval of the mean gain came from 10,000 bootstrap resamples of people (seed 20261130). Held-out people were drawn per superpopulation by sorting candidates by name, shuffling with a fixed seed (42), skipping development people and first-degree relatives, and taking the first two with all files online (`select_realistic2.py`). E3 compared a positional orthology filter on one shared PAF against the unfiltered build, by the median per-haplotype paired in-SD F1 difference with a people-bootstrap interval, plus planted-variant and outside-SD rules. E4 used the stratified ROC AUC of the excess-copy map for top-quartile error windows, a 50-window circular moving-block bootstrap and a circular-shift null of 2,000 shifts. E6 fixed its reading rules before its runs but is descriptive. Its reproducibility floors are graph edit distances per Mb between replicate builds, measured with pancat [@pancat] (`rs-pancat-compare`); these count node-boundary edits and are not an accuracy measure. Apart from these, no formal tests were run; descriptive comparisons with fewer than two replicates are marked as such in Additional file 1.

### Compute

Early tiers ran one build at a time on a 4-vCPU, 15 GB cloud machine; Tier 4 and later ran on GitHub-hosted runners (4 vCPU, 16 GB memory), one build per runner. CPU time and peak resident memory came from GNU `time -v`. The wall time of a chunked build is reported as the longest chunk, the wall time with one worker per chunk.

## Declarations

### Availability of data and materials

Code, workflows, result files and the write-ups of every experiment are at https://github.com/khoivd-dot/linear-scaling-pangenome-sv [MISSING: archived release and Zenodo DOI for the submitted version]. HPRC release 2 assemblies, alignments and graphs are available from the HPRC [@hprc2]; 1000 Genomes high-coverage reads from the International Genome Sample Resource [@1kg]; GIAB benchmarks from the NIST GIAB FTP site [@hg002; @wagner]. No new sequence data were generated.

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

<!-- generated by number_refs.py -->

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

<!-- tables.md (generated by docs/paper/ledger/tables.py) is inserted here by number_refs.py -->

## Additional files

**Additional file 1.** Experiment register: every stage in order with its question, design, replicate count, pre-registration status, deviations, result files and write-up (`docs/tiers/`, `docs/frontier/`). [MISSING: to be compiled as a PDF from the repository write-ups.]
