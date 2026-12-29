# Duplicated regions: what the other tools cost

Status: **29 December 2026. Locityper and ctyper have run on the 25 people of the main test, and Parascopy on ten development people. This page is about time, memory and output, and says nothing about how good a tool is.** It belongs to the [study of duplicated regions with short reads](FRONTIER_DUPLICATED_REGIONS.md). How Locityper does on the genes is [here](FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md), and what each tool is compared on is in the [scoring rules](FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-can-be-compared-with-each-other-tool).

## Locityper

**Locityper's main run is finished: all 25 people, every locus answered, in 11.6 hours on 4 processors for about $4. It covers 200 of the 211 genes that lie whole inside a window, in 58 of the 62 regions. All 11 genes it leaves out are *USP17L* copies in one region.**

[Locityper](https://doi.org/10.1038/s41588-025-02362-4) 1.8.2 picks the two haplotypes of a panel that fit a person's reads best, one locus at a time. It got the same 40 haplotypes as the PanGenie panels, so none of the test people is in it. The loci hold the ten genes of the three development regions, with up to 10 kb on each side. The reads are the public 30x files of Test 2's ten people without NA12878.

Two runs on three of these people came before, also without a failure. The table shows the rehearsal of the main test on 25 December 2026, on the kind of machine that the main test uses (4 processors, 32 GB). The job took 56 minutes. Times for a person are means of ten.

| Step | How often | Time | Processor time | Most memory |
|---|---|---|---|---|
| Counting the words of GRCh38 | once | 310 s | 1,233 s | 17.4 GB |
| Cutting out the loci | once | 18 s | 17 s | 0.7 GB |
| Finding similar places in GRCh38 | once | 47 s | 94 s | 13.5 GB |
| Locityper's database | once | 25 s | 47 s | 0.8 GB |
| Fetching the reads | per person | 127 s | 64 s | 0.2 GB |
| Read depth and errors | per person | 6 s | 7 s | 0.4 GB |
| Genotypes at seven loci | per person | 142 s | 234 s | 0.9 GB |

Fetching depends on the network and took between 54 and 275 seconds. In the genotype step, about 100 seconds go into reading: Locityper looks through all unmapped reads and short contigs, whatever the number of loci. That was measured in the second run. The rest is 9 to 11 seconds per 100 kb of loci. A machine with 16 GB is too small for counting the words.

### The main run

It ran on 27 December 2026 on one machine of the same kind and took 41,630 seconds. At $0.35 an hour that is $4.05; the estimate was $2.90 to $4.60. A first start on 26 December stopped before anybody was run, after 3,335 seconds. The [repair](#what-the-first-run-showed-and-the-repair) is below.

| Step | How often | Time | Processor time | Most memory |
|---|---|---|---|---|
| Loci and database, with the words of GRCh38 | once | 24 min | 53 min | 17.4 GB |
| Fetching the reads | per person | 99 s | 62 s | 0.2 GB |
| Read depth and errors | per person | 7 s | 7 s | 0.4 GB |
| Genotypes at 147 loci | per person | 23 min | 68 min | 4.4 GB |

All 3,675 answers are there, 25 people at 147 loci, and Locityper gave no warning. Reads came from 280 places with 15.1 Mb. The last step took about 45 minutes, because it counted spellings on one processor. It now uses all of them.

**What it covers, by the [same sets of regions](FRONTIER_DUPLICATED_REGIONS_SCORING.md) as the scores:**

| | Genes whole inside a window | Covered by Locityper | Regions with a covered gene |
|---|---|---|---|
| All 62 regions | 211 | 200 | 58 |
| The 60 random regions | 188 | 188 | 57 |
| The 6 regions with a disease gene | 35 | 24 | 3 |

- **The 11 genes left out are all *USP17L* copies**, in `chr4:8941476-9800170`, where GRCh38 repeats one gene many times beside a stretch of unknown bases. No panel haplotype could be cut out there. The region belongs to the disease set only, so the random set loses nothing.
- **Eight loci with 20 genes have fewer than 90% of the panel's haplotypes**, nine of the genes in random regions. The poorest are *FAM90A26* and *USP17L10* with 2 of 38, and *USP17L24* to *DEFB131A* with 6 of 38, all in that same region. Locityper chooses among few haplotypes there. At 103 of the 147 loci it had all of them.
- The panel has 32 to 40 haplotypes in a region, the same ones as the PanGenie panels.

### From two haplotypes to changes

Locityper names two haplotypes per locus. Its command `paf-vcf` lists how each differs from GRCh38, and `region_locityper.py calls` writes that as a genotype file which the [gene table](FRONTIER_DUPLICATED_REGIONS_SCORING.md#for-each-gene-right-copy-wrong-copy-missed-cannot-tell) can read. Three things follow:

- **It can report only what a panel haplotype has.** That is how the method works, and the gene table shows such changes apart.
- **It answers only at its loci.** It never puts a change into a similar copy outside its loci, such as a pseudogene. Its wrong copies are undercounted there.
- **Its quality is not PanGenie's.** Values went from 3 to 369, one for a whole locus. The limit is set by the same rule, on the ten development people of the rehearsal. No value on the list brings Locityper's wrong findings down to 5%, so [it gets no limit](FRONTIER_DUPLICATED_REGIONS_SCORING.md#locityper-on-the-same-people).

Nearly all changes now get the [spelling that all arms share](FRONTIER_DUPLICATED_REGIONS_SCORING.md#matching-one-spelling-for-all-arms): 255 of 13,181 kept Locityper's own in the rehearsal, 200 of them on chr15. In the first run it was 1,004 of 4,086, in the second 60 of 4,292. The step that checks the spelling was changed in between. In the main run 103,619 of 724,148 kept their own, 14%, and two thirds of those lie in three regions (`chr11:4217830-4341822`, `chr1:12780115-13393767`, `chr11:89570068-90117839`). In the genes this is 3.4% of the findings, 92% of these are wrong, and [three genes](FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md#why-the-share-of-wrong-findings-is-given-twice) hold most of them: some haplotypes there differ too much from GRCh38 to be aligned. On chr16 the loci and the 2,649 changes were the same in these two runs, and there the number fell from 468 to 17.

### What the first run showed, and the repair

1. **Panel haplotypes were lost on chr15.** A locus is cut where a haplotype has a 31-base word exactly once. Between the similar genes there, such words are rare, and only 19 to 28 of 40 haplotypes could be cut out. Locityper would have chosen from fewer haplotypes than PanGenie. Now a locus that keeps fewer than 90% is joined with its nearer neighbour, as long as both together stay within 300 kb. **In the second run and the rehearsal every locus kept 39 or 40 of 40.** The four loci on chr15 became two. Longer loci have a price: two whole haplotypes have to fit a longer stretch.
2. **Five genes reach beyond their region's window**: *HYDIN*, *ANAPC1*, *PROS1*, *NOX4* and *TLK2*. The first four are the only gene of their region, so Locityper has no result for those four regions. The program stopped at such a gene. It now leaves it out and names it. For the panels, a gene still counts if [at least 90% of it](FRONTIER_DUPLICATED_REGIONS_SCORING.md) lies inside the window; Locityper is compared on whole genes only. The three development regions have no such gene, so only a test on invented sequence covers this.
3. **Four regions hold 50,000 unknown bases of GRCh38**: `chr1:12780115-13393767`, `chr2:97005694-97643144`, `chr4:8941476-9800170` and `chr15:84045983-84596420`. Locityper drops every sequence with unknown bases. If a locus reaches across such a stretch, GRCh38 itself is dropped, and its changes can't be written down. This stopped the main test's first start, at a locus on chr4 that had been joined from *FAM90A26* to *USP17L30*. Now no locus in any region holds an unknown base: a locus ends before such a stretch, and genes on its two sides are never joined. If a joined locus keeps no haplotype at all, its parts are taken as they were. Genes that still have no locus are named in the result as not analysed. The repair was made before any result of Locityper's main run existed, and tested on invented sequence, where the old program stops with the same message.

Both limits, 90% and 300 kb, were set on 24 December 2026 without looking at any score.

One setting differs from the authors' default: reads are also fetched from the places in GRCh38 that look like the locus. For one person both ways were run. The time was nearly the same. The choice was too, at eight of nine loci in the first run and at all seven in the second.

### In the main test

If Locityper fails at a locus twice, the person still counts when at least nine of ten loci are done. The missing ones are "cannot tell", and their number is reported. The database is made once and used for everybody. Before the first person, the program now checks that every locus can be written as changes. If the preparation stops, its finished steps are kept. The program was stopped and restarted on invented data without losing a step or a person.

All numbers: [`region_tool_locityper.json`](../results/region_tool_locityper.json). Code: [`region_locityper.sh`](../../pipeline/benchmark/frontier/region_screen/region_locityper.sh) and [`region_locityper.py`](../../pipeline/benchmark/frontier/region_screen/region_locityper.py), with every package fixed in [`locityper.lock`](../../pipeline/benchmark/frontier/region_screen/locityper.lock).

## ctyper

**ctyper's answers can be read as changes on GRCh38, and none of the possible test people is in its database. It ran on all 25 people of the main test in 6.8 hours, for about $2.70, and covers 188 of 211 genes.**

[ctyper](https://doi.org/10.1038/s41588-025-02346-4) 1.2.0 names one allele of its database for every copy of a gene that a person has. It runs with the [database that its authors published](https://zenodo.org/records/16340156) (CC BY 4.0), so its result is labelled "as published". The other tools start from other people's genomes.

### The main run of ctyper

It ran on 28 December 2026 on one machine with 8 processors, two people at once, and took 24,484 seconds. At $0.40 an hour that is $2.72; the estimate was $2.60 to $2.90. Nobody failed, and all 1,550 files are there, one for every person and region.

| Step | How often | Time | Processor time | Most memory |
|---|---|---|---|---|
| Setup and the database's alleles in the 62 regions | once | 18 min | | |
| Fetching the reads | per person | 117 s | | |
| ctyper on 4 processors | per person | 27 min | 52 min | 9.3 GB |
| Changes on GRCh38 and totals | once | 13 min | | |

**What it covers:**

| | Genes whole inside a window | Covered by ctyper | Regions with a covered gene |
|---|---|---|---|
| All 62 regions | 211 | 188 | 50 |
| The 60 random regions | 188 | 167 | 49 |
| The 6 regions with a disease gene | 35 | 33 | 3 |

- **23 genes have no answer**, 21 of them in random regions, because the database holds less than half of each. They are named in the [numbers](../results/region_tool_ctyper.json). *DRD5* and *DEFB131A* are the two in a disease region. Four regions lie in both sets.
- **The database's gap is real.** I looked the 23 genes up in the published table. No allele of GRCh38 covers half of any of them, except in *PRAMEF4* and *PRAMEF11*, where the database marks it as a decoy and not as a gene.
- **86.1% of the bases that the database covers have two alleles,** 6.0% three or more, 4.7% one and 3.3% none. In `chr16:14687148-15398378` and `chr16:74328242-74556263` nearly a third have three or more. Changes there can't count as "right copy".
- **317 alleles have no usable place on GRCh38 in the published table,** beside 100,727 that have one. 300 of them are aligned to no base at all, the others to 108 at most. None is GRCh38's own, so no gene is lost through them. A person who gets one has one allele fewer at that place.
- 32,156 of 806,743 changes kept ctyper's own spelling, 4.0%.

### What the database holds

- **The bases are there.** The table of alleles aligns each one to GRCh38 and spells out every difference. In all 37 regions, 55,238 alleles with 3,148,567 differences, the bases that it gives for GRCh38 are right without exception. 240 alleles of the genome CHM13 were rebuilt from the table, and all 240 are in the published CHM13 letter for letter.
- **It does not cover every gene.** 112 of 120 genes of the main regions are covered, and 7 of 10 of the development regions. A gene of which it covers less than half is "not covered" and named. 1.4% of the bases of the covered genes lie outside the database, where the answer is "cannot tell". These are the 37 regions published on 24 December; the final list is [above](#the-main-run-of-ctyper).
- **It holds none of the 137 possible test people** and none of their known relatives. One of the ten development people is in it. That person gets no answer, and the other nine set the quality limit.

### From alleles to changes

`region_ctyper.py` puts each allele where it aligns to GRCh38. These rules were agreed with the scoring before any score:

| Alleles at a place | What it means |
|---|---|
| Two | the person's two sequences there |
| One | its changes count. What it lacks is "cannot tell", because the other copy may be gone or stand elsewhere |
| Three or more | all are reported, but the copy is open. Such changes are "cannot tell" and count as "found on any copy" |
| None | "cannot tell" |

- Several of ctyper's gene groups can cover one place. There the group with the longest GRCh38 allele answers.
- **Its quality is a percentage**: how many of the allele's 31-base words agree with the reads, for the poorer of the alleles. PanGenie's limits do not fit it. The [scoring rules](FRONTIER_DUPLICATED_REGIONS_SCORING.md) give it limits of its own.
- Its authors [advise against](https://github.com/ChaissonLab/Ctyper/tree/main/tools/Annotation/VCF) using changes derived this way in population studies, and note that choosing whole alleles gives single bases less exactly than aligned reads do. The comparison has to say so.
- Copy numbers are kept but not judged, since there is no truth for them here.

### What the rehearsal gave

It took 2.6 hours, about $1. Nine of the ten development people, in the three development regions. This is about the form of the answers and says nothing about how good they are.

| | chr15:43558938 | chr16:20411068 | chr22:23306926 |
|---|---|---|---|
| Genes covered | 5 of 5 | 2 of 3 | 0 of 2 |
| Bases with two alleles, of those in the database | 90.9% | 99.9% | |
| with three or more | 7.4% | 0.0% | |
| with one / with none | 1.6 / 0.1% | 0.1 / 0.0% | |
| Changes where two alleles stand | 4,373 | 3,787 | |
| of these, in ctyper's own spelling | 211 | 9 | |

*ACSM5*, *IGLL1* and *DRICH1* are not in the database and have no answer, as expected from [the table of alleles](../results/region_tool_ctyper.json). At the places with three or more alleles the copy stays open, so those changes can't count as "right copy".

The job was tested on invented data: with one person failing, with the machine stopped halfway, and with a test person in the database, where it has to stop.

All numbers: [`region_tool_ctyper.json`](../results/region_tool_ctyper.json). Code: [`region_ctyper.py`](../../pipeline/benchmark/frontier/region_screen/region_ctyper.py).

## Parascopy

**Parascopy ran on ten development people. In the main test, 62 regions and 25 people, it should cost $13 to $16, an estimate of 29 December 2026. Its fit on ten people is not good enough to use, so the main test fits it on 60 people outside the test.**

[Parascopy](https://doi.org/10.1038/s41467-022-30930-3) 1.19.2 gathers the reads of all copies of a gene and works out how many copies a person has, in total and of each one. It then calls changes for all copies together and, where it can, for each copy. To tell copies apart it uses positions where they differ in GRCh38. A fit on many people says which of these positions can be trusted. It ran on Test 2's ten people without NA12878, in the three development regions, with the authors' [table of similar places](https://doi.org/10.5281/zenodo.15019940).

| Step | How often | Time on 8 processors | Processor time | Most memory |
|---|---|---|---|---|
| Fetching slices of the reads | per person | 82 s | 135 s | 2.0 GB |
| Background depth, ten people | per person | 53 s each | 283 s each | 1.4 GB |
| Fit on ten people | once | 706 s | 1,657 s | 1.0 GB |
| Fit on 50 (the ten people five times) | once | 2,963 s | 6,848 s | 1.2 GB |
| Copy numbers with a ready fit | per person | 35 s | 77 s | 0.7 GB |
| Calls, ten people together | per person | 170 s each | 353 s each | 2.8 GB |

Calls for 50 people together were stopped after 60 minutes, unfinished, at 11.3 GB. One region uses one processor, so with three regions most of the machine was idle.

Only slices are fetched: the regions, the places like them, and the places where Parascopy measures depth, about 84 MB a person. For one person the whole file was read too. 142 of 145 copy number lines and 11,563 of 11,568 change lines were the same.

### Estimate for the main test

The final list of regions does not exist yet. A list drawn the same way has 64 regions with 27 Mb, 40 times the duplicated bases of the three development regions that Parascopy looks at, and 37 times their length.

| Step | People | Processor hours |
|---|---|---|
| Fetching slices of the reads | 85 | 13 |
| Background depth | 85 | 7 |
| Fit | 60 | 116 |
| Copy numbers with that fit | 25 | 27 |
| Calls | 25 | 124 |
| All | | 287 |

That is $14 at $0.20 an hour for four processors, and I would plan $17, because the processors are not always busy. The fit measured here skipped much of one region, so a complete one takes longer. One region uses one processor, and the largest should take about six hours. This replaces the estimate of 24 December for 37 regions.

**New estimate, 29 December 2026.** The fits take longer than that table says. The first 23 of the final list's 62 regions took 128 processor hours, and the longest took 10.4 hours instead of six. The other 39 should take about 89 more. The rehearsal showed that calling takes longer where a region has more copies, so the 25 people would need 220 to 380 processor hours, $11 to $19.

Most of that time went into one small sum, `logsumexp` from the library scipy, which spends about nine tenths of its time on general checks. [`quick_logsumexp.py`](../../pipeline/benchmark/frontier/region_screen/quick_logsumexp.py) does the same operations in the same order without them. 300,000 random rows gave the same result to the last bit, and so did all 35,328 lines of fits and calls in a job on invented data. No setting changed. With it, the other fits should cost about $2.50 and the 25 people $4 to $7.

**The check on real reads passed on 29 December 2026.** The rehearsal's three fits and ten people ran again on Google Cloud, and all 966,486 lines agree with the ones made with scipy's sum: every number, quality and genotype. In 564 lines the marks of a filter field stand in another order. Processor time fell from 11,222 to 4,923 seconds for the fits, and from 5,636 to 2,179 for the ten people.

The marks are words such as `NoComplReliable` and `FewReliable` for a doubtful stretch. Parascopy prints them in the order of a Python set, which changes each time Python starts. A first try of the check stopped at such a line. On invented data, scipy's own sum differs from itself in the same way and in nothing else, so the rule was changed before the second try: the order of the marks may differ, and nothing else. Python now always starts with the same value (`PYTHONHASHSEED=0`).

The 23 finished fits stay as they are. The main test uses the faster sum for the other 39 and for all 25 people.

### What the fit on ten people gives

The total copy number was given everywhere. The number of each copy was not:

| Region | Duplicated bases without a number for each copy | Genotypes that name a copy |
|---|---|---|
| chr15 (*CATSPER2*, *CKMT1A/B*, *STRC*) | 82% | 32% |
| chr16 (*ACSM2A/B*) | 0.5% | 99% |
| chr22 (*IGLL1*) | 10% | 63% |

Part of the cause is a setting. Parascopy asks for 50 people, and the limit was lowered to ten for this run. It counts only people with the usual number of copies, so one person with an extra copy was enough to skip a stretch. This happened in nine stretches. In the authors' five fits, each on about 500 people, 499 to 586 of 668 positions around *STRC* can be trusted, so more people should help. Those ready fits are not used in the main test, because they come from [almost all test people](FRONTIER_DUPLICATED_REGIONS_PEOPLE.md).

### In the main test

These choices were made on 25 December 2026, before anybody of the test was read:

- **The fit uses 60 people outside the test**, [drawn by a rule](FRONTIER_DUPLICATED_REGIONS_PEOPLE.md). The program stops if somebody is in both lists.
- **A stretch needs 30 people with the usual number of copies, not 50** (`--min-samples 30`). With 50 of 60, eleven people with another number would be enough to skip it. 30 is the number of people below which Parascopy warns that its results may be unstable. This is the only setting that is not the authors' default. The result will say how many stretches a limit of 10, 20, 40 or 50 would have skipped, and the limit stays as it is.
- **Each test person is called alone**, with the finished fit, as the other methods do it.
- **The region is made longer where one of its genes reaches beyond it**, up to the end of the study's window. The cost test did not do that, so it saw only part of *PPIP5K1*.
- **A stretch that Parascopy did not analyse is written down as such.** The gene table then says "cannot tell" there and not "missed". If the fit of a region fails twice, the region is treated like that and named. If that happens in more than one region in ten, the job stops.

First the same job runs on the three development regions, with the 60 people for the fit and the ten development people as if they were the test. The quality limit is set on those answers.

### How it names the copy

`variants.vcf.gz` has one line for each copy. `GT` is the genotype of the copy at that position, `PGT` the genotype of all copies together, and `pos2` lists the same position in the other copies. `variants_pooled.vcf.gz` has one line for all copies. So it fits both the gene table and "found on any copy".

All numbers: [`region_tool_parascopy.json`](../results/region_tool_parascopy.json). Code: [`region_parascopy.sh`](../../pipeline/benchmark/frontier/region_screen/region_parascopy.sh) and [`region_parascopy.py`](../../pipeline/benchmark/frontier/region_screen/region_parascopy.py), with every package fixed in [`parascopy.lock`](../../pipeline/benchmark/frontier/region_screen/parascopy.lock). The newest conda package is 1.19.0. It supplied the libraries and the authors' modified freebayes, and the program itself was the 1.19.2 source.
