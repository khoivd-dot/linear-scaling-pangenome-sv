# Duplicated regions: what the other tools cost

Status: **25 December 2026. Locityper has run on three development people, twice, and Parascopy on ten. This page is about time, memory and output, and says nothing about how good a tool is.** It belongs to the [study of duplicated regions with short reads](FRONTIER_DUPLICATED_REGIONS.md). What each tool will be compared on is in the [scoring rules](FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-can-be-compared-with-each-other-tool). ctyper has run on one person, whom its database holds.

## Locityper

**Locityper ran twice without a failure. The second run, on 25 December 2026, confirms the repair of its loci. The main test, about 64 regions and 25 people, should cost $3 to $4, an estimate.**

[Locityper](https://doi.org/10.1038/s41588-025-02362-4) 1.8.2 picks the two haplotypes of a panel that fit a person's reads best, one locus at a time. It got the same 40 haplotypes as the PanGenie panels, so none of the test people is in it. The loci hold the ten genes of the three development regions, with up to 10 kb on each side. The reads are the public 30x files of three of Test 2's ten people.

Every locus was answered for all three people in both runs. The table shows the second run, on the kind of machine that the main test uses (4 processors, 32 GB). The job took 23 minutes.

| Step | How often | Time | Processor time | Most memory |
|---|---|---|---|---|
| Counting the words of GRCh38 | once | 314 s | 1,245 s | 17.4 GB |
| Cutting out the loci | once | 16 s | 17 s | 0.7 GB |
| Finding similar places in GRCh38 | once | 48 s | 94 s | 13.5 GB |
| Locityper's database | once | 23 s | 45 s | 0.8 GB |
| Fetching the reads | per person | 94 s | 57 s | 0.1 GB |
| Read depth and errors | per person | 6 s | 7 s | 0.3 GB |
| Genotypes at seven loci | per person | 137 s | 227 s | 0.8 GB |

Of the 137 seconds, 100 go into reading: Locityper looks through all unmapped reads and short contigs, whatever the number of loci. The loci themselves take 36 seconds, or 9 seconds per 100 kb. The first run, on 8 processors, took 119 seconds for this step. A machine with 16 GB is too small for counting the words.

### Estimate for the main test

The final list of regions does not exist yet. A list drawn the same way, without the checks that are still to come, has 64 regions with about 260 genes in 10 Mb of loci. If all loci of a region had to be joined, it would be 16 Mb. A person then takes 19 to 27 minutes, and what is done once about half an hour. For 25 people that is 8 to 12 hours on one machine, or $2.90 to $4.20 at $0.35 an hour.

Joined loci cost no more per base: the two on chr15, 100 and 77 kb long, took under 8 seconds per 100 kb. Longer ones have not been measured, and the limit is 300 kb. The panel sequences are part of the [panels' cost](FRONTIER_DUPLICATED_REGIONS_PANELS.md#time-memory-and-cost) and not counted here. This replaces the estimate of 24 December for 37 regions.

### From two haplotypes to changes

Locityper names two haplotypes per locus. Its command `paf-vcf` lists how each differs from GRCh38, and `region_locityper.py calls` writes that as a genotype file which the [gene table](FRONTIER_DUPLICATED_REGIONS_SCORING.md#for-each-gene-right-copy-wrong-copy-missed-cannot-tell) can read. Three things follow:

- **It can report only what a panel haplotype has.** That is how the method works, and the gene table shows such changes apart.
- **It answers only at its loci.** It never puts a change into a similar copy outside its loci, such as a pseudogene. Its wrong copies are undercounted there.
- **Its quality is not PanGenie's.** Values went from 3 to 369, one for a whole locus. The limit is set by the same rule on the development people, which needs all ten of them and not only these three.

Nearly all changes now get the [spelling that all arms share](FRONTIER_DUPLICATED_REGIONS_SCORING.md#matching-one-spelling-for-all-arms): 60 of 4,292 kept Locityper's own, against 1,004 of 4,086 in the first run. The step that checks the spelling was changed in between. On chr16 the loci and the 2,649 changes were the same in both runs, and there the number fell from 468 to 17.

### What the first run showed, and the repair

1. **Panel haplotypes were lost on chr15.** A locus is cut where a haplotype has a 31-base word exactly once. Between the similar genes there, such words are rare, and only 19 to 28 of 40 haplotypes could be cut out. Locityper would have chosen from fewer haplotypes than PanGenie. Now a locus that keeps fewer than 90% is joined with its nearer neighbour, as long as both together stay within 300 kb. **In the second run every locus kept 39 or 40 of 40.** The four loci on chr15 became two. Longer loci have a price: two whole haplotypes have to fit a longer stretch.
2. **Three genes reach beyond their region's window**: *HYDIN*, *ANAPC1* and *PROS1*. The program stopped at such a gene. It now leaves it out and names it, as the gene table does. The three development regions have no such gene, so only a test on invented sequence covers this.

Both limits, 90% and 300 kb, were set on 24 December 2026 without looking at any score.

One setting differs from the authors' default: reads are also fetched from the places in GRCh38 that look like the locus. For one person both ways were run. The time was nearly the same. The choice was too, at eight of nine loci in the first run and at all seven in the second.

### In the main test

If Locityper fails at a locus twice, the person still counts when at least nine of ten loci are done. The missing ones are "cannot tell", and their number is reported. The database is made once and used for everybody. The program was stopped and restarted on invented data without losing a person.

All numbers: [`region_tool_locityper.json`](../results/region_tool_locityper.json). Code: [`region_locityper.sh`](../../pipeline/benchmark/frontier/region_screen/region_locityper.sh) and [`region_locityper.py`](../../pipeline/benchmark/frontier/region_screen/region_locityper.py), with every package fixed in [`locityper.lock`](../../pipeline/benchmark/frontier/region_screen/locityper.lock).

## ctyper

**ctyper's answers can be read as changes on GRCh38, and none of the possible test people is in its database. 25 people should cost about $3, an estimate.**

[ctyper](https://doi.org/10.1038/s41588-025-02346-4) 1.2.0 names one allele of its database for every copy of a gene that a person has. It runs with the [database that its authors published](https://zenodo.org/records/16340156) (CC BY 4.0), so its result is labelled "as published". The other tools start from other people's genomes.

### What the database holds

- **The bases are there.** The table of alleles aligns each one to GRCh38 and spells out every difference. In all 37 regions, 55,238 alleles with 3,148,567 differences, the bases that it gives for GRCh38 are right without exception. 240 alleles of the genome CHM13 were rebuilt from the table, and all 240 are in the published CHM13 letter for letter.
- **It does not cover every gene.** 112 of 120 genes of the main regions are covered, and 7 of 10 of the development regions. A gene of which it covers less than half is "not covered" and named. 1.4% of the bases of the covered genes lie outside the database, where the answer is "cannot tell". The final list of regions will change these numbers a little.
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

### Estimate for the main test

One person took 27 minutes on 4 processors, 4 more to fetch the reads, and 9.1 GB ([data](../results/gene_benchmark/tool_costs.json)). With two people at once on 8 processors, 25 people take 7 to 8 hours and cost $2.80 to $3.20. Two at once have not been measured. ctyper reads all of its genes for everybody, so the number of regions does not matter.

The job was tested on invented data: with one person failing, with the machine stopped halfway, and with a test person in the database, where it has to stop.

All numbers: [`region_tool_ctyper.json`](../results/region_tool_ctyper.json). Code: [`region_ctyper.py`](../../pipeline/benchmark/frontier/region_screen/region_ctyper.py).

## Parascopy

**Parascopy ran, and 50 people in all 37 regions should cost about $16, an estimate. Its fit on ten people is not good enough to use, so the main test needs a fit on well over 50 people outside the test.**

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

| People | Processor hours | Hours on 8 processors | Cost at $0.40 an hour |
|---|---|---|---|
| 25 | 202 | 25 | $10 |
| 50 | 314 | 39 | $16 |

Both rows include reading and fitting 50 other people. The three regions are scaled up by their duplicated bases, 26 times. Scaled by length, 22 times, 50 people cost $14.

I would plan $30 for 50 people. A fit on 100 people adds about $4.50. The fit measured here skipped much of one region, so a complete one takes longer. The time of the calls is scaled from ten people and was never measured for 50. The largest region has 2.7 times the duplicated bases of the three development regions together and runs on one processor, so the people have to be split over several runs.

### What the fit on ten people gives

The total copy number was given everywhere. The number of each copy was not:

| Region | Duplicated bases without a number for each copy | Genotypes that name a copy |
|---|---|---|
| chr15 (*CATSPER2*, *CKMT1A/B*, *STRC*) | 82% | 32% |
| chr16 (*ACSM2A/B*) | 0.5% | 99% |
| chr22 (*IGLL1*) | 10% | 63% |

Part of the cause is a setting. Parascopy asks for 50 people, and the limit was lowered to ten for this run. It counts only people with the usual number of copies, so one person with an extra copy was enough to skip a stretch. This happened in nine stretches. In the authors' five fits, each on about 500 people, 499 to 586 of 668 positions around *STRC* can be trusted, so more people should help. Those ready fits are not used in the main test, because they come from [almost all test people](FRONTIER_DUPLICATED_REGIONS_PEOPLE.md).

### How it names the copy

`variants.vcf.gz` has one line for each copy. `GT` is the genotype of the copy at that position, `PGT` the genotype of all copies together, and `pos2` lists the same position in the other copies. `variants_pooled.vcf.gz` has one line for all copies. So it fits both the gene table and "found on any copy".

All numbers: [`region_tool_parascopy.json`](../results/region_tool_parascopy.json). The newest conda package is 1.19.0. It supplied the libraries and the authors' modified freebayes, and the program itself was the 1.19.2 source.
