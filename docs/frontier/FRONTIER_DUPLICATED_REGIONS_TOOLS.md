# Duplicated regions: what the other tools cost

Status: **24 December 2026. Locityper has run on three development people and Parascopy on ten. This page is about time, memory and output, and says nothing about how good a tool is.** It belongs to the [study of duplicated regions with short reads](FRONTIER_DUPLICATED_REGIONS.md). What each tool will be compared on is in the [scoring rules](FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-can-be-compared-with-each-other-tool). ctyper was measured [before](../results/gene_benchmark/tool_costs.json).

## Locityper

**Locityper ran without a failure, and 50 people in all 37 regions should cost about $3.30, an estimate. Its loci had to be repaired after this run, and a second run has to confirm the repair.**

[Locityper](https://doi.org/10.1038/s41588-025-02362-4) 1.8.2 picks the two haplotypes of a panel that fit a person's reads best, one locus at a time. It got the same 40 haplotypes as the PanGenie panels, so none of the test people is in it. The loci are the ten genes of the three development regions, with up to 10 kb on each side. Two genes that touch are one locus, which makes nine. The reads are the public 30x files of three of Test 2's ten people.

All nine loci were answered for all three people. The whole job took 18 minutes on 8 processors, about $0.13.

| Step | How often | Time | Processor time | Most memory |
|---|---|---|---|---|
| Counting the words of GRCh38 | once | 157 s | 1,244 s | 17.3 GB |
| Cutting out the loci | once | 16 s | 16 s | 0.7 GB |
| Finding similar places in GRCh38 | once | 43 s | 94 s | 13.5 GB |
| Locityper's database | once | 15 s | 44 s | 0.5 GB |
| Fetching the reads | per person | 73 s | 67 s | 0.1 GB |
| Read depth and errors | per person | 7 s | 6 s | 0.3 GB |
| Genotypes at nine loci | per person | 119 s | 200 s | 0.9 GB |

Of the 119 seconds, 97 go into reading: Locityper looks through all unmapped reads and short contigs, whatever the number of loci. The nine loci themselves take 21 seconds.

### Estimate for the main test

The 37 regions have 130 genes in 120 loci of 5.6 Mb together. At 7 seconds per 100 kb of locus, a person takes 9.5 minutes, and what is done once 14 minutes. At $0.40 an hour that is about $1.70 for 25 people and $3.30 for 50, in 8 hours on one machine.

I would plan $7 for 50 people. The time is scaled by length from loci of at most 60 kb, while 12 of the 120 are longer than 100 kb and the longest has 272 kb. The repair below also makes some loci longer. The panel sequences of the other 34 regions are part of the [panels' cost](FRONTIER_DUPLICATED_REGIONS_PANELS.md#time-memory-and-cost) and not counted here.

### From two haplotypes to changes

Locityper names two haplotypes per locus. Its command `paf-vcf` lists how each differs from GRCh38, and `region_locityper.py calls` writes that as a genotype file which the [gene table](FRONTIER_DUPLICATED_REGIONS_SCORING.md#for-each-gene-right-copy-wrong-copy-missed-cannot-tell) can read. Three things follow:

- **It can report only what a panel haplotype has.** That is how the method works, and the gene table shows such changes apart.
- **It answers only at its loci.** It never puts a change into a similar copy outside its loci, such as a pseudogene. Its wrong copies are undercounted there.
- **Its quality is not PanGenie's.** Values go into the hundreds, so its quality limit needs its own list of values to try, fixed before any score.

About a quarter of the changes (1,004 of 4,086, on chr15 and chr16) kept Locityper's spelling, because the step that gives [all arms one spelling](FRONTIER_DUPLICATED_REGIONS_SCORING.md#matching-one-spelling-for-all-arms) could not confirm its own. They are the same sequence, but may match the truth less well. The reason is not known yet and has to be found before a gene table is made.

### What the run showed, and the repair

1. **Panel haplotypes were lost on chr15.** A locus is cut where a haplotype has a 31-base word exactly once. Between the similar genes there, such words are rare, and only 19 to 28 of 40 haplotypes could be cut out. The other two regions kept 39 or 40. Locityper would have chosen from fewer haplotypes than PanGenie. Now a locus that keeps fewer than 90% is joined with its nearer neighbour, as long as both together stay within 300 kb. Longer loci have a price: two whole haplotypes have to fit a longer stretch.
2. **Three genes reach beyond their region's window**: *HYDIN*, *ANAPC1* and *PROS1*. The program stopped at such a gene. It now leaves it out and names it, as the gene table does.

Both limits, 90% and 300 kb, were set on 24 December 2026 without looking at any score. The repair is tested on invented sequence only.

One setting differs from the authors' default: reads are also fetched from the places in GRCh38 that look like the locus. For one person both ways were run. The time was the same, and eight of nine choices were too.

All numbers: [`region_tool_locityper.json`](../results/region_tool_locityper.json). Code: [`region_locityper.sh`](../../pipeline/benchmark/frontier/region_screen/region_locityper.sh) and [`region_locityper.py`](../../pipeline/benchmark/frontier/region_screen/region_locityper.py), with every package fixed in [`locityper.lock`](../../pipeline/benchmark/frontier/region_screen/locityper.lock).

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
