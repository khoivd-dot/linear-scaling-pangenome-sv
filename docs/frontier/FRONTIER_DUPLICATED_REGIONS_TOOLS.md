# Duplicated regions: what the other tools cost

Status: **24 December 2026. Locityper has run on three development people. This page is about time, memory and output, and says nothing about how good a tool is.** It belongs to the [study of duplicated regions with short reads](FRONTIER_DUPLICATED_REGIONS.md). What each tool will be compared on is in the [scoring rules](FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-can-be-compared-with-each-other-tool). ctyper was measured [before](../results/gene_benchmark/tool_costs.json).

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
