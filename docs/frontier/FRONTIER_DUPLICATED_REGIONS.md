# Duplicated regions: which ones can short reads test?

Status: **draft of 24 December 2026. Khoa chose this direction that day (01:12 UTC). The screen's rule was merged before the screen ran. The panels of the three development regions are built. Nobody's reads have been opened for it. The design with its cost goes to Khoa before the main run.**

At SMN neither short nor long reads leave the graph export anything to win ([why](FRONTIER_GENE_LONG_READS_SCORING.md#recommendation-after-b07s-count)). At 22q11.2 path-walk was ahead inside duplications in all 11 people of [Test 2](FRONTIER_REALISTIC2.md). That is one region. A claim about duplicated regions in general needs several, named before anyone's result is seen. This page picks candidates with the public reference genome alone, for a few cents. SMN showed why that comes first: the genes had no word that tells them apart, and we found out only after building the graphs.

## The screen

PanGenie, the short-read genotyper of Test 2, works with 31-base words. A place where every word also occurs elsewhere in the genome gives it nothing to count.

1. Take GRCh38 without alternative contigs, and GIAB's v3.6 list of segmental duplications longer than 10 kb.
2. A **region** is a set of duplicated stretches with gaps of at most 100 kb between them, on chromosomes 1 to 22. It needs at least 100 kb of duplicated sequence. Regions longer than 5 Mb are listed but not used, because one graph of them would be too large.
3. For each region, count the **readable share**: the duplicated bases that lie under at least one 31-base word found once in the genome, on either strand.
4. A region **passes at 20% or more**. The same share is given for every protein-coding gene that is at least half duplicated.

**The rule is checked on places with a known answer.** 22q11.2 and *CYP2D6* have to pass, because short reads worked there. *SMN1* and *SMN2* have to fail. If one of the four comes out the other way, the rule does not separate good from bad places, and no region is chosen with it.

The 20% is a choice, made before any share was counted. Two copies that differ evenly at one base in 270 reach it: each difference makes 31 words unique, which cover 61 bases, or 23%.

**Limits.** The reference is one genome. A word that is unique in GRCh38 can be missing or repeated in other people, and at SMN this happens. Passing is therefore necessary and not sufficient. The second step repeats the count on the assembled copies of the graph panel's own people, before any graph is built. The share also says nothing about whether path-walk would win.

Code: [`region_screen/`](../../pipeline/benchmark/frontier/region_screen/).

## What the study asks

**Which method genotypes duplicated regions best from ordinary 30x short reads, and is a panel written by path-walk as good as the one that HPRC's route gives?** The second part first asked if path-walk beats the standard export. It [changed](FRONTIER_DUPLICATED_REGIONS_SCORING.md#why-the-main-comparison-changed) on 24 December 2026, before any read was opened, because HPRC's route turned out to be the stronger opponent. The gain over the standard export is still tested, as the second step. The answer is useful whichever method wins. These parts are a design in progress. Khoa approves it with its cost before the main run. How it is scored, and why nine random regions are too few, is in [FRONTIER_DUPLICATED_REGIONS_SCORING.md](FRONTIER_DUPLICATED_REGIONS_SCORING.md).

| Part | Plan |
|---|---|
| Regions | 3 for development, 30 drawn at random (raised from 9, which [are too few](FRONTIER_DUPLICATED_REGIONS_SCORING.md#how-large-the-study-has-to-be)) and 6 drawn among those with a disease gene ([lists](#the-draw)). 22q11.2 again as a repeat with new people. In all 33 random and development regions at least 16 of the 20 panel people have both assemblies in one piece ([check](FRONTIER_DUPLICATED_REGIONS_PANELS.md#result-of-step-1)). Half of the hardest regions failed that and were replaced, so the study does not speak for the most rearranged ones |
| People | About 50 of the [137 people](FRONTIER_DUPLICATED_REGIONS_PEOPLE.md) of HPRC Release 3 who have two assembled haplotypes and 1000 Genomes 30x reads, and no known relative in Release 2 or among people used before. How many of their assemblies are good enough is not known yet |
| Panel | Release 2 people only. Release 3 assemblies stay out of every panel and unopened at the target regions until the rules are fixed |
| Panel arms, all read by PanGenie | Standard export; the same without the 10 kb limit; path-walk; HPRC's published route (Minigraph-Cactus, no vcfwave) with the same people |
| Other tools | ctyper, Locityper, Parascopy and SDrecall, as far as their licence allows, their databases do not hold the test people, and they run within the budget. Each one that is left out is named with the reason |
| Report | F1 per region, and for each gene: right copy, wrong copy, missed, cannot tell |
| Size | With Test 2's spread between people (SD 3.7 points), 50 people can show a gain of 1.7 points in one region, or 2.8 by a cautious reading of that spread. The spread between regions is unknown, and it will limit the study more than the number of people. That is why the money goes into more regions and tools before more people |

**Cost, a first guess.** Reading a person's 30x file took 8 shards of 4 to 18 minutes on 4 processors in Test 2, so 2 to 10 processor hours per person for all regions together. That is about $0.10 to $0.50 per person at $0.05 per processor hour, or $5 to $25 for 50 people. The five panels of the other 34 regions should cost about $3 to $5, from the [measured time](FRONTIER_DUPLICATED_REGIONS_PANELS.md#time-memory-and-cost) of the three development regions. Of the other tools, ctyper took 0.86 processor hours for one person, about $5 for 50 people ([data](../results/gene_benchmark/tool_costs.json)), and Locityper should cost $3 to $4 for 25 people in the main test ([measured](FRONTIER_DUPLICATED_REGIONS_TOOLS.md#locityper)). Parascopy needs parameters fitted on many people outside the test, which adds reading. The estimate is made after the development people have run.

**To settle on development people first:**

- **The panel to beat is HPRC's route.** On the three development regions it keeps 98.8 to 100% of what differs from GRCh38 in the assemblies. Path-walk keeps 97.5 to 99.2% with its defaults and 100% with `--exact`, and our standard export 92.6 to 97.8% ([result](FRONTIER_DUPLICATED_REGIONS_PANELS.md#result-the-three-development-regions)). So path-walk will probably gain less over that route than over the standard export, and there may be no gain at all. No read has been opened yet.
- **The standard panel is weaker than it has to be.** Ours is PGGB, `vcfbub -a 10000` and vcfwave. HPRC's published PanGenie route starts from a Minigraph-Cactus graph and does not use vcfwave ([genotyping-pipelines](https://github.com/eblerjana/genotyping-pipelines)). Without that arm a win could be a win over a weak baseline. The 10 kb limit has already misled us once, [at SMN](FRONTIER_GENE_ARMS.md).
- **Another tool may do better than every panel.** ctyper ([Nature Genetics 2025](https://doi.org/10.1038/s41588-025-02346-4)) reads copy-number-variable genes from short reads. If it is clearly ahead, the choice of export matters less.
- **One variant can be split over many alleles.** How split alleles are matched has to be fixed before any result is seen, and results are reported by type and size.

**HPRC's rules** were read on 24 December 2026 ([summary](FRONTIER_LITERATURE.md#hprcs-rules-for-its-data)). The data are open, and no waiting period was found, but the pages do not name Release 3. HPRC recommends avoiding continental groups, so the test people are drawn and reported without them. Where a description is needed, it uses the population names of the 1000 Genomes Project.

## Result of the screen

**226 of 273 regions pass.** Together they hold 87 of the 113 million duplicated bases. All four places with a known answer came out as expected: 22q11.2 has a readable share of 24%, *CYP2D6* 62%, *SMN1* and *SMN2* 3%. All regions with their genes are in [`region_screen.json`](../results/region_screen.json).

| Readable share | Regions | Duplicated bases |
|---|---|---|
| under 20%, fail | 47 | 26.5 million |
| 20 to 40% | 55 | 33.7 million |
| 40 to 60% | 71 | 22.4 million |
| 60% or more | 100 | 30.5 million |

**The cutoff rules out places like SMN. It does not show that everything below it is hopeless.** Test 2's region was measured as one piece of 2.9 Mb. The screen also splits it, and its two largest duplicated blocks then have 17% and 10%, so they would fail alone. Path-walk's lead in Test 2 came from the whole. I keep the cutoff, because changing it now would mean choosing it after the result.

### Two corrections after the first run

1. ***CYP2D6* had no share at all.** Its copies are shorter than 10 kb and the list holds only longer ones. It is now measured on GIAB's list of all segmental duplications. The cutoff, the region list and the other three places did not change.
2. **The second run counted readable bases from outside the list of long duplications.** Some shares rose, one to 103%, which gave the mistake away. The program now counts only bases inside the list it divides by, and a test covers it. The shares are those of the first run again.

## The draw

A result for duplicated regions in general needs regions that nobody picked because they looked promising. They are therefore drawn. A region can be drawn if it passes, is at most 1.5 Mb long and has a protein-coding gene that is at least half duplicated. 22q11.2 and 17q21.31 are left out, because the project has worked on them. This leaves 35, 44 and 63 regions in the three groups. They are put in a random order with seed 42, the project's usual one, and no other seed was tried. The first of each group is for development, and the next ten are for the main test. The first plan had three; the table shows those, and the rest are in the result file in the same order. A region that fails the next check is replaced by the next one of its group.

| Group | Region (GRCh38) | Length | Readable | Genes that are at least half duplicated |
|---|---|---|---|---|
| 20 to 40% | chr15:43558938-43749512 | 190 kb | 31% | *CATSPER2*, *CKMT1A*, *CKMT1B*, *PPIP5K1*, *STRC* |
| 20 to 40% | chr16:18073544-18931063 | 857 kb | 25% | *NOMO2*, *NPIPA8*, *NPIPA9*, *SMG1* |
| 20 to 40% | chr14:18862645-19987693 | 1125 kb | 28% | *OR11H2*, *OR4K15*, *OR4M1*, *OR4N2*, *OR4Q3* and others |
| 20 to 40% | chr18:10028-131692 | 121 kb | 38% | *TUBB8B* |
| 40 to 60% | chr16:20411068-20607534 | 196 kb | 56% | *ACSM2A*, *ACSM2B*, *ACSM5* |
| 40 to 60% | chr12:31042402-31201044 | 158 kb | 59% | *DDX11* |
| 40 to 60% | chr16:29035180-29638675 | 603 kb | 42% | *BOLA2*, *BOLA2-SMG1P6*, *NPIPB11*, *NPIPB12*, *SLX1B* and others |
| 40 to 60% | chr2:113283971-113672162 | 388 kb | 49% | *FOXD4L1*, *RABL2A*, *ZNG1B* |
| 60% or more | chr22:23306926-23644932 | 338 kb | 83% | *DRICH1*, *IGLL1* |
| 60% or more | chr16:87856140-88277048 | 420 kb | 76% | *CA5A* |
| 60% or more | chr3:129999066-130212775 | 213 kb | 62% | *ALG1L2* |
| 60% or more | chr1:202368480-202646058 | 277 kb | 80% | *PPP1R12B* |

The draw was written after the shares were known and before any graph, assembly or read of these regions was looked at.

### A second set: regions with a disease gene

A random draw speaks for duplicated regions in general, but many of them hold no gene that matters to a patient. A second, separate set therefore holds only regions with a gene that ClinVar's gene table names as the cause of a disease, leaving out traits, blood groups and risk factors ([table of 24 December 2026](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/gene_condition_source_id)). The gene itself has to be readable at 20% or more. The order again comes from seed 42, and the first two of each group that are not in the first set are taken. The two sets are reported apart.

| Group | Region (GRCh38) | Length | Readable | Disease genes and their readable share |
|---|---|---|---|---|
| 20 to 40% | chr16:70811384-71168670 | 357 kb | 29% | *HYDIN* (29%) |
| 20 to 40% | chr2:111252926-111615296 | 362 kb | 31% | *ANAPC1* (40%) |
| 40 to 60% | chr1:1464080-1752193 | 288 kb | 56% | *ATAD3A* (68%) |
| 40 to 60% | chr1:161442834-161677104 | 234 kb | 40% | *FCGR2A* (62%), *FCGR2B* (33%), *FCGR3A* (62%) |
| 60% or more | chr4:8941476-9800170 | 858 kb | 61% | *DRD5* (93%) |
| 60% or more | chr3:93808617-93932902 | 124 kb | 86% | *PROS1* (89%) |

Four regions of the first set hold disease genes as well (*STRC*, *DDX11*, *CA5A*, *IGLL1*). For comparison, some genes outside both sets: *PMS2* 50%, *HBA1* 25%, *HBA2* 33%, *CYP21A2* 42%, *NCF1* 18%, *C4A* 3%. The *HBA* and *CYP21A2* copies are too short for the region rule and are measured on the list of all duplications, like *CYP2D6*. *PMS2* is therefore 50% here and 49% in the table of regions.

**Next check, on the graph panel's own people (Release 2 assemblies):** both haplotypes cross the region without a gap in enough people to build a graph, and the readable share stays at 20% or more when the words are counted over their assembled copies.
