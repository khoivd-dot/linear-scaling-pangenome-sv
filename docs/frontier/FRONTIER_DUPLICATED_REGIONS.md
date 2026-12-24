# Duplicated regions: which ones can short reads test?

Status: **draft of 24 December 2026. The screen's rule was merged before the screen ran. The study it prepares needs Khoa's choice first.**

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

## What the study would ask

Does a panel written by path-walk genotype duplicated regions better than the standard export, from ordinary 30x short reads? The parts below are a sketch. They become a design with a cost once Khoa has chosen this direction and the screen has run.

| Part | Sketch |
|---|---|
| Regions | 22q11.2 again as a repeat with new people, and several new regions as the main test |
| People | Up to 145 people of HPRC Release 3 who are not in Release 2, with two assembled haplotypes and 1000 Genomes 30x reads. The number that is usable is not known yet |
| Panel | Release 2 people only. Release 3 assemblies stay out of every panel and unopened at the target regions until the rules are fixed |
| Size | With Test 2's spread between people (SD 3.7 points), 50 people can show a gain of 1.7 points in one region, or 2.8 by a cautious reading of that spread. The spread between regions is unknown, and it will limit the study more than the number of people |

**Three weak points to settle on development people first:**

- **The standard panel may be weaker than it has to be.** Ours is PGGB, `vcfbub -a 10000` and vcfwave. HPRC's published PanGenie route starts from a Minigraph-Cactus graph and does not use vcfwave ([genotyping-pipelines](https://github.com/eblerjana/genotyping-pipelines)). A third arm should follow that route with the same people, or a win could be a win over a weak baseline. The 10 kb limit has already misled us once, [at SMN](FRONTIER_GENE_ARMS.md).
- **Another tool may do better than either panel.** ctyper ([Nature Genetics 2025](https://doi.org/10.1038/s41588-025-02346-4)), Locityper and Parascopy read copy-number-variable genes from short reads. If one of them is clearly ahead, the choice of export matters less.
- **One variant can be split over many alleles.** How split alleles are matched has to be fixed before any result is seen, and results are to be reported by type and size.

HPRC's terms for using Release 3 have to be read before anything is published. The page cannot be opened from the project's machines.

## Result of the screen

**First run, 24 December 2026: the check was not complete.** 22q11.2 passed (24%) and both SMN genes failed (3%), as expected. *CYP2D6* had no share at all, because its copies are shorter than 10 kb and the list holds only longer ones. That was a mistake in the rule, not a finding about the gene. By the rule no region may be chosen from this run.

**Correction, made after seeing that run:** *CYP2D6* is measured on GIAB's list of all segmental duplications. The cutoff, the region list and the other three places stay as they were.
