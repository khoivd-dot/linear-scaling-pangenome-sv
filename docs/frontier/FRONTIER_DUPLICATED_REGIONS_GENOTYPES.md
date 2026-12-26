# Duplicated regions: ten development people, five panels

Status: **rules written on 24 December 2026, before any read of these regions was opened. The reads were genotyped the same day. The rule picks path-walk with `--exact` for the main test ([result](#result-so-far)).** This page belongs to the [study of duplicated regions with short reads](FRONTIER_DUPLICATED_REGIONS.md). The [panels](FRONTIER_DUPLICATED_REGIONS_PANELS.md) of the three development regions exist. Here PanGenie reads them with real people for the first time.

The run has three jobs. It decides which version of path-walk the main test uses. It tests the route from reads to score before that route is used on anyone new. And it measures what a person and a region cost. It is not a result about path-walk: the regions and people are for development, and three regions are too few.

## Which path-walk goes on: the rule

Path-walk's defaults have two known record faults, and `--exact` repairs both ([panels](FRONTIER_DUPLICATED_REGIONS_PANELS.md#result-the-three-development-regions)). That was known before any read, so `--exact` is what I expect to use. The defaults stay only if they genotype clearly better:

1. For each person and region, the F1 against the person's own assemblies, scored with the [one spelling for all arms](FRONTIER_DUPLICATED_REGIONS_SCORING.md#matching-one-spelling-for-all-arms), on duplicated bases, for people with at least 20 truth records there. A run that fails twice counts as 0.
2. The mean over people gives one value for each region and version. The mean of the three regions gives one value for each version.
3. **`--exact` becomes the path-walk arm, unless the defaults are more than 0.5 points higher on average and also higher in at least two of the three regions.**

- **The choice holds for all other regions**: the random ones, those with a disease gene, and 22q11.2 with new people. The version that is not chosen is not run there.
- It rests on the F1 against the truth alone, never on the gain over another panel. Choosing the version with the larger gain over HPRC's route would favour path-walk in the main comparison.
- No third version and no other setting is tried on these reads. If the spelling check of the scoring rules fails, that route is repaired first, and the choice is made afterwards by the same rule.
- 0.5 points is what the scoring rules allow two arms to differ when they are given the same haplotypes. A smaller difference could come from the spelling.
- [Test 2](FRONTIER_REALISTIC2.md) used the defaults, and its result stands.

`region_genotypes.py choose` applies the rule to the table of the scoring program.

## People and reads

**People:** the ten new people of [Test 2](FRONTIER_REALISTIC2.md) ([list](../../pipeline/benchmark/tier4/haps_realistic2.tsv)), without NA12878, who has no truth in most duplicated bases. None is in the panel. Their Release 2 assemblies and reads have been used in this project before. No Release 3 person and no candidate for the main test is touched.

**Reads:** each person's whole 30x file from the 1000 Genomes Project, handled as in Test 2 (`realistic_shard.sh`), but copied to the disk first. A read is kept if it shares a 31-base word with a region or a panel allele, unless that word occurs more than ten times elsewhere in GRCh38. Two things differ from Test 2:

- **All regions of the study are read out in one pass.** For the 34 regions that have no panel yet, the words of GRCh38's window are used. Then each region gets its own reads, by its own words. So the pass costs what it will cost in the main test, except for the panel alleles of those regions. Reads of the 34 regions are counted and deleted. Nothing is genotyped there.
- **A region's reads do not depend on which other regions run with it.** The words are chosen for each region alone, and "elsewhere" means everything outside its own window.

**Genotypes:** PanGenie 4.2.1, the same image as in Test 2, once for each person, region and panel. Its reference is the region's window in a chromosome of N, together with every word of the region or its panels that occurs elsewhere in GRCh38. PanGenie then treats those words as not unique. This is Test 2's index without its 100 kb on each side, which the list of words makes unnecessary.

A run that fails is repeated once.

## Truth and score

The truth is Test 2's: HPRC's alignments of each person's two Release 2 haplotypes to GRCh38, read by [`truth_calls.py`](../../pipeline/benchmark/tier3/truth_calls.py). Duplicated bases are those of GIAB's list v3.6.

- **The score that counts** comes from the [scoring program](FRONTIER_DUPLICATED_REGIONS_SCORING.md). It turns every arm's genotypes back into sequence and has to pass its own check first.
- **Test 2's score is printed beside it**: the panels' own records, `rtg vcfeval` with matching genotypes, and truvari. It decides nothing, with one exception from the scoring rules: outside duplications at least 95% of the genotypes that truvari matches have to agree in each arm, over the three regions together. Otherwise the read handling is repaired first.
- The people's own sequence of the three windows is cut out of their assemblies too (`region_people.py person`). New people may have no alignments from HPRC, so the scoring program tries out a truth made from those sequences.

## What is measured

Seconds, processor seconds and the most memory of every step, on a machine that does nothing else. Kept apart, because the main test multiplies them by different numbers:

| Cost | Multiplied by |
|---|---|
| Fetching a person's reads, picking out those of all regions, sharing them out | people |
| PanGenie and score of one person in one region, all panels | people and regions |
| Word lists and indexes of a region | regions |

Only totals are published, as in Test 2. Genotypes, sequences and results of single people stay in private storage.

## Result so far

**The main test uses path-walk with `--exact`.** The defaults are 1.4 points lower on average and lower in all three regions. They could only have stayed by being more than 0.5 points higher.

| F1 on duplicated bases, mean of ten people | Defaults | `--exact` | Defaults minus `--exact` |
|---|---|---|---|
| chr15 | 73.8 | 76.4 | -2.5 |
| chr16 | 90.8 | 91.1 | -0.3 |
| chr22 | 91.7 | 93.1 | -1.4 |
| Mean | 85.5 | 86.9 | -1.4 |

The other panels are on the [scoring page](FRONTIER_DUPLICATED_REGIONS_SCORING.md). These people and regions are for development, so the numbers set the design and are no evidence for a panel.

**The scoring program had to be repaired first.** Before any score was made, its check gave 99.19 to 99.95 where 99.5 is needed, and on chr15 the panels were 0.69 apart where 0.5 is allowed. The matching tool could not use two overlapping changes on different chromosomes at the same time. With that option set, the check gives 100 for every panel and region. The genotypes are the same ones, and no read was opened again.

**The scoring program was changed once more after the first scores had been made, but the change was decided before anyone who decided it had opened them** ([account](FRONTIER_DUPLICATED_REGIONS_SCORING.md#matching-one-spelling-for-all-arms)). It now compares spellings in small groups of changes. The first scores gave -1.6 points instead of -1.4, with the same sign in every region, so the choice does not depend on it.

[Test 2's score](#truth-and-score), which decides nothing, agrees on average and not in every region: 72.9 and 74.8 on chr15, 90.1 and 89.8 on chr16, 90.3 and 91.0 on chr22 (defaults first).

| Other checks | Result |
|---|---|
| Runs of PanGenie that failed | 0 of 150 |
| Reads in each person's file | the same number as in Test 2, for all ten |
| Genotypes that agree outside duplications, by panel (at least 95%) | 96.7 to 98.2%, passed |

One person has no published chain file, so their own windows could not be cut out. The second truth, made from the people's own sequence, was tried on nine people. This does not touch the scores.

### What it cost

Mean times on a machine with 8 processors and 64 GB. The whole job took 4.3 hours, about $2.40.

| Step | Time | Processor time |
|---|---|---|
| Fetching one person's reads (15 to 21 GB) | 292 s | 44 s |
| Picking out the reads of all 37 regions | 960 s | 7,179 s |
| Sharing them out | 58 s | 276 s |
| PanGenie, five panels, one person: chr15, chr16, chr22 | 17, 10, 25 s | 77, 41, 118 s |
| Truth, one person: the same regions | 23, 3, 3 s | 19, 1, 1 s |
| Test 2's score, one person: the same regions | 18, 20, 23 s | 38, 49, 57 s |
| Words of all 37 regions, once | 105 s | 710 s |
| Indexes of five panels: the same regions | 7, 5, 8 s | 11, 10, 17 s |

Picking out reads is the largest step, and it hardly depends on the number of regions, because the whole file has to be read anyway.

**The main test should cost about $17 with 25 people and $31 with 50, an estimate.** It covers the other 34 regions (18.5 Mb) with four panels: 240 or 443 processor-hours that machines are held for, at $0.07. With 12 processors at once that is about 20 or 37 hours. Panels and indexes are 38 of these hours, whatever the number of people. The estimate lets the cost of a region grow with its length, which is probably too much for the scores and too little for `standard_keep`. Other tools, repeats and 22q11.2 are not in it.

**The study as chosen, 60 random regions with 25 people, should cost about $20.** With the disease set these are [62 different regions](FRONTIER_DUPLICATED_REGIONS_PANELS.md#more-regions-if-the-study-grows), 30.4 Mb before one was replaced (30.9 Mb after).

| Part | Processor-hours | Cost | Where the number comes from |
|---|---|---|---|
| Panels | 76 | $6.60 | done on 25 December 2026, in 18.9 machine hours |
| Reads, indexes and genotypes | 122 | $10.70 | done on 26 December 2026, in 30.6 machine hours |
| Truth | 7 | $0.50 | done on 25 December 2026, in 1.9 hours |
| Check and scores | 24 | about $2.10 | a trial of the scoring job on the ten development people, by length of region and number of people |

An estimate with Test 2's scoring program gave $24. The new program is much cheaper. If long regions take more time than their length suggests, the last row is too low.

All numbers: [`region_genotypes_development.json`](../results/region_genotypes_development.json), made with `region_genotypes.py summary` and `forecast`.

## How much a score depends on the truth

**The main test makes its truth in another way than the scores above, and that moves a region's mean F1 by up to 1.9 points.** The published scores of the ten development people are judged against HPRC's own alignments of their assemblies. The new people have none, so their truth comes from our alignment of each person's sequence of the window ([the rule](FRONTIER_DUPLICATED_REGIONS_SCORING.md#matching-one-spelling-for-all-arms)). On 25 December 2026 the main test's truth and scoring jobs ran on the ten people as a trial. No new person's data was in it.

| Region | Bases judged, published and our truth | Variants where both judge: same, only published, only ours | People with the same counts in every arm | F1 path-walk `--exact`, published and our truth | F1 HPRC's route | F1 standard |
|---|---|---|---|---|---|---|
| chr15 | 2.55 and 2.71 Mb | 4,610, 16, 27 | 2 of 10 | 76.4 and 75.2 | 77.1 and 75.8 | 75.6 and 73.7 |
| chr16 | 2.73 and 2.69 Mb | 11,233, 8, 11 | 7 of 10 | 91.1 and 91.5 | 90.6 and 90.9 | 90.9 and 91.2 |
| chr22 | 5.05 and 5.05 Mb | 17,954, 24, 38 | 4 of 10 | 93.1 and 93.0 | 93.2 and 93.3 | 91.1 and 90.8 |

- **Where both truths judge, they agree almost everywhere:** 33,797 variants are in both, 48 only in the published one and 76 only in ours. The windows themselves are the same, letter for letter, wherever they were cut twice.
- **Wherever a score moved, the truths differ,** in the area or in some variants. In no case did the counts change while the truths agreed, so scoring four arms in place of five changed nothing.
- **The arms move together.** Path-walk stays ahead of the standard export in all three regions, and within 0.7 points of HPRC's route with either truth. Ten people in three regions are still no evidence for or against a panel.
- **One person can move by 19 points.** That person has an extra copy of about 100 kb on one chromosome. HPRC's alignment is split there, and half of the window was not judged. Ours runs through the extra copy as one insertion, and the whole window is judged. About a third of the changes in the added half are found, in every arm. Reads of the extra copy may be the cause, because GRCh38 has one place for both copies. I did not test that.

So F1 values of the main test should not be set beside the development values above. Differences between arms in the same run move much less.

All numbers: [`region_truths_compared.json`](../results/region_truths_compared.json), made with [`region_truths.py`](../../pipeline/benchmark/frontier/region_screen/region_truths.py).

## The main test: are the genotypes complete?

**All 6,125 genotype files of the 25 new people are there, and no run failed.** That is 62 regions with four panels each, less the three regions [without `standard_keep`](FRONTIER_DUPLICATED_REGIONS_PANELS.md#result-the-62-regions-of-the-main-test). This was checked and written down on 26 December 2026, before any of these genotypes was compared with the truth.

- **No file is cut short, and each panel has the same number of sites for everybody.** On average 0.01% to 0.02% of the genotypes are missing, and 0.4% in the worst file.
- **All panels of a region got the same reads.** No region is without reads for anyone. Measured against all the reads of a person, a region gets between 0.91 and 1.17 times what the median person has there.

**One site is missing from path-walk's genotypes, for everybody.** PanGenie dropped it in `chr1:12780115-13393767`, one of the hardest group. The site covers 109 kb (`chr1:12947163-13056087`), and GRCh38 has a gap of 50 kb in it, written as `N`. Our program copied those `N` into one of the alternative alleles, and the site is the only one of all panels where that happened. The panels of this region from the standard export and from HPRC's route keep their sites.

- It takes 1,080 of the 8,667 changes of that panel with it, so it can only hurt path-walk.
- **The region stays in the main result.** The [rules](FRONTIER_DUPLICATED_REGIONS_SCORING.md#the-order-of-the-main-run) leave a region out only if the check of truth and panels fails there. A repair would mean reading everybody's sequencing file again, and the study was approved with one reading.
- The scoring job also gives all four steps without this region (`score_without_dropped_site.json`). That is a description and not a test. If the two disagree, the text says so.

**In 4 of 1,550 cases PanGenie misjudged the read depth in one or two panels, by about a factor of two.** It estimates the depth from the words it counts, separately for each panel, and sometimes takes the wrong peak. This happened three times to `mc`, always in the same `chr1` region, and once to `standard` and `standard_keep` together in `chr2:111252926-111615296`. The other 1,546 estimates agree within one read. Nothing was changed, because this is how the tool works with these panels.

All numbers: [`region_genotypes_main.json`](../results/region_genotypes_main.json).

## Running it

**The main test runs the same program in two jobs.** `READS_ONLY=1` stops at PanGenie's genotypes and opens no assembly. Truth and score come later, in a job of their own, so nobody can see a score while genotypes are still being made. `ARMS` leaves out path-walk's defaults, and a region [without `standard_keep`](FRONTIER_DUPLICATED_REGIONS_PANELS.md#how-the-main-regions-are-built) runs without it. On invented data both options together gave the same genotypes as the full run for `standard` and `pathwalk_exact`; `mc` had no earlier result to compare with.

[`region_genotypes.sh`](../../pipeline/benchmark/frontier/region_screen/region_genotypes.sh) prepares the words and indexes once and then takes one person after the other, up to PanGenie's genotypes and Test 2's score. The scoring program takes it from there. `region_genotypes.py summary` gives the totals, and `choose` applies the rule above.

Both programs were tested on invented sequence: a region of 220 kb with a duplication, two people and reads with errors. Two things were checked there because they save time in the main test. Sharing out the reads of all regions in one pass gives a region exactly the reads that its own words would have picked. And PanGenie gives the same genotypes from those as from the reads of all regions together.
