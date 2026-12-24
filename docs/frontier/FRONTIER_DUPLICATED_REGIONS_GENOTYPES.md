# Duplicated regions: ten development people, five panels

Status: **rules written on 24 December 2026, before any read of these regions was opened.** This page belongs to the [study of duplicated regions with short reads](FRONTIER_DUPLICATED_REGIONS.md). The [panels](FRONTIER_DUPLICATED_REGIONS_PANELS.md) of the three development regions exist. Here PanGenie reads them with real people for the first time.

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

## Running it

[`region_genotypes.sh`](../../pipeline/benchmark/frontier/region_screen/region_genotypes.sh) prepares the words and indexes once and then takes one person after the other, up to PanGenie's genotypes and Test 2's score. The scoring program takes it from there. `region_genotypes.py summary` gives the totals, and `choose` applies the rule above.

Both programs were tested on invented sequence: a region of 220 kb with a duplication, two people and reads with errors. Two things were checked there because they save time in the main test. Sharing out the reads of all regions in one pass gives a region exactly the reads that its own words would have picked. And PanGenie gives the same genotypes from those as from the reads of all regions together.
