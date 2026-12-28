# Duplicated regions: should each person get their own panel haplotypes?

Status: **answered on paper on 27 December 2026. Not worth a run of its own.** A larger panel promises more, and PanGenie's choice can be tried along with it. Of the two steps [below](#proposal-a-larger-panel) the first was [counted](FRONTIER_DUPLICATED_REGIONS_LARGER_PANEL.md#result) on 28 December: from 40 to 100 haplotypes, the share of true changes that none has falls by 2.4 points, enough by its rule. The second has not started.

The idea was to pick, from a person's own reads, the panel haplotypes closest to theirs, and to genotype with those only. It would be done the same way for path-walk and for HPRC's route.

## What is already there

- **PanGenie does not choose in our runs.** We call version 4.2.1 without its option `-x`. I ran the same packaged program on invented data: with panels of 14 and 40 haplotypes it used all of them. With 120 it reported more than 100 haplotypes and chose 15. Our panels have at most 40.
- **PanGenie can choose from any panel file.** `-x 15` picks 15 haplotypes from the person's reads. So nothing from `vg` is needed, and both routes would be treated alike.
- **`vg`'s own choice does not fit as well.** It works in blocks of 10 kb on a graph with one main chain per chromosome, as Minigraph-Cactus makes it ([Sirén et al. 2024](https://doi.org/10.1038/s41592-024-02407-2), read in full). Its output is a smaller graph, not a panel file. I did not check whether path-walk's graphs would meet its conditions.

## What it could gain

I counted single-base changes in saved genotypes: the ten development people and 21 regions of the [trial of smaller sites](FRONTIER_DUPLICATED_REGIONS_SITES.md), both panels with that trial's step. They were used several times before, so this is a guide and no result. Shares are of the 152,148 true changes.

| | Path-walk | HPRC's route |
|---|---|---|
| No panel haplotype has the change | 9.3% | 11.3% |
| A panel haplotype has it, but it was missed | 5.2% | 4.8% |
| Found with the wrong number of copies | 4.7% | 4.6% |
| Wrong calls, for 100 true changes | 9.2 | 9.3 |

- **A choice cannot help with the first row,** which is almost twice the second. In the main test's genes the two were about equal, 7.7% and 7.8%.
- **The other three rows are its upper limit.** No choice is perfect, and a wrong one removes the right haplotype. How much of the limit it would reach can't be read from saved genotypes.
- **Published results point both ways.** For the choice built into PanGenie, its authors report that genotypes tend to get better the more haplotypes are kept, up to the 25 they tried. They took 15 as good enough with little memory ([Ebler et al. 2026](https://doi.org/10.64898/2026.06.29.735275), preprint). Sirén et al. found more than eight harmful with 90 to choose from. Neither gives a number for duplicated regions like ours.

## Can short words tell the copies apart?

Mostly, but not everywhere. PanGenie writes for every site how many words of 31 bases it has that occur nowhere else. This is path-walk's panel; HPRC's route looks alike.

| Words of its own | Share of sites | True changes there that the panel has | Missed | Wrong number of copies | Wrong calls, for 100 true ones |
|---|---|---|---|---|---|
| None | 22% | 25,288 | 11.2% | 9.9% | 17.1 |
| 1 to 5 | 2% | 2,593 | 5.3% | 6.0% | 13.2 |
| 6 to 30 | 34% | 38,897 | 3.1% | 3.1% | 6.8 |
| Over 30 | 42% | 71,275 | 5.1% | 4.6% | 9.4 |

At a site without such words PanGenie can only go by the neighbouring sites on the same haplotypes. Errors are about twice as common there. In the hardest group of regions such sites are 12% to 42% of all, with a median of 31%. In the easiest group the median is 6%. A choice of haplotypes would lean on the same words, so it is weakest where help is needed most.

## A larger panel reaches further

I drew smaller panels from our own at random, ten of each size, in the 17 regions with at least 36 haplotypes. This is the share of true changes that none of the haplotypes has:

| Haplotypes | 5 | 10 | 20 | All, 36 to 40 |
|---|---|---|---|---|
| Path-walk | 25.8% | 17.1% | 12.6% | 9.3% |
| HPRC's route | 26.6% | 18.1% | 13.6% | 10.7% |

The last doubling took away about a quarter in path-walk's panel. If the next ones do the same, which is a guess, 100 haplotypes would leave about 6% in path-walk's panel. That would bring about 3 of 100 true changes within reach. PanGenie's own choice starts only when it counts more than 100 haplotypes, GRCh38 included. A region that lacks one of the 50 people would stay below that, so `-x` has to be set by hand.

Two warnings. In [one earlier test](FRONTIER_E6.md) of a single region the graph of 100 haplotypes gave slightly worse calls than that of 40, for path-walk (0.951 to 0.957 against 0.965) and for `vg deconstruct`. The mapping setting differed too, so the cause is open. And building took six to seven times as long for 2.5 times the haplotypes.

## Proposal: a larger panel

1. **Count first, without a graph.** Take HPRC's published alignments of 30 more Release 2 people, none of them related to the ten. Count in the 21 regions which true changes of the ten people are in none of 40, and in none of 100 haplotypes. Both numbers come from the same kind of file. About $0.20, at most $0.70 (estimate).
2. **Only if the share falls by enough:** build both panels with 100 haplotypes and genotype the ten people, once with PanGenie's choice of 15 and once with all. About $10 to $16. This is a rough estimate: these regions hold 8.5 Mb, the main test's 30.9 Mb cost $6.60 to build with 40 haplotypes, and PGGB's time grows as said above.

What is "enough" was fixed before the count, in the [rules](FRONTIER_DUPLICATED_REGIONS_LARGER_PANEL.md). Both steps use development people and regions only, so they can't support a claim. They would also not change the [proposed new test](FRONTIER_DUPLICATED_REGIONS_NEW_TEST.md), which compares the routes with 40 haplotypes.

Program: [`region_words.py`](../../pipeline/benchmark/frontier/region_screen/region_words.py). Counts: [`region_words_development.json`](../results/region_words_development.json). The share in the main test's genes comes from [`region_scores_main.json`](../results/region_scores_main.json).
