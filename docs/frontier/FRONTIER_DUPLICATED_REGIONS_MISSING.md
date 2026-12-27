# Duplicated regions: a trial without the limit on missing genotypes

Status: **rules written on 27 December 2026, before any panel without the limit was built or genotyped.** This is a trial on ten people whom the project has used before. It changes nothing in the [result of the main test](FRONTIER_DUPLICATED_REGIONS_RESULT.md) and supports no claim about other people or regions.

## Why

Before PanGenie reads a panel, this project's last step drops every site where more than 20% of the haplotypes have no genotype. HPRC used the same limit. In the 62 regions of the main test it took [6.2% of its remaining changes](FRONTIER_DUPLICATED_REGIONS_PANELS.md#sites-that-the-last-step-drops) from the standard export, 2.5% from HPRC's route and nothing from path-walk's panel.

So a part of the distance between path-walk and the standard export may come from this limit and not from the way the graph is read. The only direct test so far is one person at 22q11.2, with reads of that region alone. [Without the limit](FRONTIER_HELDOUT.md#fairness-rerun-without-the-missing-haplotype-filter-run-46350486301) the standard export rose from 0.854 to 0.914 inside duplications, which was about two thirds of its distance to path-walk.

**The question:** how much F1 does the limit cost the standard export?

## What PanGenie does with a missing haplotype

Read in the source of version 4.2.1, the version used here (commit [`b2a4009`](https://github.com/eblerjana/pangenie/tree/b2a4009f492d43946f53a37f685bf81e8fb73b01/src)):

- **The haplotype stays in the panel.** Each `.` becomes an allele of its own with the sequence `N` (`graphbuilder.cpp`).
- **Its sequence counts as unknown.** Next to a known allele, every word of the site may be there once more or not, with the same weight. If both alleles are unknown, zero, one and two copies weigh the same (`emissionprobabilitycomputer.cpp`).
- **The output never names it.** Genotypes with an unknown allele are left out at the end, and the chances of the others are scaled up to a sum of one (`graph.cpp`, `genotypingresult.cpp`).

The last point matters most here. If a person carries a sequence that the panel does not know, PanGenie still picks one of the known alleles, and its quality value no longer shows the doubt. **A site that comes back can therefore bring true changes and false ones.** F1 counts both.

## The panels

| Panel | Limit |
|---|---|
| `standard`, `mc`, `pathwalk_exact` | 20%, the files of the main test |
| `standard_all`, `mc_all` | none (`heldout.py bubbles --max-missing 1`) |

- The limit is lifted for every panel. Path-walk's panel is the same file with and without it, because it has no missing genotypes, so it is run once.
- **The new panels may differ only by the sites that come back.** Every line of the old panel has to be in the new one unchanged. If that fails, the program is repaired before anything is genotyped.
- `mc_all` is no longer HPRC's route, because the limit belongs to it.
- No other limit is tried, and none is changed after a score has been read.
- Path-walk writes GRCh38 where it could not compare a haplotype. That stays as it was in the main test.

## People and regions

**People:** the ten of the [genotyping test](FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md). None of them may be in the panels of these regions, and that is checked first.

**Regions:** a sample of 19 random regions of the main test, chosen by the panel reports and the length alone. The 56 random regions of at most 800 kb are put in order of the share of changes that the limit drops from the standard export, largest first, and the second of every three is taken. The mean share is 5.2% in the sample and 5.5% in all 60 random regions. Taking only the regions with the most dropped sites would answer another question, because the limit applies everywhere.

**For HPRC's route:** the limit changes its panel in only five random regions of at most 800 kb. One is in the sample. The other four are run as well, without the standard export, and don't count in the sample.

The list is in [`region_missing_regions.json`](../results/region_missing_regions.json). I knew the scores of the main test when I wrote this rule, and chose no region by them. Ten of the 23 regions are also in the [trial of smaller sites](FRONTIER_DUPLICATED_REGIONS_SITES.md).

## How it is scored

As in the [main test](FRONTIER_DUPLICATED_REGIONS_SCORING.md), with the same program and the same check, which has to pass for every panel. A region needs at least five people with 20 truth records, counted without any call. Every region that has fewer, or whose check fails, is left out for all panels and named.

Scoring runs once with the three old panels and once more with each new panel added. The answer is computed in two ways, as in the [trial of smaller sites](FRONTIER_DUPLICATED_REGIONS_SITES.md#how-it-is-scored):

- **Within the second run:** the new panel against the old one, both on the records of that run.
- **With records gone as missed:** truth records of the first run that are gone in the second count as missed by the new panel, and the old one keeps its score of the first run.

## The rules

1. **What the limit costs the standard export.** For each region of the sample, the mean F1 over people of `standard_all` minus that of `standard`. Every region counts the same, and the 95% interval is taken over regions.

    | Answer | When |
    |---|---|
    | **the limit costs F1** | the mean is at least +1 point and the interval lies above zero |
    | **the limit helps** | the mean is -1 point or less and the interval lies below zero |
    | **little either way** | the whole interval lies between -1 and +1 |
    | **open** | anything else |

    An answer other than "open" stands only if both ways of counting give it.
2. **Path-walk against the standard export** is given with and without the limit, on the same regions and people. It decides nothing. How much of the distance the limit explains is said only if path-walk is at least 1 point ahead of `standard` here. In the main test it was 0.4 points behind, so this may well not be the case.
3. **HPRC's route** gets no answer, because five regions are too few. Each of the five is given with its interval over people.
4. **What comes back** is given beside every F1: the true changes found and the false calls added.
5. **Every region that loses more than 1 point** without the limit is named, also if the mean is positive.

**How sure is such an answer?** That depends on how much the regions differ, which nobody has measured. From 20,000 draws of 19 regions with a normal distribution:

| Regions differ by (SD) | True cost of the limit | costs F1 | little either way | open |
|---|---|---|---|---|
| 1 point | 0 | 0% | 97% | 3% |
| 1 point | 1 point | 50% | 3% | 47% |
| 1 point | 2 points | 100% | 0% | 0% |
| 2 points | 0 | 1% | 15% | 82% |
| 2 points | 1 point | 47% | 2% | 51% |
| 2 points | 2 points | 98% | 0% | 2% |
| 4 points | 0 | 3% | 0% | 95% |
| 4 points | 2 points | 54% | 0% | 46% |

The rows that don't add up to 100% have the rest at "the limit helps" or in rounding. So the trial can find a cost of 2 points, and it can show that there is hardly any only if the regions are alike.

**What I expect:** that the limit costs the standard export 1 to 3 points, less than at 22q11.2, where the reads came from the region alone. I also expect more false calls.

## What each answer means

**The main result stays as published in every case.** It was read once, with the panels fixed beforehand, and a trial on used people can't change it. Its first step, path-walk against HPRC's route, is hardly touched by this question, because the limit changed HPRC's panel in only 6 of the 60 random regions.

- **The limit costs F1:** the result page gets one sentence that says how much, in ten used people. A later test shows the standard export with and without the limit, and a lead of path-walk counts as a merit of path-walk only if it is there against both.
- **Little either way:** the limit stays and is no longer named as a likely reason for the distance between the two.
- **The limit helps:** the limit stays, and the page says that the finding at 22q11.2 did not repeat.
- **Open:** nothing changes, and the limit stays named as a possible reason.

## Running it

- **No shared genotyping run with the trial of smaller sites.** That one is ready to start and should not wait. Sharing would save about one reading of the ten people's files, by my estimate a little over $1. The truth is made again in all 23 regions, also in the ten shared ones. It depends on no panel, so it comes out the same, and nearly all of its time goes into opening the assemblies, which has to be done in any case.
- **Cost:** about $4 by B07's estimate, and at most $4.90 by the machine's time limit. It is 89 runs of PanGenie per person in 23 regions, against 87 in 21 regions in the trial of smaller sites.
- Nothing is genotyped before these rules and the program that answers them are on main.
- Sequences, genotypes and tables of single people stay in private storage. Only totals are published.
