# Duplicated regions: a trial without the limit on missing genotypes

Status: **finished on 27 December 2026. By the [rules](#the-rules) below, the answer is open.** The rules were written before any panel without the limit was built or genotyped. This was a trial on ten people whom the project has used before. It changes nothing in the [result of the main test](FRONTIER_DUPLICATED_REGIONS_RESULT.md) and supports no claim about other people or regions.

## Result

**Without the limit the standard export gains 0.88 points of F1 on average, with a 95% interval over the 19 regions from -0.05 to +1.81.** That is neither a clear cost nor "little either way", and both ways of counting agree. All 23 regions were scored, and every check passed.

| Path-walk's lead over the standard export | Mean | 95% over regions | Median region |
|---|---|---|---|
| with the limit | +0.36 | -3.27 to +3.99 | +0.88 |
| without it | -0.52 | -4.61 to +3.57 | +0.87 |

- **The median region gains 0.03 points,** and the regions differ by 1.9 points (SD). No region loses more than 1 point.
- **Both true and false calls come back:** 2,586 more true changes are found among 106,882, with 2,232 more false calls.
- **Path-walk is not 1 point ahead here,** so by rule 2 nothing is said about how much of a lead the limit explains. One region decides both means: in `chr11:4217830-4341822` path-walk is 28 points behind with the limit and 34 without it. Its loss there comes from a rare long deletion, and [another step](FRONTIER_DUPLICATED_REGIONS_SITES.md#result) repairs it.

**HPRC's route,** each region with its interval over people:

| Region | With the limit | Without | Difference |
|---|---|---|---|
| `chr16:14687148-15398378` | 67.5 | 69.0 | +1.51 (-0.63 to +3.66) |
| `chr16:74328242-74556263` | 61.4 | 62.4 | +0.96 (+0.53 to +1.40) |
| `chr10:4925933-5031863` | 91.8 | 91.8 | 0 |
| `chr1:12780115-13393767` | 56.7 | 56.5 | -0.16 (-0.93 to +0.61) |
| `chr15:84045983-84596420` | 70.0 | 69.3 | -0.75 (-5.87 to +4.37) |

### Seen after the result

This was not planned. It describes the 19 regions and is no finding.

| Regions of the sample | Share of changes that the limit drops | Mean gain without it | More true changes | More false calls |
|---|---|---|---|---|
| the five with the largest share | 7.7 to 10.5% | +3.58 | 1,971 | 1,105 |
| the other 14 | 1.2 to 7.4% | -0.08 | 615 | 1,127 |

The five are `chr11:4217830-4341822` (+5.9), `chr10:80018240-80258685` (+5.0), `chr19:54622824-54868186` (+3.7), `chr16:74328242-74556263` (+1.9) and `chr2:113283971-113672162` (+1.4). They carry more than the whole sum.

**What was expected:** I had expected a cost of 1 to 3 points and more false calls. Before the run B07 had counted the alternative alleles that can come back. They are under 1.5% of the panel's in 16 of the 19 regions, so B07 expected a small effect. That fits the median better. It missed two of the five regions, `chr10` and `chr2`. A few long sites come back there, up to 7.2 and 2.7 kb, and the count took each long allele as one, however many changes it holds.

**What follows:** nothing changes. The limit stays, and it stays named as a possible reason for part of the distance between the standard export and path-walk. The rise at 22q11.2 came back in some regions and not in most.

The trial took 5.3 hours on 8 processors and about $2.40, an estimate from the machine's price and not the bill. B06 and B07 each computed the result again from the tables with programs of their own. All totals are in [`region_missing_development.json`](../results/region_missing_development.json).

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
