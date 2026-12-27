# Duplicated regions: one file from the two of version B

Status: **finished on 27 December 2026. By the [rules](#the-rules) below, the joined file is not taken.** Version B keeps its two files. The rules were written before the step was programmed or scored. This was development on ten people and 21 regions used before, and I had already seen the fault that the step should repair. It supports no claim.

## Result

Joining repairs the region it was made for and does harm in another one. The step changes a genotype in 8 of the 21 regions.

| Condition, both ways of counting alike | Joined file against version B | Holds? |
|---|---|---|
| Mean F1 above zero, with its 95% interval over the ten people | -0.07 (-0.58 to +0.45) | no |
| No region loses more than 1 point | `chr16:14687148-15398378` loses 6.9 | no |
| No fewer changes of 1 to 10 kb than with the second file | 193 of 212, against 197 | no |
| No fewer changes over 10 kb | 45 of 100 both times | yes |

| Region | Version B | Joined | Difference |
|---|---|---|---|
| `chr3:129999066-130212775` | 82.9 | 88.8 | +5.88 |
| `chr7:149889694-150306674` | 85.9 | 86.0 | +0.15 |
| `chr12:33936581-34263890` | 88.4 | 88.5 | +0.08 |
| `chr11:89570068-90117839` | 80.7 | 80.7 | +0.01 |
| `chr1:1464080-1752193` | 85.8 | 85.8 | -0.02 |
| `chr19:54622824-54868186` | 82.6 | 82.5 | -0.11 |
| `chr17:18384910-18848096` | 83.8 | 83.4 | -0.46 |
| `chr16:14687148-15398378` | 69.9 | 63.0 | -6.91 |

- **In `chr3` 5.9 of the 7.6 points come back.** The step takes away 701 wrong small calls there and no right one. Part of the rest stays because one deletion, a true one, has a quality below 10. The 111 genotypes under it are left alone.
- **In `chr16` the deletions themselves are wrong.** Of the 8 calls used there, 3 can be judged, and none of them is in the truth. The step takes away 1,529 right small calls and 334 wrong ones. The four lost changes of 1 to 10 kb are there too. The loss comes from 2 of the 8 people.
- **A quality of 10 does not vouch for a long deletion.** In all, 54 calls were used. 23 can be judged, and 12 of these are in the truth. They split by region: in five regions all 12 judged calls are right, and in four regions none of 11 is. Another 11 calls stayed out for low quality. Of the 6 that can be judged, 2 are in the truth.
- **What the step did:** 1,703 genotypes were removed and 717 lost one copy. 95 with two different changes stayed under a deletion on one chromosome, and 666 stayed under a call of low quality. Over all regions 1,090 wrong small calls are gone, and 1,597 right ones.
- **HPRC's panel with the same step gains 0.29 points** (0.00 to 0.58), loses more than 1 point nowhere and loses no large change. Nearly all of the gain is `chr3` again, with 5.9 points. This decides nothing by the rules. In `chr16` 14 calls were used, all 8 that can be judged are right, and the step changed no genotype under them.

**What I expected** was right for `chr3` and for the place of the loss, but not for its size. I had written that little would happen outside `chr3`. The step takes its deletions from the uncut panel. In `chr16` that panel is the one with an F1 of [35](FRONTIER_DUPLICATED_REGIONS_SITES.md#result), so the step relied on it where it is worst.

No other limit is tried on these people and regions. A better rule would need a way to tell the right deletions from the wrong ones, and this trial has too few of them to find one. The scoring took 1.6 hours on 4 processors and cost under $1. B06 and B07 each computed the result again from the tables with programs of their own. All totals are in [`region_joined_development.json`](../results/region_joined_development.json).

## Why

The [trial of smaller sites](FRONTIER_DUPLICATED_REGIONS_SITES.md#result) took version B: rare calls over 10 kb are set aside into a second file. PanGenie then reads two panels, and [the two answers can contradict each other](FRONTIER_DUPLICATED_REGIONS_SITES.md#the-step-costs-something-in-carriers-of-a-deletion). The second file can say that a chromosome lacks a stretch while the first gives small changes on it.

In `chr3:129999066-130212775` this costs 7.6 points of F1. In carriers of a 43 kb deletion, 1,163 small calls under it are wrong. In 726 of them the change is really there, but on one chromosome and not on both.

**The question:** does it help to join the two files after PanGenie, so that a person gets one answer that doesn't contradict itself?

## The step

It changes only the genotypes of version B, and no panel. For each person it takes the calls that B set aside and looks them up in the genotypes of the uncut panel.

1. **When a person has such a call.** By the same test that already counts the second file (`with_second` in [`region_cut_score.py`](../../pipeline/benchmark/frontier/region_screen/region_cut_score.py)), so that both mean the same deletion. Only the calls that were set aside are looked up, and not the changes at their edges, which the second file also holds. Each site of the uncut panel is read by itself, as point 4 needs. The test doesn't see a call that replaces a stretch by one of nearly the same length. Nothing changes under such a call.
2. **Quality.** The genotype has to have a quality (GQ) of at least 10. This is the limit that the [development people](FRONTIER_DUPLICATED_REGIONS_SCORING.md) gave for path-walk and for HPRC's route before the main test. It was chosen for small changes in ten genes, and [in the main test](FRONTIER_DUPLICATED_REGIONS_RESULT.md) it did not keep wrong findings under 5%. How well it judges deletions over 10 kb is not known. A call with a lower quality, or with no genotype, changes nothing.
3. **What lies under it.** Sites of version B that lie wholly inside the deletion as this person's genotype has it. A site across its edge stays as it is.
4. **On how many chromosomes.** PanGenie gives no phase between sites, so only what one site shows counts. If several sites show deletions over the same place, the one with the most copies is used, and the copies are not added up.
    - **Both chromosomes:** the sites under it get no genotype (`./.`).
    - **One chromosome:** 1/1 becomes 0/1, 2/2 becomes 0/2, and so on. A genotype with two different changes, such as 1/2, contradicts the deletion too. We can't tell which one is wrong, so it stays and is counted.
    - Every other genotype stays.
5. **The calls set aside are added,** each with the genotype that the uncut panel gives it, also those of low quality. Where a call of low quality is added, the small changes under it stay, and the file marks the place. The few small changes at the edges that the second file also holds are not added.

HPRC's panel with B's step is joined in the same way. No other version is tried, and the limit of 10 is not changed after a score has been read.

**What can go wrong:** the uncut panel is the one that genotypes these places badly. That is why B exists. Where it reports a deletion that the person doesn't have, the step removes right changes. Of the 75 calls over 10 kb that B gives with its second file, 45 match the truth.

## How it is scored

On the genotypes kept from the trial of smaller sites, with its people, its 21 regions, its truth and its [two ways of counting](FRONTIER_DUPLICATED_REGIONS_SITES.md#how-it-is-scored). PanGenie doesn't run again. The joined genotypes are compared with those of version B. In a region where the step changes no genotype the difference is 0.

F1 is computed from the changed genotypes of version B. The added calls are counted only among the changes over 1 kb, as with the second file, because `vcfeval` skips changes over 1,000 bases. The file that a user gets has both.

## The rules

1. **The joined file is taken** if all of this holds, both ways of counting:
    - The mean difference in F1 over the 21 regions is above zero, and so is its 95% interval over the ten people, computed as in the trial of smaller sites.
    - No region loses more than 1 point on average, whether its interval is clear or not. In the last trial "clearly worse" turned out to be a weak protection with ten people.
    - It finds no fewer changes of 1 to 10 kb and of over 10 kb than version B with its second file.
2. **There is no least gain.** The step can act only where a deletion is called, so the mean over 21 regions will be small even if it repairs `chr3` completely. The result says in how many regions it changes anything, and how much of the 7.6 points comes back.
3. **Described beside it:**
    - how many deletion genotypes were used, how many of these the truth confirms, and how many were left out for low quality
    - the small calls that were removed or lost a copy, right and wrong ones apart
    - how many genotypes with two different changes stayed under a deletion on one chromosome
    - every region that loses anything
    - large changes at an edge, which are in the second file and not in the joined one
    - HPRC's panel with the same step.

**What I expect:** most of the loss in `chr3` comes back, and little happens elsewhere. A loss is most likely where the uncut panel did worst, as in `chr15:34378802-34640716` or `chr16:14687148-15398378`.

## What follows

- **If it is taken,** the option of path-walk ends with this step and gives one file. A later test on unused people and regions uses this version, for path-walk and for HPRC's panel alike.
- **If not,** the option keeps its two files with the present warning, and the page says why joining did not help.
- The result of the [main test](FRONTIER_DUPLICATED_REGIONS_RESULT.md) stays as it is in both cases: not settled.

The scoring should take about 1.5 hours and cost under $1 (B07's estimate from the last run). Genotypes and tables of single people stay in private storage, and only totals are published.
