# Duplicated regions: a trial of smaller sites in path-walk's panel

Status: **rules written on 26 December 2026, before any of the new panels was genotyped.** This is a trial on ten people whom the project has used before. It changes nothing in the [result of the main test](FRONTIER_DUPLICATED_REGIONS_RESULT.md) and supports no claim about other people or regions.

## Why

In the main test path-walk lost 9 to 33 points of F1 to HPRC's route in five of 60 regions. B07 found the cause of the largest loss in the panel files, and I checked it there. In `chr15:34378802-34640716` two of 38 haplotypes lack 146 kb. This one long deletion joins every small site under it into a single site of 179 kb, where every haplotype has its own allele. PanGenie then has to pick two whole haplotypes for all of it.

HPRC's route drops calls over 100 kb (`vcfbub -l 0 -r 100000`). The two haplotypes are then missing there, and 1,182 separate sites remain in the same stretch. Path-walk has no such step.

## The change

From the longest call down, a call is set aside if at most 20% of the haplotypes are then missing at every place under it. The haplotypes that carry it count as missing there.

| Panel | Calls that can be set aside |
|---|---|
| `pathwalk_exact` | none, as in the main test |
| version A | over 100 kb, HPRC's limit |
| version B | 10 kb and more |
| `mc` | HPRC's route, as in the main test |
| `mc` with B's step | described only |

- No other version is tried. The limits are not changed after a score has been read.
- **The calls set aside go to a second file and are not thrown away.** The cut panel together with this file has to hold every changed piece that `pathwalk_exact` holds. Otherwise the program is repaired before anything is genotyped.
- The last row shows whose merit a gain is. If HPRC's panel gains as much from the same step, it belongs to the step and not to path-walk.

**What I expect:** a large gain over `pathwalk_exact` in the regions with the large losses, and about the same F1 as HPRC's route, because version A copies a rule of that route. Being ahead of HPRC's route would surprise me.

## People and regions

- **People:** the ten of the [genotyping test](FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md). None of them may be in the panels of these regions, and that is checked first.
- **Regions:** every random region of the main test that version B changes and that is at most 800 kb long, whichever panel was ahead there. B07 counted 21. The list is fixed by the panel files and the length alone, before any genotype of these ten people exists there. In all other regions the panel stays the same byte for byte.
- **These regions were picked after their scores were known, so they are used up.** They can't be part of a later test. The three development regions are no use here, because none of them has such a call.

## How it is scored

As in the [main test](FRONTIER_DUPLICATED_REGIONS_SCORING.md), with the same program and the same check, which has to pass for every panel. A region needs at least five people with 20 truth records.

`vcfeval` can give up on a stretch, which is then left out for every panel. So that no new panel changes the score of another or removes its own mistakes, scoring runs once with `pathwalk_exact` and `mc`, and once more with each new panel added. Truth records that are gone in the second run count as missed by the new panel, as in the [trial of vg's command](FRONTIER_DUPLICATED_REGIONS_CLUSTER.md#rule-2-which-difference-counts). An answer stands only if it holds both ways.

## The rules

1. **The loss has to be there again.** In the listed regions where path-walk was more than 1 point behind HPRC's route in the main test, `pathwalk_exact` has to be at least 1 point behind on average with these ten people too. If not, the losses depend on the people, and the trial ends without an answer about the versions.
2. **A version is better here** if all of this holds, for its F1 minus that of `pathwalk_exact`:
    - The mean over the regions is at least 1 point, every region counting the same, and its 95% interval over regions lies above zero.
    - No region is clearly worse. That means a loss of more than 1 point whose interval over people lies below zero, at 5% divided by the number of regions. Every region with a loss of more than 1 point is named, clear or not.
3. **If both versions are better,** the one with the higher mean is taken. If they are within 0.5 points, it is A, because it sets fewer calls aside.
4. **The gain over HPRC's route decides nothing.** It is given for every panel as a description.

**F1 can't show what the change costs.** `vcfeval` skips changes over 1,000 bases, and the calls set aside are all longer. The result therefore gives the share found for changes of 1 to 10 kb and over 10 kb beside every F1, once for the cut panel alone and once with the second file, read from the genotypes of `pathwalk_exact`. If the second way finds over 2 percentage points less than `pathwalk_exact` in either class, the version is called a trade and not an improvement.

A person who carries a call that was set aside has no small changes on that chromosome there. If PanGenie reports some, they count as wrong in F1, as they should.

## What follows

- **If no version is better,** path-walk stays as it is, and the result page says that this explanation did not lead to a repair.
- **If one is better,** it becomes an option of path-walk. Whether it holds elsewhere needs a new test with people and regions that have not been used, against HPRC's route first. Its report has to say that the method was changed after the first test had not settled the question.
- **Such a test can't speak for the hardest regions.** B07 counts 46 unused regions that pass, and only two of them are in the group with 20 to 40% readable. Its size would be worked out from the spread seen here, and Khoa decides on it with the cost in view.

The trial itself should cost about $4 (B07's estimate is $3.70 without the last panel's own scoring run).
