# Duplicated regions: a trial of smaller sites in path-walk's panel

Status: **finished on 27 December 2026. By the rules, setting rare calls over 10 kb aside (version B) makes path-walk's panel better in these regions.** Mean F1 rises by 10.1 points. HPRC's panel gains from the same step too. The rules below were written on 26 December 2026, before any of the new panels was genotyped, and have not changed since.

This is a trial on ten people whom the project has used before, in regions picked after their scores were known. It changes nothing in the [result of the main test](FRONTIER_DUPLICATED_REGIONS_RESULT.md) and supports no claim about other people or regions.

## Result

Seven of the 21 regions gain 12 to 50 points with version B and carry nearly all of its mean. All regions were scored, every check passed and no genotyping run failed.

| | Version A (over 100 kb) | Version B (over 10 kb) |
|---|---|---|
| Panels that change, of 21 | 5 | 21 |
| Mean gain in F1 over `pathwalk_exact` | +4.91 | **+10.07** |
| 95% interval over the ten people | +4.10 to +5.72 | +9.11 to +11.03 |
| Median over the regions | 0 | +1.40 |
| 95% interval over the regions | -0.66 to +10.48 | +2.54 to +17.61 |
| Regions that lose more than 1 point | none | 3, none of them clearly |

- **Rule 1 holds.** In the six listed regions where path-walk was more than 1 point behind HPRC's route in the main test, it is 22.2 points behind with these ten people.
- **Rule 2 holds for both versions**, and both ways of counting give the same mean.
- **Rule 4 takes B**, which is 5.16 points above A.
- **B is no trade, but only just.** Of the 100 changes over 10 kb, `pathwalk_exact` finds 47 and B with its second file 45. The limit is a loss of more than 2 points. One more missed change would have turned B down and left A.

| Changes found | 1 to 10 kb (212 in all) | Over 10 kb (100 in all) |
|---|---|---|
| `pathwalk_exact` | 163 | 47 |
| version A, with or without its second file | 186 | 47 |
| version B alone | 197 | 36 |
| version B with its second file | 197 | 45 |
| `mc` | 173 | 45 |
| `mc` with B's step, alone | 191 | 37 |
| `mc` with B's step and its second file | 192 | 46 |

The seven largest gains and the three losses over 1 point, F1 as the mean over people:

| Region | `pathwalk_exact` | Version A | Version B | `mc` | `mc` with B's step | B's gain |
|---|---|---|---|---|---|---|
| `chr11:4217830-4341822` | 38.4 | 38.4 | 88.5 | 39.5 | 81.5 | +50.1 |
| `chr15:34378802-34640716` | 42.4 | 86.3 | 86.3 | 87.3 | 87.3 | +43.9 |
| `chr16:14687148-15398378` | 35.3 | 69.0 | 69.9 | 67.5 | 67.8 | +34.7 |
| `chr1:161442834-161677104` | 44.5 | 44.5 | 75.4 | 64.8 | 71.7 | +30.9 |
| `chr15:30076789-30844901` | 48.3 | 68.9 | 70.2 | 67.2 | 64.9 | +21.9 |
| `chr1:1464080-1752193` | 68.1 | 68.1 | 85.8 | 81.5 | 85.7 | +17.7 |
| `chr1:12780115-13393767` | 56.6 | 60.0 | 68.4 | 56.7 | 65.5 | +11.8 |
| `chr1:207504629-207718405` | 89.5 | 89.5 | 88.5 | 89.7 | 89.7 | -1.0 |
| `chr16:2534142-2691053` | 68.1 | 68.1 | 67.0 | 68.1 | 67.0 | -1.1 |
| `chr3:129999066-130212775` | 90.5 | 90.5 | 82.9 | 90.7 | 83.0 | -7.6 |

### The step costs something in carriers of a deletion

`chr3:129999066-130212775` loses 7.6 points with B. It isn't clearly worse by rule 2, because its interval at 5% divided by 21 is -20.1 to +4.8. The loss is probably real all the same. The ordinary 95% interval is -14.4 to -0.9, and HPRC's panel loses 7.8 points there with the same step. With ten people the rule sees only very large losses, so "none clearly worse" is weak evidence that B does no harm.

The cause is the one that the rules warned of. B sets aside one deletion of 43 kb, and PanGenie then reports small changes on chromosomes that lack the stretch. B07 compared the calls with the truth by exact match and split them by place. In carriers, wrong small calls under the deletion rise from 43 to 1,163. In the other people they go from 37 to 38, and in the rest of the region from 275 to 274. Of the 1,163, 726 name a change that the person really has there, but on one chromosome and not on both. So most of the cost is a wrong number of copies and not an invented change. Missed small changes there fall from 279 to 27.

**So the two files can contradict each other.** The second file can say that a chromosome lacks a stretch while the first gives small changes on it. Whoever uses the option has to read both.

### Against HPRC's route

This decides nothing by rule 5.

| Difference in F1 | Mean | 95% over people | 95% over regions | Median region |
|---|---|---|---|---|
| `pathwalk_exact` minus `mc` | -4.92 | -6.77 to -3.07 | -11.18 to +1.34 | 0.00 |
| version A minus `mc` | -0.01 | -1.71 to +1.69 | -3.07 to +3.06 | +0.04 |
| version B minus `mc` | +5.16 | +3.83 to +6.48 | +0.04 to +10.27 | +2.77 |
| version B minus `mc` with B's step | +1.51 | +0.82 to +2.21 | +0.17 to +2.86 | +0.06 |

- **Version A closes the gap and no more.** It repeats HPRC's own limit, and this is what I expected.
- **B's step also helps HPRC's panel**, by 3.62 points (people +2.30 to +4.95, regions -0.83 to +8.08). The gain belongs to the step and not to path-walk.
- **One region carries nearly half of B's lead over HPRC's route.** In `chr11:4217830-4341822` it is 49 points, and HPRC's panel gains 42 there from the same step.
- **These regions favour path-walk.** They were picked because the step changes path-walk's panel, and path-walk had lost in some of them. None of these numbers says that path-walk beats HPRC's route.

### What follows

- **The step becomes an option, off by default**: [how to run it](../methods/PATHWALK_GUIDE.md#rare-long-deletions).
- The [main test](FRONTIER_DUPLICATED_REGIONS_RESULT.md) stays as it is: not settled.
- A new test needs unused people and regions, and Khoa's yes. It should give HPRC's panel the same step, because otherwise it would test the step and not path-walk.
- **Joining the two files into one did not help.** Where the second file calls a deletion, small changes under it were removed or lost a copy. That brought back 5.9 points in `chr3` and cost 6.9 in `chr16`, where the deletions themselves were called wrongly. [Rules and result](FRONTIER_DUPLICATED_REGIONS_JOINED.md).

The trial took two starts, 6.1 hours together and about $2.60 (an estimate from the machine's price, not the bill). The first start genotyped everyone and stopped on a fault in the cloud script before any scoring. B06 and B07 each computed the result again from the tables with programs of their own. All totals are in [`region_cut_development.json`](../results/region_cut_development.json).

## Why

In the main test path-walk lost 9 to 33 points of F1 to HPRC's route in five of 60 regions. B07 found the cause of the largest loss in the panel files, and I checked it there. In `chr15:34378802-34640716` two of 38 haplotypes lack about 146 kb each. These two calls join every small site under them into a single site of 179 kb, where every haplotype has its own allele. PanGenie then has to pick two whole haplotypes for all of it.

HPRC's route drops calls over 100 kb (`vcfbub -l 0 -r 100000`). The two haplotypes are then missing there, and 1,182 separate sites remain in the same stretch. Path-walk has no such step.

## The change

From the longest call down, a call is set aside if its carriers, and those of the calls set aside before it that overlap it, are together at most 20% of the haplotypes. The carriers then count as missing there. The length of a call is the number of GRCh38 bases that it replaces, so a long insertion is never set aside. The program is [`region_cut.py`](../../pipeline/benchmark/frontier/region_screen/region_cut.py).

| Panel | Calls that can be set aside |
|---|---|
| `pathwalk_exact` | none, as in the main test |
| version A | over 100 kb, HPRC's limit |
| version B | over 10 kb |
| `mc` | HPRC's route, as in the main test |
| `mc` with B's step | described only |

- No other version is tried. The limits are not changed after a score has been read.
- **The calls set aside go to a second file and are not thrown away.** A carrier also counts as missing in the site at the edge of the deletion, so its small changes there go to that file too. In `chr11:4217830-4341822` these are 33 of 26,276. The cut panel together with this file has to hold every changed piece that `pathwalk_exact` holds. Otherwise the program is repaired before anything is genotyped.
- The last row shows whose merit a gain is. If HPRC's panel gains as much from the same step, it belongs to the step and not to path-walk.

**What I expect:** a large gain over `pathwalk_exact` in the regions with the large losses, and about the same F1 as HPRC's route, because version A copies a rule of that route. Being ahead of HPRC's route would surprise me.

## People and regions

- **People:** the ten of the [genotyping test](FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md). None of them may be in the panels of these regions, and that is checked first.
- **Regions:** every random region of the main test that version B changes and that is at most 800 kb long, whichever panel was ahead there. B07 counted 21. The list is fixed by the panel files and the length alone, before any genotype of these ten people exists there. In all other regions the panel stays the same byte for byte. Version A changes fewer regions, 5 of the 21 by B07's draft count. In the others its difference is exactly 0 and counts as such, and nothing is genotyped or scored for it.
- **These regions were picked after their scores were known, so they are used up.** They can't be part of a later test. The three development regions are no use here, because none of them has such a call.

## How it is scored

As in the [main test](FRONTIER_DUPLICATED_REGIONS_SCORING.md), with the same program and the same check, which has to pass for every panel. A region needs at least five people with 20 truth records, counted without any call. Every listed region that has fewer, or whose check fails, is left out for all panels and named.

`vcfeval` can give up on a stretch, which is then left out for every panel. So that no new panel changes the score of another or removes its own mistakes, scoring runs once with `pathwalk_exact` and `mc`, and once more with each new panel added. Truth records that are gone in the second run count as missed by the new panel, as in the [trial of vg's command](FRONTIER_DUPLICATED_REGIONS_CLUSTER.md#rule-2-which-difference-counts). A version is better only if it passes every part of rule 2 both ways.

## The rules

1. **The loss has to be there again.** In the listed regions where path-walk was more than 1 point behind HPRC's route in the main test, `pathwalk_exact` has to be at least 1 point behind on average with these ten people too. If not, the losses depend on the people, and the trial ends without an answer about the versions.
2. **A version is better here** if all of this holds, for its F1 minus that of `pathwalk_exact`:
    - The mean over the regions is at least 1 point, every region counting the same, and its 95% interval over the ten people lies above zero. For that interval, each person's differences are first taken from the mean of the region and then averaged over that person's regions.
    - No region is clearly worse. That means a loss of more than 1 point whose interval over people lies below zero, at 5% divided by the number of regions. Every region with a loss of more than 1 point is named, clear or not.
3. **How many regions carry the gain** is said beside it, with the median over the regions and the interval over regions. I expect a few regions to carry most of it.
    - The interval over regions decides nothing here. These regions were picked because the panel changes in them, so they stand for themselves and for no other region. With large gains in a few regions and none in the rest, that interval could include zero even if the step works where it is needed. A later test on unused regions has to use the interval over regions, as the main test did.
4. **If both versions are better,** the one with the higher mean is taken. If they are within 0.5 points, it is A, because it sets fewer calls aside.
5. **The gain over HPRC's route decides nothing.** It is given for every panel as a description.

**F1 can't show what the change costs.** `vcfeval` skips changes over 1,000 bases, and the calls set aside are all longer. The result therefore gives the share found for changes of 1 to 10 kb and over 10 kb beside every F1, once for the cut panel alone and once with the second file, read from the genotypes of `pathwalk_exact`. If the second way finds over 2 percentage points less than `pathwalk_exact` in either class, the version is called a trade and not an improvement, and it is not taken. The other version can still be taken if it is better and no trade.

A person who carries a call that was set aside has no small changes on that chromosome there. If PanGenie reports some, they count as wrong in F1, as they should.

## What follows

- **If no version is better,** path-walk stays as it is, and the result page says that this explanation did not lead to a repair.
- **If one is better,** it becomes an option of path-walk. Whether it holds elsewhere needs a new test with people and regions that have not been used, against HPRC's route first. Its report has to say that the method was changed after the first test had not settled the question.
- **Such a test can't speak for the hardest regions.** B07 counts 46 unused regions that pass, and only two of them are in the group with 20 to 40% readable. Its size would be worked out from the spread seen here, and Khoa decides on it with the cost in view.

The trial itself should cost about $4 (B07's estimate is $3.70 without the last panel's own scoring run).
