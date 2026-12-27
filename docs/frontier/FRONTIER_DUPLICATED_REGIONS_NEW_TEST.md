# Duplicated regions: design of a test on unused people and regions (B06, B09)

Status: **draft of 27 December 2026, not approved. Nothing here has been run.** Khoa decides on it after the two small trials that are still open. The [main test](FRONTIER_DUPLICATED_REGIONS_RESULT.md) and its result stay as they are.

**I recommend 75 unused regions and 25 unused people, for about $25 to $35.** That should settle whether path-walk's panel is as good as HPRC's when both get the same repair. The 44 regions left in the first draw are too few, so regions without a gene have to be added.

## Why a new test

The main test could not say whether path-walk is as good as HPRC's route, because a few regions differed by up to 33 points. One cause is known: one rare long deletion can join all small sites under it into one. A [trial](FRONTIER_DUPLICATED_REGIONS_SITES.md#result) set such calls aside. Path-walk gained 10.1 points in 21 regions, and HPRC's panel gained 3.6 from the same step. But those regions and people had been used before and were picked for this, so the trial allows no claim.

With the step in both panels, the two are much closer. I put the trial's values into the 60 regions of the main test. The spread between regions falls from 6.9 to 1.9 points, and path-walk is 0.6 ahead on average. In 39 of the 60 regions HPRC's panel was not scored with the step, so its old values stand there.

## The questions

**Step 1 repeats a question that the main test left open, after the method was changed because of that result.** For the changed method only this new test counts. The main test's answer for the old method stays "not settled", and the two are not averaged.

Each step is tested at the 5% level, in this order. Testing ends at the first one that is not shown.

| Step | Compared | Has to be | What it allows us to say |
|---|---|---|---|
| 1 | path-walk with the step, against HPRC's route with the step | no worse, margin 1 point | A PGGB graph written out by path-walk can be used like the field's route |
| 2 | path-walk with the step, against path-walk without | better | The step repairs path-walk's panel |
| 3 | HPRC's route with the step, against the published route | better | The step also helps people who never use path-walk |
| 4 | path-walk with the step, against HPRC's route with the step | better | Path-walk is ahead |

I expect steps 1 and 2 to hold. Step 3 is open, and step 4 will probably fail because the difference is under 1 point. "Better" and "no worse" mean the same as in the [scoring rules](FRONTIER_DUPLICATED_REGIONS_SCORING.md#the-primary-comparison).

**What "the step" is gets fixed before any new region is opened.** It is version B of the trial. Two changes can be added, each only if its own trial takes it: [one joined file](FRONTIER_DUPLICATED_REGIONS_JOINED.md) and [no 20% limit](FRONTIER_DUPLICATED_REGIONS_MISSING.md). Both panels get the same step.

## Regions

| Readable share | Left in the first draw | Readable, up to 1.5 Mb, without a half-duplicated coding gene | Proposed |
|---|---|---|---|
| 20 to 40% | 4 | 15 | 10 |
| 40 to 60% | 11 | 26 | 25 |
| 60% or more | 29 | 34 | 40 |
| All | 44 | 75 | 75 |

- **The first draw asked for a protein-coding gene that is at least half duplicated.** Dropping that condition gives 75 more regions. The answer then speaks for duplicated regions with or without a gene. The two kinds are also given apart, without a test.
- **Not all of these can be used.** In at least 16 of the 20 panel people both haplotypes have to cross the region. In the first draw 14 of the 35 hardest regions were passed over. A [check of the panel people](FRONTIER_DUPLICATED_REGIONS_PANELS.md) for these 75 opens no test person and should cost under $1. It decides whether 10 hard regions are possible.
- **If fewer than 10 hard regions pass, all that pass are used,** and the group keeps its weight. The others are not replaced by easier ones. With fewer than 6 the group is described only, and the answer then speaks for regions with a readable share of 40% or more.
- **The new regions are drawn by a seed** inside each group, before any panel is built. Each group is weighted by the number of regions it is drawn from.
- 22q11.2, 17q21.31 and every region that has been used or passed over stay out. The counts above already leave them out.

## People

25 of the 112 people of HPRC Release 3 who were not drawn for the main test, by the [same rule and in the same order](FRONTIER_DUPLICATED_REGIONS_PEOPLE.md#how-the-25-are-drawn). More people would hardly help: with 40, the interval for step 1 would shrink by about 0.03 points.

## What 75 regions can show

I drew new sets of regions 4,000 times from the 60 of the main test, with the trial's values where there are any. The numbers hold only if new regions behave like the old ones.

| How often it would be shown | 44 regions | 75 | 90 |
|---|---|---|---|
| Step 1, no worse | 100% | 100% | 100% |
| Step 2, better | 56% | 91% | 96% |
| Step 3, better | 31% | 49% | 58% |
| Step 4, better | 14% | 5% | 3% |

- **These chances are for each step alone.** They are probably too good, because path-walk's version was picked on the same 21 regions.
- **With less luck step 1 is less certain.** If the regions differ by 3 points and not 1.9, and the panels are truly equal, 75 regions show "no worse" in 73% of cases and 44 regions in 42%. At a spread of 4 it is 50% and 27%.
- **A few regions carry most of the gain.** An interval from few regions then misses the true mean more often than it should. With 44 regions it lies wholly above the true mean in 5 to 7% of the draws, and with 75 in 3 to 5%. It should be 2.5%. For steps 2 and 3 the final rules therefore need a stricter interval, which I will choose on simulated regions.

## Cost

| Part | Estimate |
|---|---|
| Check of the 75 further regions in the panel people | under $1 |
| Truth of 25 people | $1 |
| Panels: PGGB and Minigraph-Cactus, about 27 Mb | $6 to $8 |
| Genotypes: four panels, 25 people | $11 to $17 |
| Scores, gene table, second computation | $5 to $8 |
| **Together** | **about $25 to $35** |

The estimate scales what the main test cost with 60 regions: $6.60 for panels, $10.70 for genotypes and $4.30 for the final scoring. Where the step changes nothing, the panel is the same file and is genotyped once. That could save a third of the genotyping. No other tool is run.

**For the whole project:** about $64 of the $200 ceiling was spent by 27 December 2026, and about $30 more is planned for the open trials and tools. With this test the total would be about $120 to $130.

## What it will not show

- It tests PanGenie with 30x short reads. Another genotyper may handle long sites differently.
- Regions that assemblies don't cross are missing, and these are the most rearranged ones.
- It says nothing about *SMN*, or about clinical use of any gene.

Programs for the sizes: `new_test_size.py` and `new_test_draws.py`, kept with the project's files and added here with the final rules.
