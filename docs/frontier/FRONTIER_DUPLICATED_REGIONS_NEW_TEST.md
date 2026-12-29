# Duplicated regions: design of a test on unused people and regions (B06, B09)

Status: **approved by Khoa on 28 December 2026 at 11:15 UTC ("Yes, 75 regions, 25 people"). The truth and the panels are built, and the [two counts](#the-two-counts-before-any-read-was-opened) from the panels are below. No read has been opened, and nothing has been genotyped or scored.** The card named 75 regions, 25 people whose reads are opened once, and about $24 to $36. The single cutoffs below are Claude's proposals and were not listed on it. What follows from an answer is Khoa's decision. The [main test](FRONTIER_DUPLICATED_REGIONS_RESULT.md) and its result stay as they are.

**The test has 75 unused regions and 25 unused people, for about $24 to $36.** That should settle whether path-walk's panel is as good as HPRC's when both get the same repair. The answer holds only for duplicated regions with a readable share of 40% or more, and only after a change of method that was chosen on regions of the main test. The five hardest regions that are left are run as well, but only described. The test will probably not show how much the repair gains.

## Why a new test

The main test could not say whether path-walk is as good as HPRC's route, because a few regions differed by up to 33 points. One cause is known: one rare long deletion can join all small sites under it into one. A [trial](FRONTIER_DUPLICATED_REGIONS_SITES.md#result) set such calls aside. Path-walk gained 10.1 points in 21 regions, and HPRC's panel gained 3.6 from the same step. But those regions and people had been used before and were picked for this, so the trial allows no claim.

With the step in both panels, the two are much closer. I put the trial's values into the 60 regions of the main test. The spread between regions falls from 6.9 to 1.9 points, and path-walk is 0.6 ahead on average. In 39 of the 60 regions HPRC's panel was not scored with the step, so its old values stand there.

**Two more changes were tried and are not used.** Joining the two files of the repair into one [failed its rules](FRONTIER_DUPLICATED_REGIONS_JOINED.md): it gave one region back 5.9 points and cost another 6.9. Lifting the 20% limit on missing genotypes [stayed open](FRONTIER_DUPLICATED_REGIONS_MISSING.md): the standard export gained 0.9 points (-0.05 to +1.8), all of it in five of 19 regions.

## The questions

**Step 1 repeats a question that the main test left open, after the method was changed because of that result.** For the changed method only this new test counts. The main test's answer for the old method stays "not settled", and the two are not averaged.

Each step is tested at the 5% level, in this order. Testing ends at the first one that is not shown.

| Step | Compared | Has to be | What it allows us to say |
|---|---|---|---|
| 1 | path-walk with the step, against HPRC's route with the step | no worse, margin 1 point | A PGGB graph written out by path-walk can be used like the field's route |
| 2 | path-walk with the step, against path-walk without | better | The step repairs path-walk's panel |
| 3 | HPRC's route with the step, against the published route | better | The step also helps people who never use path-walk |
| 4 | path-walk with the step, against HPRC's route with the step | better | Path-walk is ahead |

I expect step 1 to hold. Step 2 is less likely than not, because most of the repair's gain was in the hardest regions, which can't be tested. Steps 3 and 4 will probably fail. "Better" and "no worse" mean the same as in the [scoring rules](FRONTIER_DUPLICATED_REGIONS_SCORING.md#the-primary-comparison).

**"The step" is version B of the trial, unchanged:** rare calls over 10 kb are set aside into a second file. PanGenie gives two files, and F1 is computed from the first. The large changes found with the second file are given beside it. The 20% limit on missing genotypes stays in every panel. Both panels get the same step.

**"HPRC's route" is our own Minigraph-Cactus graph of the 20 panel people,** prepared with HPRC's settings by our program. It is not HPRC's published panel.

**Before the first panel is built, these are on main:** the seed and the list of regions, the commit of the programs, the scoring in one run with all four panels, and the rule for exchanging a region. They are [below](#fixed-before-the-first-panel). Two counts from the panels are reported before any read is opened, because they could move step 1 a little: the sites that the 20% limit takes from HPRC's route, and the places where path-walk writes GRCh38 because it did not compare a haplotype.

## Fixed before the first panel

Written on 28 December 2026, after the approval and before any truth, panel or genotype of this test existed.

**Regions and people.** The regions are those of [the list](../results/region_new_test_regions.json), seed 42. The 25 people are drawn by the rule [below](#people). Their list and that of the haplotypes to use stay private. The SHA-256 checksums are `31af70cdae1f43447ad0816b4e544ac594cf4972ea821a2e409b79517dd6f6db` for the people and `3e37c5595e104fdad5e691c978bd17e44225a80f6d6cdecc04de95124d50a3ef` for the haplotypes.

**When a region is exchanged.** There are two reasons and no others: the truth is too thin (fewer than 15 people who [count](FRONTIER_DUPLICATED_REGIONS_SCORING.md#who-is-in-it), or less than half of the duplicated bases judged on average), or a panel that can't be built in two tries. Both are settled before any read is opened.

- The next spare of the same group in the drawn order takes the place. No group fills a gap in another, and with no spare left the test goes on with fewer regions.
- The five hardest regions are not exchanged. One that fails is named and left out.
- A try at a panel is a build that ended with an error. A machine that stopped or a failed download doesn't count. A finished panel is never built again, because PGGB doesn't repeat itself exactly.
- The result names every exchange with its reason, and which of the panels could not be built. An exchange for a failure of path-walk's panel alone could favour path-walk.

**The two counts change nothing.** They are the sites that the 20% limit takes from each panel, and the places where path-walk writes GRCh38 without having compared a haplotype. They are on main before the genotypes start, so that nobody can use them later to explain a result away. No setting, region or step is changed because of them, or because of anything else that is seen after the first panel.

**Genotypes.** A run that fails is repeated once, and then it counts as no calls. Reads that can't be fetched or prepared are not such a run: the job is started again for that person, and nothing is scored until all 25 have genotypes. Where the step changes nothing, the panel is the same file. It is genotyped once, and both names get the same score.

**Scoring happens once, in one run with all four panels.** All four are judged on the same truth records, by the [rules of the main test](FRONTIER_DUPLICATED_REGIONS_SCORING.md): 20 truth records for a person and 15 people for a region, F1 with the genotype, the 1-point margin, and a t interval over regions with the spread of the people added.

- [`region_new_test_score.py`](../../pipeline/benchmark/frontier/region_new_test_score.py) gives the answer to the four steps. The group from 40 to 60% has the weight 31, and the one from 60% has 58.
- The [check of the scoring route](FRONTIER_DUPLICATED_REGIONS_SCORING.md#matching-one-spelling-for-all-arms) runs first, for all four panels in every region. A fault in a program is repaired for all regions. A region that fails without such a fault is left out of all four steps and named. If more than one tested region in ten would be left out, nothing is scored and Khoa hears first.
- A second program, written apart from the first, computes the four steps again before the result is published.

**Described beside the four steps, without a test:**

- the median region, every region that loses more than 1 point, and the two kinds of regions apart
- the F1 of the five hardest regions, one by one
- the large changes that are found with the second file
- the comparisons without the stretches that HMM-Flagger marks, for the people who have its files
- in the regions of the first draw, which were chosen for a gene: the changes in genes on the right copy, for each panel without a quality limit and with the limit of 10 that both panels had in the main test

## The two counts, before any read was opened

Counted on 29 December 2026 in the finished panels. All drawn regions had enough truth and all panels were built, so no region was exchanged: the test has 30 and 45 regions, and the five hardest are described. Every number is in [`region_new_test_panels.json`](../results/region_new_test_panels.json). As fixed above, nothing changes because of these counts.

**1. What the 20% limit takes.** Path-walk's panels lose nothing, with or without the step. HPRC's route loses this inside the regions:

| Readable share | Sites taken, without the step | Changes taken | Sites taken, with the step | Changes taken |
|---|---|---|---|---|
| 40 to 60% (30 regions) | 313 of 35,575 | 4,764 of 512,742 (0.9%) | 316 of 36,956 | 11,552 of 512,653 (2.3%) |
| 60% or more (45 regions) | 120 of 68,313 | 928 of 898,875 (0.1%) | 120 of 69,011 | 928 of 898,853 (0.1%) |
| 20 to 40% (5 regions, described only) | 0 of 9,550 | 0 of 136,837 | 0 of 9,550 | 0 of 136,830 |

A change counts once for every haplotype that carries it. Haplotypes without a genotype are not in these numbers, so the shares are too low as a measure of what is lost.

- **Few regions carry the loss.** Without the step it is `chr12:9283606-9579442` (18% of its changes) and `chr1:196742575-196951222` (6%). With the step come `chr20:25752457-26285964` (20%, all in one site) and `chr15:23069448-23450769` (2%).
- **In the last two, the step itself causes it.** Haplotypes whose long calls are set aside count as missing under those calls. In three sites that brings the missing share over 20%. The changes are not lost: they are in the second file. But F1 is computed from the first file alone.
- **The second file is much larger for HPRC's route.** In the windows of the 75 tested regions it holds 10,225 of 1,876,926 changes, against 1,597 of 1,909,494 for path-walk. Of the 10,225, 9,367 are in `chr20:25752457-26285964`.

**2. Where path-walk writes GRCh38 without having compared.** This happens inside one tested region, `chr2:95399416-96073263`, for one haplotype of 38: 372,887 bases, or 1.5% of the region's sequence over all haplotypes, and 1,710 genotypes. If they were written as missing, the limit would drop no site there. In four more windows there are such genotypes only beside the region.

**What this can do to the result.** Changes that the limit takes can't be found by HPRC's route, while path-walk loses none this way. That could help path-walk in steps 1 and 4, most likely in the four regions named above. In step 3 it could make the step look worse for HPRC's route, above all in `chr20:25752457-26285964`. The second count can lower path-walk's score in one region. How large any of this is in F1 can't be read from the panels.

## What I would propose after each answer

| Answer | What changes |
|---|---|
| Step 1 is shown | The guide recommends path-walk with the step to people who have a PGGB graph and short reads, in regions with a readable share of 40% or more. Nobody needs a second graph from Minigraph-Cactus for that |
| Step 1 is worse by over 1 point | The guide sends these people to HPRC's route. Path-walk is no longer developed for short reads |
| Step 1 stays open | No recommendation either way, and no third test of this question |
| Steps 1 and 2 are shown | The step becomes path-walk's default for PanGenie |
| Only step 1 is shown | The step stays an option |
| Step 3 is shown too | We say that HPRC's route gains from the step as well |

**The test is worth its 25 people only if one of these changes matters.** Afterwards 87 of the 112 are left.

## Regions

| Readable share | Left in the first draw | Further regions that pass, of those checked | Can be drawn | In the test |
|---|---|---|---|---|
| 20 to 40% | 2 | 3 of 15 | 5 | all 5, described only |
| 40 to 60% | 12 | 19 of 26 | 31 | 30 |
| 60% or more | 31 | 27 of 34 | 58 | 45 |
| All | 45 | 49 of 75 | 94 | 75 and 5 |

"Left" means: passes the check, was not in the main test, was not for development, and did not fail on the truth. The [check of the further regions](FRONTIER_DUPLICATED_REGIONS_PANELS.md) ended on 27 December 2026.

- **The hardest group is described only.** The draft of this page said before the check: with fewer than six regions, no test. There are five. Each is shown by itself, with no mean and no interval, and none of the four steps uses it. More hard regions would need a looser rule, and in the first draw nearly all that failed had no clear end in GRCh38 or were crossed by too few people.
- **The first draw asked for a protein-coding gene that is at least half duplicated.** The further regions don't have that condition. The answer then speaks for duplicated regions with or without a gene. The two kinds are also given apart, without a test.
- **For 11 of the 45 regions left in the first draw (2, 4 and 5 by group) the truth of the main test's 25 people was already made and judged,** because they were spares. None has a panel, a genotype or a score. The new people's truth is untouched everywhere.
- **A few more can still fall out** when the truth of the new people is made: 1 of 74 did in the main test. The next of the same group takes its place, and no group fills a gap in another. The middle group has only one spare, so if two regions fall out there, the test goes on with fewer.
- **The new regions are drawn by a seed** inside each group, before any panel is built. The two groups are weighted by the 31 and 58 regions they are drawn from. [The list](../results/region_new_test_regions.json) was drawn on 27 December 2026 with seed 42, the first and only seed tried: 30 regions with one spare, and 45 with twelve. Khoa approved the test after it was on main.
- **At most one of `chr10:36840102-37202237` and `chr10:37389295-37721721` is drawn,** because their windows share 10.6 kb. No other two windows overlap, also not with regions used before. The first comes earlier in the drawn order, so the second is left out.
- 22q11.2, 17q21.31 and every region that has been used or passed over stay out. The counts above already leave them out.

## People

25 of the 112 people of HPRC Release 3 who were not drawn for the main test, by the [same rule and in the same order](FRONTIER_DUPLICATED_REGIONS_PEOPLE.md#how-the-25-are-drawn). More people would hardly help: with 40, the interval for step 1 would shrink by about 0.03 points.

## What 75 regions can show

**If the new regions behave like the old ones, step 1 will be shown almost surely.** I drew new sets of regions 4,000 times from the 45 regions of the main test with a readable share of 40% or more, with the trial's values where there are any:

| How often it would be shown | 25 and 40 regions | 30 and 45 | 30 and 55 |
|---|---|---|---|
| Step 1, no worse | 100% | 100% | 100% |
| Step 2, better | 33% | 41% | 49% |
| Step 3, better | 6% | 5% | 4% |
| Step 4, better | 0% | 0% | 0% |

These are chances for each step alone. They are probably too good, because the step was picked on some of these regions.

**If the regions differ more, step 1 is less certain.** In the old regions the difference between the two panels spreads by 2.5 points in the middle group and 0.7 in the easy one. With 30 and 45 regions and the same spread in both groups, the answer to step 1 would be:

| Spread between regions | True difference | no worse | stays open | worse by over 1 point |
|---|---|---|---|---|
| 3 points | none | 78% | 22% | 0% |
| 3 points | path-walk 0.5 behind | 28% | 72% | 0% |
| 3 points | path-walk 1.5 behind | 0% | 72% | 28% |
| 4 points | none | 55% | 45% | 0% |
| 4 points | path-walk 0.5 behind | 18% | 82% | 0% |
| 4 points | path-walk 1.5 behind | 0% | 82% | 18% |

- **Step 2 suffers most from the missing hard regions.** In the main test's regions the step gained 8.3 points on average in the hardest group, 2.5 in the middle one and 1.5 in the easy one.
- **How often would a claim be false?** For "better" it should be 2.5% at most. If a few regions gain a lot, as in the trial, it is about 1%. If a few regions lost a lot instead, it would be 4% for the difference in steps 1 and 4, 9% for step 2 and 7% for step 3. A stricter interval lowers these numbers, and it also lowers the already small chance of step 2. I keep the usual 95%. The result names every region that loses more than 1 point, and gives the median beside the mean.

## Cost

| Part | Estimate |
|---|---|
| Truth of 25 people | $1 |
| Panels: PGGB and Minigraph-Cactus, 80 regions | $6 to $9 |
| Genotypes: four panels, 25 people | $12 to $18 |
| Scores, gene table, second computation | $5 to $8 |
| **Together** | **about $24 to $36** |

The estimate scales what the main test cost with 60 regions: $6.60 for panels, $10.70 for genotypes and $4.30 for the final scoring. Where the step changes nothing, the panel is the same file and is genotyped once. That could save a third of the genotyping. No other tool is run.

**For the whole project:** about $68 of the $200 ceiling was spent by the evening of 27 December 2026. About $25 is planned for ctyper, Parascopy and SDrecall, and $6.35 for the [seven gene pairs](FRONTIER_GENE_PAIRS_NEW_PEOPLE.md), which Khoa approved on 28 December. That makes about $100 before this test and $124 to $136 with it. These are estimates; the bill has not been checked.

## What it will not show

- **Nothing general about regions with a readable share of 20 to 40%.** They are 35 of the 142 regions of the first draw and 15 of the 75 further ones. There the panels differed most in the main test, and the repair gained most. Five regions are examples.
- It tests PanGenie with 30x short reads. Another genotyper may handle long sites differently.
- Regions that assemblies don't cross are missing, and these are the most rearranged ones.
- It says nothing about *SMN*, or about clinical use of any gene.

Counts and chances: [`region_new_test_size.json`](../results/region_new_test_size.json), made by [`region_new_test_size.py`](../../pipeline/benchmark/frontier/region_new_test_size.py). List of regions: [`region_new_test_draw.py`](../../pipeline/benchmark/frontier/region_new_test_draw.py).
