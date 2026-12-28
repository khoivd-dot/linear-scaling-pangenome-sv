# Duplicated regions: how the study is scored, and how large it has to be (B06, B09)

Status: **these are the rules. The main test was scored once by them on 26 December 2026: its first step is [not settled](FRONTIER_DUPLICATED_REGIONS_RESULT.md).** The rules are a draft of 24 December 2026, **written before any graph, call or read of these regions existed. The main comparison was changed later that day, after the panels of the three development regions were built and before any read was opened** ([why](#why-the-main-comparison-changed)). The design is in [FRONTIER_DUPLICATED_REGIONS.md](FRONTIER_DUPLICATED_REGIONS.md). **Khoa approved the study with 60 random regions and 25 people on 25 December 2026** ([final size](#the-final-size)). The decision card gave the size, the cost and the comparison with HPRC's route. The single cutoffs below are Claude's proposals and were not listed on it.

**The study has 60 random regions and 25 people.** Nine regions, the first plan, are too few. I first recommended 30 with 50 people, and 60 with 25 after the [development results](#what-ten-development-people-show). Nine can show a gain of 5.9 points, the mean of Test 2, only if regions differ by 4 points or less (standard deviation). They can show 3 points only if regions hardly differ. Thirty can show 3 points up to a spread of 4.6. More people do not help: 25 and 50 give almost the same answer. The graphs of 30 regions are estimated at about $1.50 for the standard panel instead of $0.50, and each person's reads are read once whatever the number of regions.

**The main comparison is path-walk against HPRC's route, and the claim I expect is "no worse", not "better".** Both panels keep almost everything the assemblies say, so there is little left to win.

## The primary comparison

**Path-walk against HPRC's route (`mc`), both read by PanGenie from the same 30x reads, in regions drawn at random.** The question is about duplicated regions in general, so a region counts once, whatever its length and however many people were tested in it.

1. For each person and region, the F1 of each panel arm, scored as in [Test 2](FRONTIER_REALISTIC2.md): `rtg vcfeval`, genotypes have to match, only duplicated bases, only where both of the person's haplotypes can be judged.
2. The gain is path-walk's F1 minus the other panel's, in points. The mean over people gives one gain per region.
3. Regions of one readability group count equally. The three groups are weighted by the 35, 44 and 63 regions they were drawn from, so the result speaks for all 142.
4. The 95% interval comes from the spread of the regions inside their groups (t distribution, 57 degrees of freedom with 60 regions). The spread of the people is added, because the same people are tested everywhere. This makes the interval a little too wide. In simulated studies without a true gain, at least 95% of the intervals held zero (400 studies for each of four settings).

The interval gives one of five answers. A difference of 1 point is the smallest one that counts, in both directions:

| Answer | Condition |
|---|---|
| better | the whole interval lies above zero, and the mean gain is at least 1 point |
| worse | the whole interval lies below zero, and the mean loss is at least 1 point |
| same within the margin | the whole interval lies between -1 and +1 |
| no worse | the whole interval lies above -1 |
| not settled | anything else |

The two conditions for "better" come from Test 2. "No worse" uses the same point: a gain under 1 point is not called better, so a loss under 1 point is not called worse. A loss of 1 point can still be a good part of what either route gains over the standard export. The mean and its interval are therefore always given with the word, and so is the number of regions where path-walk is ahead and behind.

`region_score.py score` does this and gives totals only.

### Why the main comparison changed

The first version of this page tested path-walk against the standard export first and against HPRC's route last. Then the [panels of the three development regions](FRONTIER_DUPLICATED_REGIONS_PANELS.md#result-the-three-development-regions) showed how much of the assemblies' own sequence each panel keeps, counted where it differs from GRCh38:

| Panel | Kept |
|---|---|
| standard export | 92.6 to 97.8% |
| path-walk, defaults | 97.5 to 99.2% |
| path-walk, `--exact` | 100% |
| HPRC's route | 98.8 to 100% |

A win over the standard export would now say little, because HPRC's route repairs the same losses. The comparison that matters goes first.

### What I expect

Written on 24 December 2026, before any read was opened. These are guesses, put here so that the result can be held against them.

- **Against HPRC's route: a difference of less than 1 point, in either direction.** "No worse" is likely if regions differ little. "Better" would surprise me. With `--exact` both panels hold nearly the same alleles of the same people, and what is left is where one bubble ends and the next begins. With its defaults path-walk loses up to 2.5% of the changed pieces, so a small loss is more likely than a gain.
- **Against the standard export: a gain of 1 to 5 points.** On 22q11.2 path-walk kept 97.8% of the changed pieces and the standard export [95.6%](FRONTIER_GENE_ARMS.md), and Test 2 found 5.9 points inside duplications. The gaps here are of similar size.
- **If path-walk comes out more than 1 point ahead of HPRC's route, I look for a mistake in our version of that route first**, because the panels give no reason for it.

**What the study is worth if the two are equal.** HPRC's way of preparing a panel [does not work with PGGB graphs](FRONTIER_LITERATURE.md). "No worse" would mean that a PGGB graph written out by path-walk can be used for short reads with at most 1 point of F1 lost against the route the field uses. It would not be a reason to change from Minigraph-Cactus, whose graphs were also faster to build here. The gene table and the comparison with the other tools do not depend on which panel wins.

### Who is in it

- **A person counts in a region with at least 20 truth records there.** An F1 from fewer is mostly noise. This depends on the assembly alone and is settled before any call, by comparing the truth with itself (`region_calls.py people`). A stretch that is left out later, because `vcfeval` gives up on it in one arm, does not change who counts.
- **A region needs 15 such people.** Otherwise the next region of its group takes its place, also before any call. This was 20 until 25 December 2026, when 25 people were proposed instead of 50. In the regions drawn so far 16 to 20 of the 20 panel people cross with both haplotypes, so asking for 20 of 25 would throw out a few regions, and those that assemblies cross least often. The mean of a region is hardly less exact with 15 people than with 20: 0.6 points of error instead of 0.5, at the [2.2 points between people](#what-ten-development-people-show) measured in development. No assembly of a test person had been opened at these regions. The program lists every region that was passed over, and each one needs a written reason.
- **A run that fails is repeated once.** If it fails again it counts as no calls, for that arm. Nobody is left out because of a bad result.
- **A region may lack the panel without the 10 kb limit, and only this one.** Its building stops after one hour in a region, because larger sites can take very long. Such a region is left out of step 3 below and stays in all other comparisons. To count it as a run without calls would favour path-walk only because of our time limit.
    - The result says how many regions this was, and gives the gain over the standard export in the regions that remain, so that steps 2 and 3 can be compared on the same regions.
    - The table of genes says "no panel" for this arm in such a region, and never "missed".
    - Step 3 then speaks only for regions where that panel can be built. The missing ones probably hold the largest sites, which is where the limit matters most.
    - At least two thirds of the regions in each group need this panel. With fewer, step 3 is not tested, and the testing ends there.
    - This rule was written on 25 December 2026, before any panel of a main region was built. The two thirds are Claude's proposal, like the other cutoffs.
    - In the main run three regions have no such panel: `chr2:86708834-87995626` from the hardest group, and `chr16:74328242-74556263` and `chr1:161442834-161677104` from the middle one. That is 1 of 15 and 2 of 20, so step 3 can be tested.
- **In four regions a win over this panel would not only show what the 10 kb limit costs.** They are `chr16:14687148-15398378`, `chr15:30076789-30844901`, `chr11:4217830-4341822` and `chr15:84045983-84596420`, all from the hardest group. There the panel without the limit keeps 23 to 73 points less of the assemblies' changed pieces than the standard export, and in the other 55 regions the two are within 3 points.
    - The cause is the same in all four. PGGB has laid two copies of GRCh38 on each other. `vcfbub` keeps the long site around one copy, which has 20 to 68 kb of GRCh38, and drops the small sites inside it. Those also describe the other copy. This costs 755 to 4,118 small sites in each region ([panels page](FRONTIER_DUPLICATED_REGIONS_PANELS.md)).
    - The setting stays, and step 3 is tested on all regions that have the panel. The result names these four and also gives the gain without them. That second number is a description and no test. If the two disagree, the text says so and does not put the gain down to the 10 kb limit.
    - This was written on 25 December 2026, after the panels were built and before any genotype of a test person existed.
- **Path-walk runs in one version**, its defaults or `--exact`. It is [`--exact`](#what-ten-development-people-show). The choice is made on the development people by F1 against the truth, never by the gain over HPRC's route, and it is written down before any other region is read.
- **All four arms are scored on the same truth records.** If `vcfeval` gives up on a stretch in one arm, the stretch is left out for all. Records that reach over the edge of such a stretch are left out whole, also for all ([why this was added](#the-first-scoring-run-stopped)).
- All regions and people are scored once, at the end. Nobody looks at gains before that, and the number of regions does not change after the first look.

### The order of the main run

Settled on 25 December 2026, before any assembly of a test person was opened at these regions. Khoa has [approved](#the-final-size) the study.

1. **Truth** from the test people's assemblies. Only the number of people who count in each region and the share that can be judged are looked at.
2. **The final list of regions.** Replacements are made here, so they cost no reads and nobody knows a call yet.
    - On 25 December 2026, at 05:17 UTC, the Claude thread that wrote the scoring opened this list. It also opened the numbers for each region behind it: people with a truth, people who count, and the share that can be judged. The scoring rehearsal was still running, and the list was meant to stay closed until it had ended. No variant of a test person was opened, and no genotype existed. If the truth has to be made again, the first list had been seen.
3. **Panels, then genotypes.** If a panel other than the one without the 10 kb limit cannot be built, the next region of the group goes through step 1 first.
4. **Check, scores and gene table** in one run. The [check](#matching-one-spelling-for-all-arms) runs in all regions first, and nothing is scored until every region has passed or has been left out as follows.
    - If a region fails, the run stops. The cause is looked for in the check's own files, which hold the truth and the panels and none of PanGenie's choices.
    - A fault in the program is repaired for all regions, and the check is run again in all of them.
    - If there is no such fault, the region is left out of every comparison. The result names it, with its F1 in the check and the reason. It is not replaced, because the genotypes exist by then.
    - If more than one region in ten of the random set would be left out, nothing is scored and Khoa hears first.

### The first scoring run stopped

**The first scoring run of the main test stopped on 26 December 2026 by our own safety check, and all 62 regions were scored again.** Nobody had opened a score. The check of all 62 regions had passed, 50 regions had been scored, and 12 had no result when the machine was stopped at about 08:35 UTC.

- **The cause was a fault in our program, at the edge of stretches that `vcfeval` finds too complex.** The program left such a stretch out for every arm. A record that starts inside and ends behind it was still judged, but only in the arms where `vcfeval` had not given up. The arms then had different truth records, and the program refuses to score that. It was found in `chr2:94571014-94947869`, with a deletion of 129 bases, by running the program again and reading its error message only.
- **The repair carries out the rule that was already there:** the same truth records for all four arms. The stretch now grows until no record of up to 1,000 bases reaches over its edge. `vcfeval` ignores longer records anyway.
- **A fault in the program is repaired for all regions,** so the 50 finished regions were scored a second time. Their first tables were kept unopened until the result had been read. Then a program counted in how many regions the two runs differ. It is 6 of the 50, in 14 of 4,884 rows of person and panel, and no F1 moved by more than 0.22 points.

**Stretches that HMM-Flagger marks as doubtful stay in the truth.** HPRC has its files for only [44 of the 137 people](FRONTIER_DUPLICATED_REGIONS_PEOPLE.md) so far. Taking marked stretches out for some people and not for others would give the regions different truths for no reason of their own. An error of the assembly counts against all four panels alike: it lowers F1 and is not expected to favour one of them. For the people who have the files, the four comparisons are repeated with the marked stretches left out, for every panel, beside the same people and regions with those stretches (`region_score.py repeat`). A region is used there if at least five such people count in both. That is described and not tested. If the sign of a tested gain changes there, the summary says so.

## Four steps, one after the other

Each step is tested at the 5% level, in this order. Testing ends at the first step that is not shown, so the four together keep the 5%.

| Step | Path-walk against | Has to be | What it allows us to say |
|---|---|---|---|
| 1 | HPRC's route (Minigraph-Cactus) | no worse | At most 1 point behind the route the field uses |
| 2 | the standard export | better | Better than the export this project has used so far |
| 3 | the same without the 10 kb limit | better | The gain does not come from a filter setting of ours |
| 4 | HPRC's route | better | Better than the route the field uses |

If step 1 is not shown, no gain over the standard export is claimed either, even if step 1 failed only because its interval was too wide. I accept that price: a gain over our own export matters little as long as the field's route may be ahead. If step 2 holds and step 3 does not, the text says that the limit may explain the gain. Steps after the end are reported with their numbers and the words "not tested". The other pairs of panels are described only.

## How large the study has to be

The smallest true mean gain, in points, that comes out as "better" with 90% power, with 50 people:

| Spread between regions (SD, points) | 9 regions | 18 regions | 30 regions | 45 regions |
|---|---|---|---|---|
| 0 | 1.9 (1.5) | 1.4 (1.0) | 1.3 (0.7) | 1.2 (0.6) |
| 2 | 3.3 (3.1) | 2.1 (1.9) | 1.6 (1.5) | 1.5 (1.2) |
| 4 | 5.7 (5.6) | 3.6 (3.5) | 2.7 (2.6) | 2.2 (2.1) |
| 6 | 8.3 (8.2) | 5.2 (5.1) | 3.9 | 3.1 |
| 8 | 10.9 | 6.8 | 5.1 | 4.1 |
| 10 | 13.6 (13.5) | 8.5 | 6.4 | 5.1 |

**These numbers were corrected on 24 December 2026, before any score was read. Where a figure changed, the old one is in brackets, here and in the next table.** The first version left out two parts of the scoring rule: the interval also contains the spread between people, and "better" needs a mean gain of at least 1 point. The old figures were therefore too good, most of all where regions hardly differ. The advice does not change: 30 regions, not 9. The new figures agree with studies simulated through the scoring program itself, and a test now checks that.

These figures assume a spread of 8 points between people inside one region. Test 2 had 3.7, but on about 1,900 records per person. A middle-sized region here may have about 500, and fewer records mean more noise. With 3.7 or 12 instead of 8, the figures change by at most 0.9 points, mostly where the regions hardly differ. All values, also for 25 people, are in [`region_study_size.json`](../results/region_study_size.json) (`region_score.py power`).

**For "no worse than HPRC's route", 30 regions are enough if that difference varies little from region to region.** The chance of showing it, with 50 people and Test 2's spread of 3.7 points between people:

| Spread between regions (SD, points) | Truly 0.5 ahead | Truly equal | Truly 0.5 behind | Truly 1 behind |
|---|---|---|---|---|
| 0.5 | 100% | 100% | 87% (94%) | 0.7% (2.5%) |
| 1 | 100% | 99% | 55% (62%) | 1.5% (2.5%) |
| 1.5 | 100% | 88% (90%) | 33% (37%) | 1.9% (2.5%) |
| 2 | 96% | 68% (70%) | 22% (24%) | 2.1% (2.5%) |
| 3 | 70% (71%) | 38% (39%) | 13% | 2.3% (2.5%) |

With a spread of 8 points between people, "truly equal" falls to 83% (first given as 92%) at a spread of 1 between regions and 52% (61%) at 2. If the development regions already differ by more than 2 points in this comparison, Khoa hears before the main run that the first step may stay unsettled even if the two are equal. 45 regions would raise 68% to 86%.

**The spread between regions is unknown.** No published comparison of two exports by region was found ([search](FRONTIER_LITERATURE.md#findings-that-affect-the-design)). Test 2 is one region, and it was picked and worked on for months, so its 5.9 points may be more than an average region gives.

**The three development regions cannot settle it.** A standard deviation from three values is too rough: the true one can be from 0.6 to 4.4 times the measured one (90% interval). It also mixes the differences between the three groups into the spread. So:

- The validity of the result does not depend on a guess. The interval uses the spread that the main regions show.
- The number of regions is fixed now, at 30, and not after the development regions. (It is 60 since 25 December, [with the reasons](#what-this-means-for-the-size).) These are the next ones in the [drawn order](FRONTIER_DUPLICATED_REGIONS.md#the-draw), ten for each group, so nothing new has to be drawn.
- The development regions show other things that the plan needs: the spread between people, the records per person, the share that can be judged, the cost, and whether the four panels can be built at all.
- If their measured spread is above 5 points, Khoa hears before the main run that even 30 regions may show nothing smaller than 3 to 4 points.

**If the budget is short, cut people before regions.** Going from 50 people to 25 changes the figures for 30 regions by at most 0.5 points. That holds for the gain over the standard export. "No worse than HPRC's route" loses more if people differ much: with a spread of 8 points between people and of 1 between regions, its chance falls from 83% to 57% when the two are truly equal. With 3.7 points between people it falls from 99% to 97%. The per-gene results below also gain from 50. If a region costs far more than expected, 18 is the lowest number I would run as a test. With nine I would call the study descriptive from the start.

## What ten development people show

Read on 24 December 2026, after the [check of the scoring route](#matching-one-spelling-for-all-arms) had passed with F1 100 for all five panels in all three regions. **These are development results.** They come from Test 2's ten people and one region per group, they set the design, and they are no evidence for or against a panel.

**Path-walk with `--exact` and HPRC's route come out level, and both are about 1 point ahead of the standard export.** Mean F1 over the ten people:

| Region | Standard | Standard without the 10 kb limit | Path-walk, defaults | Path-walk `--exact` | HPRC's route |
|---|---|---|---|---|---|
| chr15, 20 to 40% readable | 75.6 | 75.6 | 73.8 | 76.4 | 77.1 |
| chr16, 40 to 60% | 90.9 | 86.8 | 90.8 | 91.1 | 90.6 |
| chr22, 60% or more | 91.1 | 90.8 | 91.7 | 93.1 | 93.2 |

- **The rule picks `--exact`.** The defaults are 1.4 points lower on average, and lower in every region.
- **`--exact` minus HPRC's route: -0.7, +0.5 and -0.1 points, mean -0.1.** People differ by 2.2 points (SD) inside a region and regions by 0.6. The people's noise alone would give that much. Three regions say little about the true spread: its 95% range is 0.3 to 3.8.
- **`--exact` minus the standard export: +0.7, +0.2 and +2.0, mean +1.0.** This is the lower end of [what I expected](#what-i-expect).
- Neither warning above is reached: the regions differ by 1.2 points against HPRC's route (limit 2), and the spread is far below 5.

**The same genotypes against the truth made as in the main test** give the same picture (25 December 2026). `--exact` is 0.1 points behind HPRC's route (-0.6, +0.6 and -0.2) and 1.3 ahead of the standard export (+1.5, +0.3 and +2.2). On chr15 the F1 of every panel falls by 1.2 to 1.9 points on average, and by up to 19 for one person, because [more of the window is judged](#matching-one-spelling-for-all-arms). In the ten genes the findings that are wrong stay on the same side of 5% for these four panels, so their quality limits hold. The numbers on this page are those against HPRC's published alignments.

> **Correction, 25 December 2026.** The gene numbers below were made again. The program had looked for a gene's other copies with a filter that drops a copy scoring under about 80% of the gene itself, so for seven of the ten genes it overlooked the copy in the window. A change reported on both copies then counted as "right copy". Hardly anything changed: the largest difference is *CATSPER2* with 91.2% instead of 91.5% for path-walk's defaults, and the quality limits are the same. The F1 results don't use this step and came out the same. The main regions had not been scored.

**In the ten genes, the gain over the standard export is nearly gone once every panel has its quality limit.** They hold 5,852 changes, counted once for each person:

| | Standard | Path-walk `--exact` | HPRC's route |
|---|---|---|---|
| Found, no limit | 85.0% | 89.0% | 89.2% |
| Findings that are wrong, no limit | 3.9% | 5.4% | 5.4% |
| Limit that the rule sets | 0 | 10 | 10 |
| Found, with the limit | 85.0% | 85.6% | 85.9% |
| Findings that are wrong, with the limit | 3.9% | 3.8% | 3.1% |

Path-walk finds more because its panel lacks fewer of these changes: 376 of the missed ones are not in it, against 691 for the standard export. It also reports more that is wrong. **Few changes are put on the wrong copy.** Nine of the ten genes have a similar copy inside their window, with 5,456 changes together. Of these, path-walk puts 7 on the wrong copy, HPRC's route 5 and the standard export 2. *DRICH1* has no such copy.

Each gene without a limit: the share of changes found on the right copy, and in brackets how many findings are wrong.

| Gene | Changes | Standard | Path-walk `--exact` | HPRC's route |
|---|---|---|---|---|
| *CKMT1B* | 157 | 83% (20 of 150) | 92% (3 of 147) | 94% (12 of 159) |
| *STRC* | 158 | 80% (19 of 146) | 78% (14 of 140) | 79% (14 of 141) |
| *CKMT1A* | 81 | 77% (2 of 64) | 78% (0 of 63) | 78% (0 of 63) |
| *CATSPER2* | 749 | 88% (20 of 682) | 92% (40 of 733) | 91% (30 of 682) |
| *PPIP5K1* | 794 | 75% (29 of 625) | 87% (81 of 776) | 87% (84 of 775) |
| *ACSM5* | 1,052 | 88% (44 of 965) | 93% (56 of 1,031) | 93% (56 of 1,032) |
| *ACSM2A* | 1,215 | 90% (22 of 1,111) | 91% (38 of 1,149) | 92% (39 of 1,152) |
| *ACSM2B* | 1,082 | 87% (24 of 964) | 87% (41 of 985) | 87% (39 of 984) |
| *IGLL1* | 168 | 62% (12 of 117) | 86% (13 of 156) | 87% (11 of 157) |
| *DRICH1* | 396 | 86% (10 of 351) | 80% (9 of 327) | 85% (9 of 347) |

The defaults of path-walk find 58% in *CKMT1B* and 57% in *CKMT1A*, where `--exact` finds 92% and 78%. Ten people are too few to compare single genes. All classes, at every limit for the ten together, are in the result file.

**What still limits these numbers.** HPRC's route has more changes in its own spelling than the others: 135 of 8,392 on chr16, where path-walk has 7 of 8,901. The check passes with them, but it uses the truth's sequence and not PanGenie's choices, so a small loss for HPRC's route there is possible. The scores made before the spelling was compared in small groups are nearly the same: `--exact` minus HPRC's route is -0.2 instead of -0.1, and minus the standard export 0.9 instead of 1.0. Both sets are in [`region_scores_development.json`](../results/region_scores_development.json).

### Locityper on the same people

**Locityper finds about as many changes as the panels, and twice as many of its findings are wrong.** No quality limit on the list brings them to 5%, so by the rule it runs without one. This is the ten development people in the same ten genes, with 5,889 changes in the truth made as in the main test:

| | Locityper | Path-walk `--exact` | HPRC's route |
|---|---|---|---|
| Found, no limit | 88.3% | 89.5% | 89.8% |
| Findings that are wrong, no limit | 10.3% | 5.3% | 5.3% |
| Limit that the rule sets | none | 10 | 10 |
| Found, with the limit | 88.3% | 85.8% | 86.0% |
| Findings that are wrong, with the limit | 10.3% | 3.8% | 3.0% |

- **A limit does not help it.** Its quality is one value for a whole locus. At a limit of 100 it finds 16% of the changes, and 7.5% of its findings are still wrong. From 500 on it reports nothing.
- **The result is no reading error.** For all 70 pairs of person and locus, the file that is scored holds the two haplotypes that Locityper named. A second, simpler count gives the same shares: 88.4% found and 10.3% wrong.
- **More than half of it probably comes from the panel.** Locityper picks two whole haplotypes out of about 40, and none of them belongs to these ten people. Even the closest pair, picked with the truth, has 6.5% wrong findings and finds 88.0% in the simpler count. PanGenie chooses anew at each bubble, so it can put a person together from pieces of several haplotypes. A larger panel would help Locityper, and this study does not test that.
- **"Found" and "wrong" have to be read together.** With each method's own limit, Locityper finds 2.5 points more than path-walk in this trial, because only path-walk gives up answers to its limit. Without any limit it finds 1.2 points less. The main result therefore gives both comparisons, each with the wrong findings beside it.

### ctyper on the same people

**ctyper gets no quality limit either.** None of the eight limits on its list brings its wrong findings down to 5%. This was read on 28 December 2026, before any answer of its main run was compared with a truth. One of the ten development people is in ctyper's database and got no answer. It covers seven of the ten genes, so every column here is for the other nine people and those seven genes, with 3,849 changes:

| | ctyper | Path-walk `--exact` | HPRC's route |
|---|---|---|---|
| Found on the right copy, no limit | 87.9% | 90.0% | 89.7% |
| Findings that are wrong, no limit | 8.9% | 5.5% | 5.6% |
| Limit that the rule sets | none | 10 | 10 |
| Found on the right copy, with the limit | 87.9% | 86.0% | 86.0% |
| Findings that are wrong, with the limit | 8.9% | 3.9% | 3.1% |

- **A limit costs it more than it gains.** The lowest share of wrong findings is 7.1%, at limits of 98 and 99. It then finds 85.6% and 79.8%. At 99.9 it finds 21.8%, and 10.3% of its findings are wrong. Up to 95 the limit removes nothing.
- **The answer does not hang on one person.** With any one of the nine left out, more than 6% are still wrong at every limit.
- **ctyper can see a change and not say on which copy.** Where it names three or more alleles, nothing says which of them lie at this place, and the [rule](#what-can-be-compared-with-each-other-tool) counts such a change as "cannot tell". Here this lowers the result in *CKMT1A*, *CKMT1B* and *STRC*. It comes from very few people and not from these genes in general. It can happen in the main test too, so "found on any copy" will stand beside that result.
- **The wrong findings are not a matter of spelling.** None of its findings at the judged places of these genes kept its own spelling. A second, simpler count of single-base changes alone gives 87.8% found and 5.8% wrong, so its insertions and deletions are wrong more often.
- **Nine people and seven genes only set the limit.** They say nothing about which method is better.

The counts at every limit are in [`region_scores_development.json`](../results/region_scores_development.json), under `ctyper`.

### Parascopy on the same people

**Parascopy gets a quality limit of 10.** That is the lowest limit on the list that brings its wrong findings down to 5% or less. This was read on 28 December 2026, before any answer of its main run was compared with a truth. It covers all ten genes, so the table is for all ten people and 5,889 changes:

| | Parascopy | Path-walk `--exact` | HPRC's route |
|---|---|---|---|
| Found on the right copy, no limit | 80.8% | 89.5% | 89.8% |
| Findings that are wrong, no limit | 6.9% | 5.3% | 5.3% |
| Limit that the rule sets | 10 | 10 | 10 |
| Found on the right copy, with the limit | 77.6% | 85.8% | 86.0% |
| Findings that are wrong, with the limit | 2.1% | 3.8% | 3.0% |

- **With its limit Parascopy finds less on the right copy, and less of what it finds is wrong.** Its main result will be given the same way, with both numbers side by side.
- **Most of what it doesn't place is left open and not missed.** With the limit, 16.5% of the changes are "cannot tell" and 5.9% are missed. For path-walk these are 5.6% and 8.5%. Found on any copy, the two are level at 85.8% and 85.9%.
- **The limit moves changes from a wrong copy to an open one.** Without it, 89 changes are put on the wrong copy, and with it none. An answer for one copy that falls below the limit is replaced by the answer for all copies together, as the [rule](#what-can-be-compared-with-each-other-tool) says. So "found on any copy" rises from 82.4% to 85.8%. Most of the 89 come from very few people, so the main test can look different.
- **Most wrong findings without a limit are even choices between two copies.** Parascopy sees the change, can't tell which copy has it, and marks its answer with its lowest quality, 3. In the simpler count below, 211 of the 280 wrong single-base findings are of this kind. Without a limit such a choice counts as a finding like any other.
- **Some differences stay with the limit.** Where the copies of a gene have exchanged sequence, Parascopy names the copy by its sequence and the truth names it by its place. Such a change counts against Parascopy although it was seen. The main run can have more of both kinds, and its result will say so.
- **Whether it needs a limit hangs on one person.** Without that person, fewer than 5% of its findings are wrong with no limit at all, and the rule would set none. Leaving out any other person still gives 10. The rule is applied to all ten, as it was fixed. The main result will also show Parascopy without a limit.
- **A second, simpler count agrees.** For single-base changes alone it gives 82.7% found and 6.5% wrong without a limit, and 79.8% and 1.5% with it.
- **It analysed 95.5% of the bases of these ten genes.** An earlier trial gave about 85%, because its regions stopped at the window and not at the end of the gene.
- **Ten people and ten genes only set the limit.** They say nothing about which method is better.

The counts at every limit are in [`region_scores_development.json`](../results/region_scores_development.json), under `parascopy`.

### What this means for the size

With 2.2 points between people, 25 people are as good as 50, and more regions help. With 25 people:

| Regions | "No worse than HPRC's route" if both are equal, at a spread between regions of 1 / 2 / 3 points | Smallest gain called better with 90% power, same spreads |
|---|---|---|
| 30 | 100 / 69 / 39% | 1.3 / 1.5 / 1.9 |
| 45 | 100 / 87 / 55% | 1.2 / 1.4 / 1.6 |
| 60 (15, 20 and 25 by group) | 100 / 96 / 70% | 1.2 / 1.3 / 1.5 |

- **I recommended 60 regions with 25 people instead of 30 with 50**, because both need the same number of genotyping runs. The advice changed after the development scores were read. A larger number is still sound because those three regions are not part of the main result and no region of the main test has been read. The next regions come in the drawn order and by the same rule, the 30 already chosen stay in, and the number is final before the first main region is read.
- **The hardest group cannot give 20.** It has 35 regions, 14 of the 26 checked have passed, and one is for development. So the split is 15, 20 and 25, which also follows the sizes of the groups. If the hardest group runs out before 15, it keeps what it has, and no other group fills the gap.
- **If the true gain over the standard export is 1.0 points, the study calls it "better" only half the time**, with any number of regions, because the margin is 1 point. I do not lower the margin after seeing these results.

**The table still holds if fewer than 25 people count in a region.** Some assemblies will not cross a region in one piece. With 60 regions, equal panels and a spread between regions of 1 / 2 / 3 points:

| People who count in each region | "No worse", 2.2 points between people | "No worse", 3.7 points between people |
|---|---|---|
| 25 | 100 / 96 / 70% | 100 / 93 / 67% |
| 20 | 100 / 95 / 70% | 100 / 92 / 66% |
| 16 | 100 / 95 / 69% | 100 / 91 / 65% |

The smallest gain called better changes by 0.02 points at most. The number of regions carries the result, and the people's noise is already small beside a spread of 1 point.

### The final size

Khoa chose it on 25 December 2026 at 00:41 UTC. No assembly and no read of a new person had been opened at these regions. **It does not change any more.**

- **60 random regions:** 15 from the group with 20 to 40% readable, 20 with 40 to 60%, and 25 with 60% or more. They are the first ones in the drawn order that pass, after the one for development. If the hardest group has fewer than 15, the study has fewer regions.
- **The six regions with a disease gene**, reported apart. Those that are also in the random set are run once.
- **25 people**, one from each family, in the order drawn from the 137. Nobody is added later, and nobody is replaced because one region is not whole in their assemblies: they are then missing in that region only. A region needs [15 who count](#who-is-in-it).

## The set with disease genes

- **It is reported apart and never averaged with the random set.** Its six regions answer another question: what happens at genes that matter to patients.
- Each region gets its gain with an interval over people (`region_score.py alone`). That interval speaks for this region only. The mean over the six is printed without a test, because six regions in three groups cannot carry one.
- Four of the six are also among the 60 random regions. They are run once and appear in both reports. The other two (`chr3:93808617-93932902` and `chr4:8941476-9800170`) stand further down in the drawn order, at places the study did not reach. They were taken for their disease gene and count in this set only. So 62 different regions are run.
- **22q11.2 with new people is a repeat of Test 2, and outside both sets.** It counts as repeated if the interval over people lies above zero and the mean gain is at least 1 point.

## Matching: one spelling for all arms

One variant can be written as one long allele or as several short ones. The four panels do this differently, and a score that counts records would then compare spellings.

1. **Every arm's genotypes are turned back into sequence.** The two alleles that PanGenie chose for each bubble are put into the GRCh38 window, which gives two sequences per person. PanGenie does not say which alleles lie on one chromosome, so the first allele of each bubble goes on the first sequence. `vcfeval` ignores this too. Each sequence is aligned to the window with minimap2's asm5 settings, and the variants are read off with the program that made the truth. HPRC's alignments behind the development people's truth used the same settings in Winnowmap. The arm's own records are never scored directly. The result with the arm's own spelling, as in Test 2, was to be printed beside it. The program does not compute it, and the [result](FRONTIER_DUPLICATED_REGIONS_RESULT.md#how-it-was-run) says so.
    - The variants that are read off have to give back the sequence they came from. Where they do not, or where no alignment covers a bubble in one piece, the bubble's own allele is used as one record. The number of these is given for each arm.
    - This is checked in the smallest groups of changes that can be told apart. The first program checked a whole aligned stretch at once, so one change at the end of an alignment left all changes of the stretch in the arm's own spelling. This may explain why 273 of about 11,400 changes on chr16 kept it in three of the five panels. The change was decided on 24 December 2026, after the repaired check described below had passed with F1 100 everywhere, and before the scores of this route were opened by anyone who decided it. The scores made without the change are kept, and both sets are reported.
    - A bubble without a full genotype counts as GRCh38, so its variants count as missed. The same holds for a bubble that the panel does not have.
    - **The truth of the main test comes from our own alignment of each person's assembly, and people with an extra copy inside a window are judged there too.** Our alignment can cross a long insertion as one gap, where HPRC's published one is split and leaves part of the window unjudged. Small changes in the added stretches then count. Short reads of an extra copy may land on the one copy that GRCh38 has, so all panels probably do worse there. That is a real weakness of short reads, so these people stay in. This was settled on 25 December 2026, before any genotype of a test person existed.
2. **This route has to pass a test on development people before anything else is scored.** Each arm gets the truth's own sequence in the bubbles its panel has, in place of PanGenie's choice. That has to return an F1 of at least 99.5 on those bubbles, in every arm, and the arms may differ by at most 0.5 points. If not, the route is repaired first.
    - **The first run on the ten development people failed: 99.2 to 99.95, below 99.5 in every region.** The cause is a setting of `vcfeval`. If a person has two changes that overlap, one on each chromosome, such as deletions of one and of two bases in one run of A, `vcfeval` can use only one of them. The other counts as missed and as wrong, even if the calls are the truth itself. In the person whose files were at hand, all 24 records that HPRC's route lost lay in such a place. The option `--ref-overlap` allows both. It is now set for every arm. It was changed on 24 December 2026, before any score of these genotypes was read, and the check has to pass again. Test 2 ran without it, so its F1 values carry this loss, in all of its arms alike.
3. **Large variants are scored apart.** `vcfeval` silently skips every allele over 1,000 bases. I tested this with version 3.13: of three deletions of 900, 1,100 and 3,000 bases it scored the first alone. Test 2 has the same limit. F1 is therefore a result for changes up to 1 kb, and over 99% of these are small ones.

| Class, by the longer allele | Matched by | Reported as |
|---|---|---|
| Single bases | `vcfeval` | share found, inside F1 |
| Insertions and deletions under 50 bases | `vcfeval` | share found, inside F1 |
| 50 bases to 1 kb | `vcfeval`, and the tolerant rule | share found, inside F1, and with the tolerant rule |
| 1 to 10 kb | tolerant rule | share found and share of calls that are right |
| over 10 kb | tolerant rule | the same |

The program is [`region_calls.py`](../../pipeline/benchmark/frontier/region_calls.py): `score` for steps 1 and 3 and the classes, `check` for step 2. The gene table below is [`region_genes.py`](../../pipeline/benchmark/frontier/region_genes.py).

**The truth of the new people.** HPRC's Winnowmap alignments, used for the truth in Test 2, may not exist for them. Their truth can then be made from the sequence of the window in their own two assemblies, aligned as in step 1 (`region_calls.py truth`). On the development people both kinds of truth are made, if their windows are at hand, and the check gives the F1 of one against the other.

- The tolerant rule is the project's own: same kind, both ends within 500 bases, size and sequence at least 70% alike. Pieces of the same kind on one haplotype with at most 50 unchanged bases between them are joined first, for the truth and for all arms alike.
- With the tolerant rule a change counts once for each haplotype that has it. If a person has it on both and the arm gives it to one, one of the two is missed.
- A change just under 50 bases (35 or more) can be the partner of one over 50, but is not counted itself. Otherwise a deletion of 52 bases that is called as 48 would be both missed and a wrong call.
- Insertions and deletions are listed apart, and so are duplications, where the inserted sequence is at least 70% like the sequence beside it.
- A class is given by the truth's record. The share found then has the same denominator in every arm. No F1 is given per class, because a wrong call has no truth record to take its class from. Wrong calls are counted by their own size instead.
- Classes describe the result. They are not tested.

## For each gene: right copy, wrong copy, missed, cannot tell

The table covers every protein-coding gene that is at least half duplicated, in both sets. It uses the [gene benchmark's matching](FRONTIER_GENE_SCORING.md#matching). Each change that a person carries in a gene ends in one of four classes:

| Class | Meaning |
|---|---|
| Right copy | reported at the gene copy that carries it |
| Wrong copy | reported at a similar copy that does not carry it, or at both |
| Missed | the method gives an answer here, and the change is not in it |
| Cannot tell | no answer, an answer below the method's quality limit, or an answer that leaves the copy open |

- The four add up to all changes the person carries where the truth is complete. A change that no panel person has stays in, because a patient's change would too. For the panel arms the missed ones are split into "not in the panel" and "in the panel".
- The table counts changes under 50 bases. Larger ones are in the classes above, without a gene copy.
- The other copies of a gene are the places of the region's window that its own sequence aligns to for 1 kb or more. The table gives the share of the gene that has such a copy.
- **Wrong findings** are given beside the table: changes reported in a gene copy that does not have them, per person.
- Whether the genotype is right as well is a separate column.
- A wrong copy can be seen only if the similar copy lies in the same window. Otherwise the gene is marked "wrong copy cannot be seen". For these genes the class is empty and never zero.
- The interval resamples people. A gene where fewer than 20 people carry a change gets counts without an interval.
- **A gene counts if at least 90% of it lies inside its region's window**, with the part inside, and the table gives that share.
    - On the final list these are 214 genes in 60 of the 62 regions. Of them, 190 lie in 58 of the 60 random regions. Three of them reach out of the window: *PROS1* (98% inside), *HYDIN* (96%) and *TLK2* (94%).
    - *NOX4* (81%) and *ANAPC1* (18%) don't count. Each is the only gene of its region, so these two regions have no gene result, one of them from the set with disease genes. Their F1 is not affected.
    - The other tools cover only genes that lie whole inside a window: 211 genes in 58 regions at most, 188 of them in 57 random regions. They are compared with path-walk on those.
    - Until 26 December 2026 this page said 217 and 214. Those were the counts for the regions as drawn, before one region with nine genes was replaced by one with six. No rule changes.
    - The 90% was set on 25 December 2026, when the final list was known and before any genotype of a test person existed. It was chosen by looking at which genes were cut and how much of each lay inside, and at no score. Without it, two genes behind the choice of the disease set would have had no result.
    - The totals over genes are given a second time with whole genes only, so that a reader can see what the rule changes.
- **The quality limit is set by one rule for every method.** On the development people and regions, it is the lowest limit at which at most 5% of the changes that the method reports in these genes are wrong findings, with at least 60 reported. If no limit reaches that, the method runs without one and the table says so. For PanGenie the limits to try are a genotype quality of 0, 10, 20, 30, 50, 100, 200, 500 and 1,000. They were fixed on 24 December 2026, before the development people were genotyped. Every other tool that gives a quality of this kind (-10 log10 of the chance of an error) gets the same list, so that nobody can fit a list to a tool. For Locityper this was settled on 25 December, before its answers were compared with any truth. It has one quality for a whole locus, so a limit silences a gene as a whole. The primary F1 uses no limit, as in Test 2.
- Genes are not ranked, and no gene is called safe for clinical use.

## What can be compared with each other tool

F1 over a region is for the four panel arms only. The other tools answer different questions, so each one is compared on what it gives. What they give was read on 24 December 2026 from the tool's page or paper. None was run here.

| Tool | What it gives | Compared on | Not compared on |
|---|---|---|---|
| ctyper | the closest known allele for each gene copy, and the number of copies ([page](https://github.com/ChaissonLab/Ctyper)) | the gene table, with the changes read from the chosen alleles; the number of copies | region F1. Its authors do not recommend the VCF it can write for association studies |
| Locityper | the two best haplotypes from a panel, for one locus at a time ([paper](https://doi.org/10.1038/s41588-025-02362-4)) | the gene table, with the changes read from the chosen haplotypes | changes that no panel haplotype has, which it cannot call. They count as missed and are also shown apart |
| Parascopy | copy numbers, in total and per copy; variants with a genotype for each copy and one summed over the copies ([output](https://github.com/tprodanov/parascopy/blob/main/docs/call_output.md)) | the gene table; "found on any copy"; the number of copies | region F1. Its [paper](https://doi.org/10.1016/j.xhgg.2026.100653) says most variants cannot be given to one copy, so many will be "cannot tell" |
| SDrecall | extra variant calls, placed on the coding copy ([paper](https://doi.org/10.1186/s13059-025-03928-5)) | the share found and the wrong findings, together with the ordinary caller it is made to complete | copy number. It is built to miss little, and its paper reports a precision of about 40% |

Three rules keep this fair:

- **"Found on any copy" is printed for every method.** It is right copy, wrong copy and copy left open together. A tool that finds the change and honestly leaves the copy open is then not treated like one that saw nothing.
- **Each method is judged on the genes it covers**, and all methods once more on the genes that all of them cover. A gene outside a tool's list is "not covered" and not "missed".
- **A tool that looks only at its own loci cannot report a change on a similar copy outside them.** Its share of wrong copies is then too low, and the text beside the table says so. The share on the right copy does not suffer from this.
- **If a method knows one of the two alleles at a place, that one counts.** What it lacks there is "cannot tell". Locityper has such places where a panel haplotype has a gap.
- **Parascopy has a line for each copy, and it is read line by line.** This was settled on 25 December 2026, before its answers were compared with any truth:
    - An allele in the genotype of a copy is a change on that copy, however many alleles the genotype has. A person can have one or three copies.
    - If the copy has no genotype, or one below the quality limit, the genotype of all copies together is read, with its own quality and the same limit. A change in it is "cannot tell", and also "found on any copy". If it says that no copy has a change, a change there is "missed".
    - Where neither exists, or Parascopy did not analyse the place, the answer is "cannot tell". So is a line that its own filter rejects, which has quality 0.
    - It analyses only duplicated bases and leaves gaps: about 85% of the bases of the ten development genes in one person. The main comparison counts all bases of the genes, as a user would see them. A second one counts only the bases with a copy number in at least half of the people, for path-walk as well. Any tool that leaves out more than 5% of the bases of its genes gets this second comparison. For ctyper it is 1.4% in the 37 regions first drawn.
    - Its quality limit comes from the same list as for all others.
- **ctyper names whole alleles, and their changes against GRCh38 come from its published allele table.** This too was settled on 25 December 2026, before any comparison with a truth:
    - Two alleles at a place are read as the person's two sequences there.
    - With one allele, its changes count as reported. A change it lacks is "cannot tell", because the second copy may be gone or lie elsewhere.
    - With three or more alleles, nothing says which of them lie at this place. A change on one of them is "cannot tell" and "found on any copy". A change on none of them is "missed".
    - Where several of its gene groups cover a place, the one with the longest GRCh38 allele answers.
    - A gene of which its database holds less than half is "not covered". In the other genes, stretches outside the database are "cannot tell".
    - Its quality is the share of an allele's words that agree with the reads, in percent, and the poorer allele counts. The common list does not fit such a number. The limits to try are 0, 90, 95, 98, 99, 99.5, 99.8 and 99.9.
- **Two haplotype tools use a panel.** With their own databases they may know more people than our panels do, or the test people themselves. A tool runs with a database that holds none of the test people, and the size of the panel is given. Where it can be built from our panel people, that version is the main one.

**Copy numbers are not compared yet.** ctyper and Parascopy give them, but no truth for the number of copies has been made for these regions. Until there is one, their copy numbers are kept and not judged.

I also propose one line for what laboratories have today: the public GATK calls of the same 1000 Genomes 30x reads, if they can be had for these people. I have not checked that. It would show whether any of these methods improves on ordinary calling.

**No fishing.** There is no test between tools and no "best tool" by its rank alone. For each tool the difference from path-walk in "right copy" is given with an interval, on the genes that both cover (`region_genes.py compare`). The interval draws the people again, the same ones for both methods, and needs at least 20 of them. The level is 5% divided by the number of tools that ran, and 5% covers them all. The main reading is with each method's own quality limit. The same without any limit stands beside it. The share of wrong findings is given twice for both methods, with and without changes that kept their own spelling; this was added on 27 December 2026, after Locityper had run and before its comparison was opened. The random regions and those with a disease gene are given apart. Settings are the authors' defaults, except for the quality limit above. Every tool that was planned is named in the result, also if it failed or could not be run.

## What stops the study

| When | Check | If it fails |
|---|---|---|
| Before any graph | both haplotypes cross the region in enough panel people, and the readable share holds in their copies ([next check](FRONTIER_DUPLICATED_REGIONS.md#a-second-set-regions-with-a-disease-gene)) | next region of the group |
| Before any read | 15 people with 20 truth records, and at least half of the duplicated bases can be judged on average | next region of the group |
| Panels | the share of panel haplotypes left unknown differs by at most 5 points between path-walk and each other panel | the cause is written down before a call is made. The region stays if the cause is how the method works |
| Development people | outside duplications at least 95% of genotypes agree, as in Test 2 | the read handling is repaired first |
| Development people | the spelling test above passes | the route is repaired first |
| Cost | the estimate from the development run lies within the ceiling | fewer people first, then Khoa decides |

A gain or a loss on the development regions stops nothing and changes no rule here.

## What the result will not say

- **It speaks only for duplicated regions that assemblies cross in one piece.** In the hardest group (20 to 40% readable) 12 of the 23 regions looked at were replaced, most of them because too few assemblies cross them or because GRCh38 itself has no clear end there. In the other two groups it was 4 of 15 and none of 11 ([check](FRONTIER_DUPLICATED_REGIONS_PANELS.md#result-of-step-1)). The replaced ones are probably the most rearranged, and nothing here applies to them.
- Nothing about places that failed the screen, such as SMN, or about regions over 1.5 Mb.
- Nothing about sequence that the assemblies do not resolve. The share of duplicated bases that could be judged stands beside every result.
- The truth and the reads come from the same cell lines, so a change that arose in culture counts as a true one.
- PanGenie reads all four panels. Another genotyper may rank them differently.
