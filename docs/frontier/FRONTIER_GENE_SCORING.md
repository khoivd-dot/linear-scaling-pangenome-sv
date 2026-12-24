# Gene benchmark: scoring rules and adjudication plan (B06)

Status: **draft, not frozen.** The rules below are implemented and tested on invented data. Real calls have been used once, on 22q11.2 development data, to choose three matching settings. No SMN or CYP2D6 call has been scored. They freeze when Khoa approves them, before any calibration or final label is opened. After that, changes go in a Deviations section.

Code, in `pipeline/benchmark/frontier/gene_benchmark/`: `match.py` compares calls with the reference, `score.py` counts and estimates, `check_results.py` rechecks a finished report without using either, `calibrate.py` measures on development data what the open rules need. Row formats and the names of arms and endpoints are in `schema.py`. Tests: `tests/test_gene_score.py`, `tests/test_gene_calibrate.py`.

## Primary question

At SMN1/SMN2, among independently verified small variants whose paralog is known, how much does B+ change the share found on the correct paralog compared with A+, on held-out reads?

For donor *i* with at least one such event, N*ᵢ* is the number of eligible events and C*ᵢ* the number an arm finds on the correct paralog. The estimate is the mean over donors of C*ᵢ*/N*ᵢ* for B+ minus the same for A+. Every donor has equal weight. The pooled share of events is reported beside it as a sensitivity analysis.

N*ᵢ* includes events the arm missed, did not call, put on the wrong copy or lost to a failed run. A donor with no eligible event is left out of this mean and stays in the false-call analysis. If no donor has one, the estimate is `None`.

## What counts as one event

- One unit is one sequence change on one paralog. A change carried by two copies of SMN1 is one unit with dose 2. The same change on SMN1 and on SMN2 is two units.
- Small variants are under 50 bp and structural variants (SVs) are 50 bp or more, by the longer allele. A row in the wrong endpoint stops the run.
- The custodian (B02) lists the units before seeing any method's output. Units absent from the source panel stay in.
- Absence of a change is known only inside the donor's callable mask, or at a unit the custodian marked absent. Everywhere else an extra call is unverified.

## Matching

**Sequence first.** Calls and reference units are applied to a local window between vetted anchors and compared as sequence. A shifted, padded, split or merged description of the same haplotype is therefore equal. This step tests every homologous copy and ignores which copy the method claims.

- Several records match one unit jointly only if they are known to share a haplotype. If they would match but are unphased, the unit is `missed.unphased` and the calls are unverified.
- One exception, added on 23 December 2026 after the CYP2D6 pilot was read and before any SMN call existed: when all the records an arm has in a cluster together spell exactly what all the reference units there spell, they match (`whole_cluster`). Nothing is picked out, and records known to lie on different haplotypes are still refused. The readout does not phase, so without this an arm lost credit for writing a haplotype in other pieces than the reference does. The first four runs on 22q11.2 below were made without it; the [fifth](#fifth-result-the-changed-matching-rule-on-22q112-2026-12-24) repeats them with it.
- Phase counts only inside one phase set. Records in different phase sets are treated as unphased, and a change reported in two sets has an open dose. This was added on 24 December 2026 for calls from long reads. No call scored so far came with more than one phase set, so no result changes.
- Two different edits that touch the same bases of one haplotype earn no credit (`missed.conflict`, `conflict_call`).
- A change moves between copies only where the copies align and have the same reference bases. At a position where SMN1 and SMN2 differ, a change on one is a different change on the other.
- Joint search stops at 6 changes per side within one cluster. Units beyond that are `missed.search_limit` and counted separately.

**Copy second, one to one.** Each reference unit ends in one class:

| Class | Meaning | Detected | Correct copy |
|---|---|---|---|
| `correct_copy` | claimed on the copy that carries it | yes | yes |
| `wrong_copy` | claimed on a copy verified not to carry it | yes | no |
| `over_placed` | claimed on the right copy and also on one verified not to carry it | yes | no |
| `placement_unverified` | claimed on another copy where the reference is incomplete | yes | no |
| `unassigned` | called, copy left open | yes | no |
| `missed.<reason>` | absent, no_call, unsupported, failed, no_record, unphased, conflict or search_limit | no | no |

`detected` is used when the reference itself does not know the copy. Such units count for detection only.

`over_placed` is stricter than the plan's text. Without it, a method could report every change on both paralogs and score full copy-correct recovery. The plan says equally supported placements stay ambiguous, and this rule applies that to a method's own output. It costs nothing when the extra claim sits where the reference is incomplete. The report also prints the lenient result, where `over_placed` counts as correct (`copy_correct_lenient`, `effect_lenient`). No decision uses it.

The readout can also read a change on both genes when it has a place on only one of them, because the genes differ there. It then writes one row with the flag `also_on_a_gene_without_position`. Such a call counts as `over_placed` too, unless the reference has the change on both copies or has no open mask on the other gene. The method has again not decided between the genes, and one row must not earn more than two. There is no second row that a reference could contradict, so the flagged call adds nothing to the false calls or to the error share. This was added on 23 December 2026, before any pilot call was scored.

**Structural variants** first use the same exact comparison. Remaining SVs match one to one under a tolerant rule: same kind (deletion, insertion, inversion, substitution), both ends within 500 bp, size ratio at least 0.7 and sequence similarity at least 0.7. These are the thresholds `tier3/score_vs_truth.py` passes to Truvari. The exact-only result is always printed beside it. An SV call between 30 and 49 bp cannot match a 50 bp event here, unlike in the Tier 3 scoring.

## Measures

| Measure | Numerator / denominator |
|---|---|
| Detection | units with any sequence match / all present units |
| Copy-correct recovery | `correct_copy` / present units with a known copy |
| Wrong-copy burden | `wrong_copy` / the same denominator, and / definite assignments. A second line adds `over_placed` |
| Precision | claims on the correct copy / claims the reference can judge, with low and high bounds that count unverified claims as wrong or right |
| False calls | claims on a verified-absent copy, per donor returned and per callable Mb. Calls within 10 bp on one copy count once, also when they are right changes reported on a copy too many |
| Dose | exact / correct-copy units with a known dose |
| Counts, structures, star alleles | exact / all resolved specimens, and / called. A failed run stays in the first denominator. Homologs may swap. Tandem order and repeated copies may not |
| Not fully resolved | a value marked partial is never exact, for example when a tool chose the arrangement of three or more CYP2D6 copies by convention |
| Same copies | the same alleles with the arrangement ignored and the deletion `*5` left out / all resolved specimens. According to the B05 module, published Cyrius concordance is counted this way, so only this level compares with it |
| In options | the truth is the printed value or one of the listed alternatives / all resolved specimens. A list that contains the truth is `set_compatible`, never exact |
| Alleles a tool cannot report | specimens listed in `cannot_report` stay in every denominator above. Exact agreement without them is printed beside it |
| Dosage | absolute deviation per exon block. Whole-count agreement only after `max_distance` is set; anything farther from a whole count is gray, and never scored where the assay itself is gray |
| Extra calls | claims one arm makes and the other does not: correct, wrong copy, unassigned, contradicted, unresolved, with bounds. Here every wrong change counts by itself, also where neighbours are one false call above |

An arm that lacks an endpoint is left out of that endpoint's plan. It does not score zero.

## Uncertainty and decisions

- Intervals resample whole families, keeping both arms of a donor together: percentile method, 10,000 replicates, one fixed seed.
- If every donor has the same difference, resampling gives an interval of width zero. The code then uses 1 − (α/2)^(1/F) for F families, the largest share of unseen, different families still compatible with the data. For false calls, which have no maximum, it gives no interval.
- Below the minimum number of families there is no interval, only the estimate with wins, losses and ties.
- For one yes/no result per independent family, `discordance()` gives the exact paired test and a conservative interval. It is skipped if relatives are present.
- The primary contrast is the only confirmatory test. Everything else is secondary or exploratory.

"Added value" needs the lower bound of the benefit above its margin and the upper bounds of all three harms at or below their limits: wrong-copy plus over-placed share, false calls per donor, and share of units with no answer.

**Not set yet.** `minimum_families`, `minimum_informative_families`, `benefit_margin`, `wrong_copy_limit`, `false_calls_limit` and `lost_coverage_limit` are null. While any is null, the scorer's decision reads "exploratory: a limit is not set". The next section says how each gets its value. [FRONTIER_GENE_DECISIONS.csv](FRONTIER_GENE_DECISIONS.csv) lists what is proposed and still blank for every endpoint, and [FRONTIER_GENE_PILOT_GATE.md](FRONTIER_GENE_PILOT_GATE.md) says how the pilot will be read.

## How the open rules are chosen

On 2026-12-23 Khoa asked for these rules to come from real data. The selection rules below were written the same day, before `calibrate.py` was run on any real call. The cutoffs in them (0.1%, 0.5%, 95%, 93%, one half, the floors of 0.01 and 0.1, and the ceilings of 0.05 and 0.5) are Claude's proposals. The 90% power is the plan's. Khoa approves them together with the resulting values.

Only development people are used. The values are fixed before any calibration or final label is opened. If the data cannot settle a rule, it stays open and the comparison stays exploratory.

| Open rule | Real data it needs | How the value follows |
|---|---|---|
| Cluster gap (was 50 bp) | calls and phased truth of development people | the smallest of 10, 20, 50, 100 and 200 bp whose number of matched units is within 0.1% of all units of the best one |
| Changes per joint search (was 10) | the same | the smallest of 6, 8, 10 and 12 that leaves at most 0.5% of units as `missed.search_limit`. If none does, the search itself has to change |
| False-call gap (now 10 bp) | the same | 10 bp stays if the arm with more false calls is the same at 0, 10, 30 and 50 bp. Otherwise false calls are reported at all four gaps and decide nothing |
| `over_placed` counts as wrong | SMN and CYP2D6 development calls, with raw-read review (AI-reviewed, see the adjudication plan) of up to 100 randomly drawn `over_placed` units | the strict rule stays if the review confirms that the extra copy lacks the change in at least 95% of the units it can settle. Otherwise the reference is not good enough to say so, and these units become `placement_unverified` |
| `benefit_margin` | A+ and B+ run again on the same development donors with the second graph build, which the pilot estimate already includes | the larger of 0.01 and the upper 95% bound, over families, of the rerun noise. 0.01 is the smallest gain that counted in the pre-registered 22q11.2 tests, there on F1 |
| `wrong_copy_limit`, `lost_coverage_limit` | the same reruns | the larger of 0.01 and the rerun noise of that measure. Noise above 0.05 leaves the limit open |
| `false_calls_limit` | the same reruns | the larger of 0.1 calls per donor and the rerun noise. Noise above 0.5 leaves the limit open |
| `minimum_families` | per-donor results of all development donors, one donor per family | the smallest number tried (5 to 60; 50 and 59 were added on 2026-12-23) from which the 95% interval holds the true mean in at least 93% of simulated studies, for the benefit and for each harm, and at which 90% of studies clear the benefit margin when the true gain is half the development gain |
| `minimum_informative_families` | the same simulation | families in which the two arms differ. 95% of the simulated studies of the chosen size have at least this many, so a final study with fewer is not the study that was planned |

Changed later on 2026-12-23, still before any real call was analysed: the power target went from 80% to the plan's 90%, and `minimum_informative_families` now means families in which the arms differ, as the scorer already counted them. The first version meant families with an eligible event. Harm limits now use the mean noise under a ceiling; the first version used the upper bound, which would have let a noisy pipeline pass a safety limit more easily.

Rerun noise is the mean, over donors, of the absolute change in B+ minus A+ when nothing but the graph build changes. Variation from drawing other reads is not measured, so the noise may be understated. With few families the upper bound is wide, which makes the benefit harder to show. A harm limit uses the mean instead, with a ceiling, because a wide bound there would make a harmful method easier to pass. A second genotyping run on the same input is not a rerun in this sense: the two archived path-walk call files of the one person checked are byte-identical.

If the minimum number of families is larger than the number B01 finds eligible, the primary comparison is reported as exploratory. The number is not lowered to fit.

**What 22q11.2 can settle now.** `calibrate_22q.sh` runs the first three rows on the archived Test 2 calls of ten HPRC people and their phased assembly truth. It also runs the family simulation on their recall inside segmental duplications, as a trial of the interval. These people and their results have been seen before, so they are development data only. The region has no SMN or CYP2D6 copy to assign, so it says nothing about `over_placed` or about the size of any margin. The three matching constants are checked again on SMN development calls before the freeze.

### First result: 22q11.2, 2026-12-23

`calibrate_22q.sh` ran once on Google Cloud, on ten people with 56,363 true small changes, each looked for in two call sets (112,726 in all). Files: `constants_22q_run1.json` and `families_22q_run1.json` in `docs/results/gene_benchmark/`.

| Setting | What the calls showed | Value by the rule |
|---|---|---|
| Cluster gap | 95,375 matched at 10 bp, 95,367 at 50 bp, 95,305 at 200 bp. All lie within the allowed 0.1% (113) | 10 bp |
| Changes per joint search | over the limit: 0.64% at 6, 0.46% at 8, 0.33% at 10, 0.21% at 12 | 8 |
| False-call gap | the standard panel makes more false calls than path-walk at 0, 10, 30 and 50 bp | 10 bp |

These values went into `match.py` that day. The second run below changed the joint search to 6. They were tested one at a time from the old settings. Together they cannot put more units over the limit than 8 changes did at 50 bp, because a smaller gap only splits clusters. The settings hardly matter here: they move at most 70 of 112,726 matches.

As a check on the matcher, path-walk's recall inside segmental duplications exceeds the standard panel's by 6.0 points here (77.1% to 83.1%), against 6.4 points in the committed vcfeval results for the same people (71.5% to 77.9%). vcfeval also requires the right genotype, so its levels are expected to be lower.

**Families, first version.** With about 2,000 changes per person, 20 families met both targets. With 1, 3 or 10 changes per person, no size up to 60 did, and power stayed at or below 14%. This version drew the two arms' errors independently. That is wrong for two methods run on the same reads, and it understates power. **Do not use or quote the family numbers in `families_22q_run1.json`.** The file is kept only as a record of the first run.

**Correction made after seeing that result.** The simulation now takes the events on which the two arms really disagree and keeps that share when the gain is halved. It also tries 30 and 100 changes per person. The targets are unchanged. The second run below uses it.

### Second result: 22q11.2, 2026-12-23

The same job ran again on the same ten people, from the first run's settings and with the corrected simulation. Files: `constants_22q_run2.json` and `families_22q_run2.json`.

**Joint search is now 6 (dated change, 2026-12-23).** The written rule takes the smallest value that leaves at most 0.5% of units over the limit. At the old 50 bp gap that was 8. At the 10 bp gap now in force, 6 leaves 0.24%, so the rule gives 6. The rule did not say what to do when one setting changes the answer for another. It is now applied again from the chosen settings until none changes. The cluster gap and false-call gap came out the same. Moving from 8 to 6 loses 11 of 95,375 matches and flags 117 more units.

The final combination (10 bp, 6, 10 bp) was itself tried in this run. The two gaps were not varied around it. The cluster gap is expected to hold, because this combination gives 95,364 matches and the best of every setting tried in either run is 95,375, which is inside the allowed 113.

**Families.** The interval must hold the true mean in at least 93% of simulated studies from that size on, and 90% of studies must clear the 1-point margin. The simulated gain is 2.9 points, half of what these ten people showed.

| Changes per person | Smallest size that meets both | Power at 60 families |
|---|---|---|
| all (about 2,000) | 25 families | 1.00 |
| 100 | 40 | 0.98 |
| 30 | none up to 60 | 0.64 |
| 10 | none up to 60 | 0.28 |
| 3 | none up to 60 | 0.14 |
| 1 | none up to 60 | 0.09 |

So the number of usable changes per person can decide whether the primary question is answerable. How many SMN changes a development person has was not known when this was written; the third run below uses the real count. If the count is near 10 and the gain is no larger than here, the primary comparison would be exploratory at any size tried. The SMN gain and the way the arms disagree there may differ from 22q11.2, so `minimum_families` stays unset until SMN development results exist.

### Third run, planned 2026-12-23: the real number of SMN changes

This paragraph was written before the run. B02 counted usable SMN changes in 38 people the project had already used: quartiles 24, 36.5 and 45.75, at most 59, and none in 3 people (pull request 32). A second count leaves out bases that only match the other gene: 20, 28.5 and 39.75, at most 48. In the third run each simulated person gets a number drawn from one of these counts. A person with none is recruited and gives no value, as in the scorer. The targets, the 1-point margin and the halved gain stay as they are.

The run also reports the smallest true gain, in steps of 1 point from 2 to 50, that 50 and 59 families would show with 90% power. 59 is the largest number of candidates with a usable assembly at both SMN haplotypes. The gain is raised by scaling every development person's gain. The share of changes on which the arms disagree stays as on 22q11.2 unless the gain needs more.

Three things make these numbers optimistic. The margin may end up above 1 point once rerun noise is known. Neighboring changes on one haplotype tend to be found or missed together, and the simulation treats them as independent. Some of the 59 will drop out at later checks.

### Third result: SMN counts, 2026-12-23

The run used commit fd5d842. Files: `constants_22q_run3.json`, `families_smn_counts_both.json` and `families_smn_counts_without_partner.json`. The number of changes per person is real SMN data. The gain and the way the arms disagree still come from 22q11.2, so this is not an SMN result.

No size up to 60 families meets the targets at the simulated gain of 2.9 points, so `minimum_families` stays unset.

| Families | Power, all usable changes | Power, without partner-gene bases |
|---|---|---|
| 30 | 40% | 34% |
| 40 | 52% | 44% |
| 50 | 57% | 50% |
| 59 | 62% | 53% |

| Smallest gain shown with 90% power | All usable changes | Without partner-gene bases |
|---|---|---|
| 50 families | 4 points | 5 points |
| 59 families | 4 points | 5 points |

Gains were tried in steps of 1 point. A normal approximation, calculated separately from the simulation, gives 90% power at 59 families and 4 points without partner-gene bases. The real limit there is close to 4, and the gap between the two columns is mostly rounding. With 59 families, 95% of studies have at least 38 (all changes) or 37 (without partner-gene bases) families in which the arms differ.

The ten 22q11.2 people showed a gain of 5.8 points before halving. An SMN gain of that size could be shown with 50 families under these assumptions, and one half as large probably could not. If changes were gained or lost in pairs, the same approximation puts the smallest gain at 59 families near 5 points in both columns. A margin above 1 point raises it by about as much as the margin rises.

The matching settings were also tested around the final combination for the first time. The rules give 10 bp, 6 and 10 bp again. The largest number of matches, 95,375, is 11 above the final setting, and the rule allows 113.

### Fourth run, planned 2026-12-23: the real number of CYP2D6 changes

This paragraph was written after the counts were known and before the run. B02 counted usable changes in 74 people the project had already used (pull request 37). The run uses three counts:

| Count | Quartiles | Most | People with none |
|---|---|---|---|
| CYP2D6 only | 9, 12, 16.75 | 26 | 8 |
| CYP2D6 and CYP2D7 | 40, 43, 49 | 67 | 4 |
| CYP2D6 and CYP2D7, without bases that only match the other gene | 24, 26.5, 32 | 43 | 4 |

The first count fits a question about CYP2D6 itself. Most changes in the other two lie on CYP2D7, which makes no working enzyme. Hybrid copies add no small change to any count.

Everything else stays as in the third run: the targets, the 1-point margin, the halved gain, and the gain and disagreement taken from 22q11.2. More people qualify here, so the run adds 80, 97, 115 and 132 families and reports the smallest gain for 50, 59, 80, 97, 115 and 132. 132 is the number of candidates with a usable assembly at both CYP2D6 haplotypes at 5 kb, which matches how the 59 for SMN was counted. At 100 kb the numbers are 97 for CYP2D6 and 52 for SMN. The three reasons for optimism given above apply here too. Candidates who are related share a family, which lowers the number of families further.

### Fourth result: CYP2D6 counts, 2026-12-23

The run used commit c88e3ed. Files: `families_cyp2d6_counts_cyp2d6_only.json`, `families_cyp2d6_counts_both.json` and `families_cyp2d6_counts_without_partner.json`. The constants file equals the third run's apart from the run times, so it is not stored again. As with SMN, only the counts are real CYP2D6 data.

No size up to 132 families meets the targets at the simulated gain of 2.9 points.

| Families | Power, CYP2D6 only | Power, both genes | Power, both without partner-gene bases |
|---|---|---|---|
| 59 | 27% | 59% | 40% |
| 80 | 31% | 71% | 49% |
| 97 | 35% | 76% | 53% |
| 115 | 35% | 84% | 59% |
| 132 | 41% | 89% | 64% |

| Smallest gain shown with 90% power | CYP2D6 only | Both genes | Both without partner-gene bases |
|---|---|---|---|
| 50 families | 8 points | 5 points | 6 points |
| 59 families | 8 points | 4 points | 6 points |
| 80 families | 7 points | 4 points | 5 points |
| 97 and 115 families | 6 points | 4 points | 5 points |
| 132 families | 6 points | 3 points | 4 points |

Compared with SMN at its largest size, 59 families, CYP2D6 with CYP2D7 is stronger because more people qualify. At 132 families it just misses the power target (89%). At equal numbers of families the two are close when all changes count. A question about CYP2D6 alone is weaker than SMN even with 132 families, because half of the people have 12 usable changes or fewer.

For CYP2D6 alone the intervals held the true mean in 92 to 93% of studies at 50 families or more, where 95% is the aim. Its power is therefore slightly flattering: the normal approximation gives 31% at 132 families where the simulation gives 41%. For the other two counts the approximation agrees with the simulation to within 7 points of power at 59, 97 and 132 families. If changes were gained or lost in pairs, it puts the smallest gain at 132 families near 7 points for CYP2D6 alone, 4 for both genes and 5 without partner-gene bases.

The primary measure gives every person equal weight, so people with few changes add much of the noise. For CYP2D6 alone, 8 of the 74 have one to five changes. Weighting people by their number of changes would lower the smallest gain for CYP2D6 alone at 132 families from about 5.2 to 3.8 points by the same approximation. That answers a slightly different question, the gain per change and not per person. It has not been adopted, and changing the primary measure would need Khoa's decision before any final case is scored.

### Fifth result: the changed matching rule on 22q11.2, 2026-12-24

The run repeats the trials on the same ten people with the rule for unphased records added on 23 December (commit 60a2abe). Files: `constants_22q_run5.json` and `families_22q_run5.json`.

**The settings stay the same:** 10 bp, 6 and 10 bp. The final combination now gives 95,790 matches instead of 95,364. Units that failed only for a missing phase fall from 621 to 277, and false calls from 7,453 to 7,383.

**Families.** The smallest sizes that meet both targets are now 30 families instead of 25 for all changes, and 50 instead of 40 for 100 changes per person. The changed rule is not the reason: the simulated gain is still 2.9 points. The values lie at the edge of the targets. At 25 families the interval held the true mean in 92.7% of the studies, against a target of 93%. At 40 families and 100 changes, 89.5% of the studies cleared the margin, against a target of 90%. This run also tried 50 and 59 families, which the second run did not. With 30 changes or fewer, no size up to 60 is enough, as before.

The simulations with the SMN and CYP2D6 counts were not repeated.

### The pilot's rerun noise is provisional

Written on 2026-12-23, before the pilot ran. The pilot reads four test people from four families on two graph builds. In the simulations above, intervals from 5 families held the true mean in only 81 to 83% of studies. An upper bound from four families would therefore be too low too often. The pilot's noise values are printed as provisional and fill in no limit. How many development families are enough is still open.

## Adjudication plan (for B12)

1. Take all units and claims where the arms disagree, plus random samples of three groups: shared correct calls, units missed by both arms, and callable regions with no call. Fix the strata and sampling probabilities before predictions are opened, and store each packet's probability.
2. The custodian shuffles the packets and removes the method name, support rank, confidence and cohort.
3. Two Opus agents separately judge three things: is the change present, on which copy, and is the evidence enough. Neither has seen this project's results or the other's answers, and both must first pass control cases with known answers. "Unresolved" is a valid final answer, and a case on which they disagree stays unresolved. The plan of 18 December asked for two qualified people; Khoa chose the two agents on 2026-12-23. Every result that rests on their votes is labelled "AI-reviewed" and is never called expert or human review. Two agents of the same model can share a mistake, so their agreement is not independent confirmation. That note stands beside any agreement figure.
4. The original reference and score do not change. Corrections go in a second, versioned analysis with both denominators.
5. If only a sample is reviewed, estimates are weighted by the inverse of the sampling probability. That code will be written with B12, once the strata exist.

A review of discovered calls alone can estimate how many are confirmed. It cannot estimate recall.

## Running it

```bash
python3 pipeline/benchmark/frontier/gene_benchmark/score.py BUNDLE.json REPORT.json LEDGER.jsonl
python3 pipeline/benchmark/frontier/gene_benchmark/check_results.py BUNDLE.json REPORT.json LEDGER.jsonl
```

BUNDLE.json has seven parts, and one optional:

| Part | Content |
|---|---|
| `protocol` | `run_id`, `plan` {endpoint: [arms]}, `contrast` ["B+", "A+"], `partition`, `replicate`, `seed`, `bootstrap`, `alpha`, `limits`, optional `max_distance` {endpoint: farthest a dosage may lie from a whole count, below 0.5} |
| `cohort` | `specimen_key`, `donor_key`, `family_cluster`, `partition` for everyone, panel donors included |
| `windows` | `window_key`, `copy_key`, `contig`, `start`, `strand`, `sequence`, `blocks` (ungapped [local start, shared start, length] pieces aligning the homologous copies) |
| `masks` | `specimen_key`, `endpoint`, `callable_mask_id`, `intervals` [[contig, start, end]] |
| `reference`, `prediction`, `execution` | `schema.py` rows. For a failed or unsupported cell the prediction row is optional and must repeat the execution status |
| `cannot_report` | optional, {endpoint: {arm: [specimens]}}: the reference value uses an allele the tool's dictionary lacks |

Development bundles also feed `calibrate.py`: `donors` lists the per-donor results, `families` simulates studies from them, `limits` compares two graph builds, `readout` picks the pilot's readout rule, and `gate` runs the pilot's checks. The usage text at the top of the file has the exact commands.

The report has aggregate counts. The ledger and bundle name specimens and stay in the private workspace. Small counts in the report still need disclosure review before release.

The run stops on a family that crosses partitions, two specimens of one donor, a missing or unplanned execution cell, a duplicate key, a reference allele that does not fit the window, a change listed twice on one copy, or a failed run that has predictions. The checker tests every ledger row against the sequences with its own code, recounts the headline numbers and compares the bundle's hash. It does not recheck bootstrap intervals or SV matches made under the tolerant rule.

## Limits of this version

- Phase between separate events (cis or trans) is not scored for small variants. `phase_supported` is always null.
- One graph replicate is scored per run. A rule for combining replicates must be registered first if graph variability turns out to matter.
- The 10 bp cluster gap, the limit of 6 changes and the 10 bp false-call gap come from 22q11.2, where joint matches are rare. SMN calls may need other values.
- The family simulation draws one donor per family, so it does not model relatives in the same study. It reuses the no-call and failure rates of the development donors and adds none.
- Precision in the report includes right claims made where the mask is closed, while wrong claims there are only "unresolved". It can therefore look too high in people with a small mask. The low and high bounds printed beside it cover this. The pilot's error share leaves such claims out.
- A failed run makes no false calls, so in the paired comparison an arm that fails on some people looks safer by that measure. The failure is charged as lost coverage, and the table gives false calls per donor returned.
- A hybrid copy has no window of its own unless B02 supplies one. Until then, extra claims on it are unverified.
