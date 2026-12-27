# Duplicated regions: result of the main test (B13)

Status: **scored and read once, on 26 December 2026, and [computed a second time](#the-second-computation) by a separate program with the same result.** The [rules](FRONTIER_DUPLICATED_REGIONS_SCORING.md) were written before any read of the 25 test people was opened. All numbers are in [`region_scores_main.json`](../results/region_scores_main.json).

**The main question is not settled. In 60 duplicated regions drawn at random, path-walk is 0.8 points of F1 behind HPRC's route on average, with a 95% interval from 2.6 points behind to 1.0 ahead.** To count as "no worse", the whole interval had to lie above -1 point. The first of the four steps is therefore not shown, and the testing ends there. The study shows no gain of path-walk over HPRC's route, and none over the standard export may be claimed.

## The four steps

F1 in points, with 25 people. Every number is path-walk (`--exact`) minus the other panel, all read by PanGenie from the same 30x short reads.

| Step | Against | Had to be | Mean gain (95% interval) | Regions ahead / behind | Result |
|---|---|---|---|---|---|
| 1 | HPRC's route (Minigraph-Cactus) | no worse | -0.78 (-2.61 to +1.04) | 25 / 31 of 60 | **not settled, so not shown** |
| 2 | the standard export | better | -0.43 (-2.45 to +1.59) | 44 / 16 of 60 | not tested |
| 3 | the same without the 10 kb limit | better | +3.43 (+1.24 to +5.63) | 49 / 8 of 57 | not tested |
| 4 | HPRC's route | better | the same as step 1 | | not tested |

- **Steps 2 to 4 are descriptions.** The interval of step 3 lies above zero, but that is no finding of this study, because step 1 had to hold first.
- **Step 3 has 57 regions**, because the panel without the 10 kb limit could not be built in three. In the same 57 regions path-walk is 0.3 points behind the standard export (-2.3 to +1.7).
- **Against the standard export path-walk is ahead in 44 of 60 regions and still behind on average.** It wins by little in many regions and loses by a lot in a few.

Mean F1, with the groups weighted as in the test:

| | 20 to 40% readable (15 regions) | 40 to 60% (20) | 60% or more (25) | All |
|---|---|---|---|---|
| Standard export | 72.6 | 83.3 | 87.2 | 82.4 |
| Path-walk `--exact` | 70.5 | 82.7 | 87.7 | 82.0 |
| HPRC's route | 71.7 | 83.5 | 88.3 | 82.7 |

On average 96% of the duplicated bases of a region can be judged, and at least 55% in each. In 45 regions all 25 people count, and in the others at least 20.

## Why it is not settled

**The two panels give the same result in most regions and very different ones in a few.** In 42 of the 60 regions they are within 1 point. In 10 path-walk is more than 1 point ahead and in 8 more than 1 point behind. The largest differences:

| Path-walk behind | Points | Path-walk ahead | Points |
|---|---|---|---|
| `chr15:34378802-34640716` | -32.7 | `chr19:54622824-54868186` | +15.9 |
| `chr16:14687148-15398378` | -24.9 | `chr16:74328242-74556263` | +11.5 |
| `chr1:1464080-1752193` | -15.0 | `chr2:97005694-97643144` | +7.8 |
| `chr15:30076789-30844901` | -13.4 | `chr11:4217830-4341822` | +5.6 |
| `chr1:161442834-161677104` | -8.9 | `chr17:18384910-18848096` | +4.9 |

The spread between regions is 6.9 points. The three development regions had shown 0.6, and I had planned for up to 3. With this spread, 60 regions are too few for a margin of 1 point. More people would not have helped.

### A possible cause, found after the result

**The panels differ most where one of them has very large sites.** B07 and I looked for this after we had read the scores, and the cutoffs were chosen then too. It is a lead and no finding.

In `chr15:34378802-34640716`, the largest loss, path-walk has one site that covers 179 kb of GRCh38, and each of the 38 haplotypes has its own allele there. PanGenie must pick two whole haplotypes there and cannot combine pieces of several. HPRC's route has no site over 10 kb in this region. **The reason is a rare long deletion.** Two of the 38 haplotypes in this panel lack about 146 kb each, and these two calls join all small sites under them into one. HPRC's route drops calls over 100 kb (`vcfbub -r 100000`), so the small sites stay separate and the two haplotypes count as missing there. Path-walk has no such step.

In all five regions with the largest losses, sites over 10 kb cover 53 to 336 kb more of GRCh38 in path-walk's panel than in HPRC's.

For the table, B07 added up the longest allele of every site that has an allele of 10 kb or more and at least 10 alleles. I got the same numbers with a program of my own.

| Path-walk's panel has | Regions | Mean difference in F1 | Range |
|---|---|---|---|
| at least 20 kb more in such sites | 13 | -6.2 | -32.7 to +11.5 |
| about the same (within 20 kb) | 38 | 0.0 | -0.7 to +1.1 |
| at least 20 kb less | 9 | +3.6 | -2.0 to +15.9 |

- **It works in both directions.** In `chr19:54622824-54868186` and `chr17:59921944-60221224` HPRC's route has the larger sites, and path-walk is 15.9 and 4.0 points ahead.
- **It does not explain everything.** In `chr16:74328242-74556263` path-walk has far more sequence in such sites and is still 11.5 points ahead.
- **The number of sites shows the same.** In the six regions where path-walk has under 90% as many sites as HPRC's route it is 14.9 points behind on average.
- **No sequence is missing in the largest loss:** path-walk's panel keeps every changed piece of the assemblies there. The scoring adds no loss of its own either. With the truth's alleles put in, every panel reached an F1 of at least 99.88 in every region.

If this is right, path-walk could gain by setting such long calls aside. A [trial on people already used](FRONTIER_DUPLICATED_REGIONS_SITES.md#result) finished on 27 December 2026: F1 rose by 10.1 points on average in 21 regions picked for it, and HPRC's panel gained 3.6 from the same step. A claim would need people and regions that this study has not used.

## Described, not tested

- **Without the four regions in which the panel of step 3 lost small sites:** path-walk is 0.2 points behind HPRC's route (-1.8 to +1.4), 0.6 ahead of the standard export (-1.2 to +2.4) and 2.3 ahead of the panel without the limit (+0.5 to +4.1). Path-walk's mean against the standard export changes sign here. Two of its largest losses are among these four, `chr16:14687148-15398378` and `chr15:30076789-30844901`.
- **Without `chr1:12780115-13393767`,** where PanGenie dropped a site of 109 kb from path-walk's panel: 0.8 behind HPRC's route (-2.7 to +1.0), 0.4 behind the standard export (-2.4 to +1.7).
- **Without the stretches that HMM-Flagger marks as doubtful:** no difference to the second decimal in the gains, for the six test people who have the files, in 58 regions. No sign changes.
- **PanGenie misjudged the read depth in four runs**, all in two regions: three for HPRC's route in `chr1:161442834-161677104` and one that counts for both standard panels in `chr2:111252926-111615296`. They stay in, as the rules say.

### By kind of change

Share found in the 60 random regions, all people together. The first three rows are matched by `vcfeval`, the last two by the tolerant rule.

| | Changes | Standard | Path-walk | HPRC's route |
|---|---|---|---|---|
| Single bases | 931,556 | 80.3% | 81.0% | 82.2% |
| Insertions and deletions under 50 bases | 205,104 | 66.4% | 71.3% | 72.7% |
| 50 bases to 1 kb | 4,567 | 34.6% | 52.9% | 54.4% |
| 1 to 10 kb | 1,027 | 39.7% | 75.8% | 74.5% |
| over 10 kb | 337 | 0% | 49.0% | 43.0% |

Calls that are right, by the tolerant rule: from 1 to 10 kb 90% for the standard export, 84% for path-walk and 69% for HPRC's route; over 10 kb 59% for path-walk and 55% for HPRC's route. The standard export leaves such large sites out.

## Genes

**In the 190 genes of the random regions, path-walk puts 83.4% of the changes on the right copy, HPRC's route 84.3% and the standard export 79.7%.** That is without a quality limit, and nothing is tested here. The 190 genes lie in 58 regions and hold 326,947 changes, counted once for each person.

| | Standard | Path-walk | HPRC's route |
|---|---|---|---|
| Right copy, no limit | 79.7% | 83.4% | 84.3% |
| Findings that are wrong, no limit | 8.6% | 8.7% | 8.9% |
| Quality limit from the development people | 0 | 10 | 10 |
| Right copy, with the limit | 79.7% | 77.5% | 80.0% |
| Findings that are wrong, with the limit | 8.6% | 6.2% | 6.8% |

- **The quality limits did not do what they were chosen for.** On the development people they kept wrong findings under 5%. Here they are above it for every panel. The limits stay as they were fixed.
- **Few changes go to the wrong copy.** Where a similar copy lies in the window (125 genes, 181,516 changes), it is 969 for path-walk, 1,007 for HPRC's route and 1,782 for the standard export, without a limit.
- **Whole genes only:** 188 genes in 57 regions give 79.5%, 83.3% and 84.2% on the right copy without a limit, and 79.5%, 77.3% and 79.9% with it. The rule that lets genes in with 90% inside the window changes nothing of note.
- Each gene is in the result file, with an interval if at least 20 people carry a change. Seven genes with a change in fewer than five people are named there without counts.

## Regions with a disease gene

These six were chosen for their genes. They are not averaged with the random set, and each interval speaks for its own region only. Four of them are also among the 60.

| Region | Path-walk's F1 | Against HPRC's route | Against the standard export |
|---|---|---|---|
| `chr16:70811384-71168670` (*HYDIN*) | 82.1 | 0.0 (0.0 to 0.0) | +0.1 (-0.2 to +0.3) |
| `chr2:111252926-111615296` (no gene result) | 81.6 | +0.1 (-0.3 to +0.4) | +1.1 (+0.1 to +2.1) |
| `chr3:93808617-93932902` (*PROS1*) | 85.2 | 0.0 (0.0 to 0.0) | -0.7 (-1.3 to -0.2) |
| `chr4:8941476-9800170` (*DRD5* and others) | 74.1 | +2.5 (+0.6 to +4.3) | +1.20 (-0.03 to +2.43) |
| `chr1:1464080-1752193` (*ATAD3A* and others) | 63.9 | -15.0 (-20.1 to -9.9) | -20.2 (-27.2 to -13.2) |
| `chr1:161442834-161677104` (*FCGR3A* and others) | 48.9 | -8.9 (-15.6 to -2.2) | -17.9 (-24.3 to -11.5) |

The plain mean over the six is -3.6 against HPRC's route and -6.1 against the standard export. No gene here is called safe for clinical use. In the 37 genes of the set, path-walk puts 72.3% of the changes on the right copy without a limit, HPRC's route 71.7% and the standard export 74.4%. Of the findings 13.5%, 13.5% and 9.3% are wrong. With its limit path-walk falls to 57.9%, HPRC's route to 66.7%.

## What I had expected

[Written on 24 December](FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-i-expect), before any read was opened:

- **Less than 1 point of difference to HPRC's route.** The mean fits, but the interval is far too wide to confirm it. "No worse" was called likely if regions differ little, and they differ a lot.
- **A gain of 1 to 5 points over the standard export.** That was wrong. The mean is -0.4.
- **That keeping more of the assemblies' sequence makes a better panel.** Path-walk's panels keep 99.6% of the changed pieces in the 60 regions, HPRC's 99.1% and the standard export 97.1%, and path-walk does not come out ahead. How the sequence is cut into sites seems to matter as well.

## How it was run

- **62 regions were run:** 60 random ones and two that are there only for their disease gene. One drawn region was [replaced](FRONTIER_DUPLICATED_REGIONS_PANELS.md) before any read was opened: `chr7:76433861-77179654` for `chr1:248420939-248670880`, where only 47% of the duplicated bases can be judged.
- **The check passed in all 62 regions.** No region was left out and no genotyping run counts as failed.
- **The first scoring run [stopped by its own check](FRONTIER_DUPLICATED_REGIONS_SCORING.md#the-first-scoring-run-stopped)** and nobody had opened a score. After the repair all regions were scored again. A program has now compared the 50 regions that had been finished: 6 differ, in 14 of 4,884 rows of person and panel, and no F1 moved by more than 0.22 points.
- **61 regions were scored at commit 08caa96, and `chr19:42702203-43397766` at 5706b49,** because it was slow. The later version scores people side by side. It gave the same files in three finished regions.

**One number that the rules promise is missing.** The F1 with each panel's own spelling, as in Test 2, was not computed. The program only counts how many changes kept their own spelling: 14,540 of 1.6 million for path-walk, 33,604 of 1.65 million for HPRC's route and 636 of 1.7 million for the standard export.

**Other tools:** [Locityper](FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md) puts 6.5 points more changes in the genes on the right copy than path-walk's panel when path-walk uses its quality limit, and about as many when it doesn't. Its findings are wrong about two to three times as often. ctyper and Parascopy are still to come.

### The second computation

B07 wrote a program from the rules alone, ran it before seeing this page, and compared it with the numbers here. All gains, answers and group means of the four steps are the same, and so are the counts of regions ahead and behind, the mean F1 of every region, the six regions with a disease gene, the two readings with regions left out, and the comparison of the two scoring runs.

Its intervals differ by up to 0.03 points, against HPRC's route -2.64 to +1.07. It takes the spread of the regions for each group apart, and the program of this study pools the three groups. With pooling it gives the same intervals. No answer depends on this.

B07 did not compute again the table by kind of change, the genes and the reading without Flagger's stretches.

## What this does not say

- It speaks for duplicated regions that assemblies cross in one piece and that short reads can partly read. The most rearranged ones were replaced before the study, and [other limits](FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-the-result-will-not-say) apply.
- "Not settled" is not "equal". A loss of up to 2.6 points against HPRC's route fits these data.
- PanGenie read all panels. Another genotyper may handle large sites better.
