# Duplicated regions: would a panel of 100 haplotypes hold more of a person's changes? (B06, B09)

Status: **no answer yet. A first count stopped at its own check on 28 December 2026, and the rules for a second one are below.** Nobody has computed or seen a number for more than 40 haplotypes. The [first count](#the-first-count) is described at the end. The second costs at most $1 (estimate) and needs no graph, no reads and no test person. It decides one thing: whether two larger panels are worth building.

PanGenie can only find a change that some panel haplotype has. In the 21 regions of the [trial of smaller sites](FRONTIER_DUPLICATED_REGIONS_SITES.md), 9.3% of the ten development people's true single-base changes are in no haplotype of path-walk's panel, and 11.3% in none of HPRC's route. More haplotypes would lower that share. How far is not known.

## The count

1. **Regions and people.** Those 21 regions and the ten development people. Both were used several times, so the count supports no claim about any method.
2. **Panel people.** Our 20, then 30 more from HPRC Release 2. B02 draws the 30 by a seed. The list itself stays private; its SHA-256 is on main before the count, so that it can't change afterwards: `9087b6920f0622b60960c37975308d4e255e08a029a5dca124c449edfa17f3cd`, for 40 names, one a line, in the order drawn. The last ten are spares. One is used only when no assembly can be read for one of the people before it, and the page with the result says how many were used. None of them is a development or test person of any study here, or a close relative of one, or a close relative of the 112 people kept for new tests.
3. **One way of aligning.** Each haplotype's own sequence of the window is cut out of its assembly and aligned to GRCh38, with the program and settings that made the trial's truth. That holds for our 40 haplotypes and for the new 60. Files made in different ways can write one change at two places, and it would then look missing.
4. **Which changes count as true.** The single-base changes in the trial's own truth files, 152,148 over the 21 regions. If the program finds another number, it stops.
5. **Which haplotypes count.** Only people who could enter a panel of the region. Of our 20, these are the ones in the panel we built, 16 to 20 of them. A new person needs both haplotypes across the window by the [panels' own rule](FRONTIER_DUPLICATED_REGIONS_PANELS.md), read from the assemblies by the panels' own program. A haplotype that is not aligned at a place does not have the change.
6. **The share.** For each region, the share of true changes that no haplotype has, all ten people together. Then the mean over the 21 regions, each with the same weight.
7. **40, 60, 80 and 100 haplotypes.** The 40 are always in. For 60 and 80, the share is the exact mean over all ways to choose 10 or 20 of the 30 new people: if *c* of the 30 can enter the panel and carry a change that our 40 lack, it stays missing with chance C(30-*c*, 10)/C(30, 10) for 60. This needs no random order. "40" and "100" are the numbers drawn; a region can hold fewer.

## What decides

**The larger panels are worth building if the share falls by at least 2.0 points from 40 to 100 haplotypes in the mean over the regions, and by at least 1.0 point in the median region.** Otherwise the idea ends here. The second condition is there so that two or three regions cannot decide it alone.

- **Why 2 points.** With path-walk's panel, 94% of the true changes that some haplotype has were found. So 2 points can add at most about 1.9 found changes in 100, or about 1 point of F1, if the added haplotypes do no harm. With ten people and about 20 regions, the last two trials had intervals of 0.5 and 0.9 points to each side. A smaller gain would probably stay open.
- **What I expect.** About 3 points, if the shares keep falling as they did from 20 to 40 haplotypes. That is a guess.
- **A check comes first.** Nothing is decided, and nothing above 40 haplotypes is printed, until the count at 40 passes both of these:
    - **The mean over the 21 regions is at most 10.6%.** It is 9.56% in path-walk's panel. A direct count should lie below that, probably because a graph loses or rewrites some changes of its haplotypes. One point is allowed for places where a haplotype doesn't align.
    - **In six named regions the mean is within 1 point of 6.73%.** These are the regions where the first count kept as many true changes as the trial has, within 5%: chr1:1464080-1752193, chr7:149889694-150306674, chr12:33936581-34263890, chr12:38057136-38361819, chr15:30076789-30844901 and chr16:2534142-2691053. Two ways of aligning should agree there.

The page with the result also gives, without deciding anything on them:

- each region's share at 40 and 100, and how many haplotypes it had;
- how many single-base changes the 40 and the 100 haplotypes offer that none of the ten people has, over the whole region, also where a person could not be judged. More of them means more ways for PanGenie to be wrong.

B07 writes the program and tests it on invented data. I count again with my own program before the answer is used. Nothing about a single person is published.

## The first count

It ran on 28 December 2026 and stopped after 12 minutes. It read every haplotype from HPRC's published alignments to GRCh38. A change counted as true only where both of the person's haplotypes are aligned exactly once in those files. The mean share at 40 haplotypes was 5.59%. The rule asked for 6.6 to 15.0%, so the program ended there and did not go on to 100.

**The cause is the choice of true changes: it left out the hard places.** It kept 120,578 of the trial's 152,148 changes. Mean shares of changes that are in none of the 40 haplotypes:

| Regions | True changes and haplotypes from HPRC's alignments | The trial's truth, haplotypes from HPRC's alignments | The trial's truth, path-walk's panel |
|---|---|---|---|
| All 21 | 5.59% | 10.37% | 9.56% |
| 10 where under 80% of the changes were kept | 5.23% | 14.43% | 10.10% |
| 6 where the two numbers of changes are within 5% | 6.73% | 6.71% | 9.40% |

- **The second column is no way out.** It mixes two ways of aligning, and in the ten hard regions its share is higher than the panel's. A change can look missing there because it is written differently, or because our haplotype isn't aligned at that place in HPRC's file. More haplotypes could repair the second kind, and the gain would come out too large.
- **So the way of aligning changes.** The question is about duplicated regions, and a count that leaves out a fifth of the changes, mostly in the most difficult regions, does not answer it. That would be true whatever the share had been. With the trial's truth for the changes and the same alignment for everyone, nothing is left out and nothing is mixed.
- **The lower limit of 6.6% is gone.** It was taken from the panel, on the wrong idea that a direct count should give about the same share. In the six regions where nothing was left out, the direct count lies 2.7 points below the panel, so a correct count could fall under 6.6% as well. What the limit was meant to catch, true changes that go missing, is now checked directly by their number.
- **What decides has not changed.** It is still 2.0 points in the mean and 1.0 in the median region. The new check was written after the shares at 40 haplotypes were known, and before anything above 40 was computed.

If the second count stops at its check too, the page will say that this question can't be answered cheaply, and there will be no third.

## If the answer is yes

Building is a separate step with its own rules, and B00 decides on its cost. B07 estimates $10 to $16 for both panels together, genotypes included. Three things are fixed now:

- **Both routes get the same people,** and the same [step for rare long calls](../methods/PATHWALK_GUIDE.md#rare-long-deletions).
- **PanGenie's choice of haplotypes is set by hand,** once to 15 and once to all. Left alone, version 4.2.1 chooses only when it counts more than 100 haplotypes, GRCh38 included ([source](https://github.com/eblerjana/pangenie/blob/v4.2.1/src/commands.cpp)). A region that lacks even one of the 50 people would stay below that and be treated differently from the others.
- **It is a trial on development people.** One [earlier test](FRONTIER_E6.md) of a single region got slightly worse calls from 100 haplotypes than from 40, with another mapping setting, so a gain can't be taken for granted. A claim would need unused people and regions. The [proposed new test](FRONTIER_DUPLICATED_REGIONS_NEW_TEST.md) stays at 40 haplotypes.
