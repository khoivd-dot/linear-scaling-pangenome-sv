# Duplicated regions: would a panel of 100 haplotypes hold more of a person's changes? (B06, B09)

Status: **rules of 27 December 2026, written before anything was counted.** The count costs at most $1 (estimate) and needs no graph, no reads and no test person. It decides one thing: whether two larger panels are worth building.

PanGenie can only find a change that some panel haplotype has. In the 21 regions of the [trial of smaller sites](FRONTIER_DUPLICATED_REGIONS_SITES.md), 9.3% of the ten development people's true single-base changes are in no haplotype of path-walk's panel, and 11.3% in none of HPRC's route. More haplotypes would lower that share. How far is not known.

## The count

1. **Regions and people.** Those 21 regions and the ten development people. Both were used several times, so the count supports no claim about any method.
2. **Panel people.** Our 20, then 30 more from HPRC Release 2. B02 draws the 30 by a seed. The list itself stays private; its SHA-256 is on main before the count, so that it can't change afterwards: `9087b6920f0622b60960c37975308d4e255e08a029a5dca124c449edfa17f3cd`, for 40 names, one a line, in the order drawn. The last ten are spares. One is used only when HPRC has no alignment for one of the people before it, and the page with the result says how many were used. None of them is a development or test person of any study here, or a close relative of one, or a close relative of the 112 people kept for new tests.
3. **One kind of file.** Every haplotype is read from HPRC's published alignments to GRCh38, our 40 and the ten people's included. Files made in different ways can write one change at two places, and it would then look missing.
4. **Which changes count as true.** Single-base changes of the ten people, at places that the trial already judged and where both of the person's haplotypes are aligned exactly once.
5. **Which haplotypes count.** Only people who could enter a panel of the region. Of our 20, these are the ones in the panel we built, 16 to 20 of them. A new person needs both haplotypes across the window: both ends on one contig, each once and on the same strand. That is the [panels' own rule](FRONTIER_DUPLICATED_REGIONS_PANELS.md), as far as an alignment shows it: exactly one alignment of the haplotype overlaps the 45 kb end by 10 kb or more and covers at least half of it, and the ends are half to twice as far apart as in GRCh38. An N in a stretch without alignment can't be seen. A haplotype that is not aligned at a place does not have the change.
6. **The share.** For each region, the share of true changes that no haplotype has, all ten people together. Then the mean over the 21 regions, each with the same weight.
7. **40, 60, 80 and 100 haplotypes.** The 40 are always in. For 60 and 80, the share is the exact mean over all ways to choose 10 or 20 of the 30 new people: if *c* of the 30 can enter the panel and carry a change that our 40 lack, it stays missing with chance C(30-*c*, 10)/C(30, 10) for 60. This needs no random order. "40" and "100" are the numbers drawn; a region can hold fewer.

## What decides

**The larger panels are worth building if the share falls by at least 2.0 points from 40 to 100 haplotypes in the mean over the regions, and by at least 1.0 point in the median region.** Otherwise the idea ends here. The second condition is there so that two or three regions cannot decide it alone.

- **Why 2 points.** With path-walk's panel, 94% of the true changes that some haplotype has were found. So 2 points can add at most about 1.9 found changes in 100, or about 1 point of F1, if the added haplotypes do no harm. With ten people and about 20 regions, the last two trials had intervals of 0.5 and 0.9 points to each side. A smaller gain would probably stay open.
- **What I expect.** About 3 points, if the shares keep falling as they did from 20 to 40 haplotypes. That is a guess.
- **A check comes first.** In the panels we built, the mean over the 21 regions is 9.6% for path-walk and 12.0% for HPRC's route. If the count at 40 haplotypes is more than 3 points below the first or above the second, nothing is decided until the reason is found.

The page with the result also gives, without deciding anything on them:

- each region's share at 40 and 100, how many haplotypes it had, and how many of our panel people would cross by the reading of rule 5;
- the same count with the trial's own truth files in place of rule 4. The trial made them by aligning each person's own sequence of the window, not from HPRC's alignments, so the two can differ;
- how many single-base changes the 40 and the 100 haplotypes offer that none of the ten people has, over the whole region, also where a person could not be judged. More of them means more ways for PanGenie to be wrong.

B07 writes the program and tests it on invented data. I count again with my own program before the answer is used. Nothing about a single person is published.

## If the answer is yes

Building is a separate step with its own rules, and B00 decides on its cost. B07 estimates $10 to $16 for both panels together, genotypes included. Three things are fixed now:

- **Both routes get the same people,** and the same [step for rare long calls](../methods/PATHWALK_GUIDE.md#rare-long-deletions).
- **PanGenie's choice of haplotypes is set by hand,** once to 15 and once to all. Left alone, version 4.2.1 chooses only when it counts more than 100 haplotypes, GRCh38 included ([source](https://github.com/eblerjana/pangenie/blob/v4.2.1/src/commands.cpp)). A region that lacks even one of the 50 people would stay below that and be treated differently from the others.
- **It is a trial on development people.** One [earlier test](FRONTIER_E6.md) of a single region got slightly worse calls from 100 haplotypes than from 40, with another mapping setting, so a gain can't be taken for granted. A claim would need unused people and regions. The [proposed new test](FRONTIER_DUPLICATED_REGIONS_NEW_TEST.md) stays at 40 haplotypes.
