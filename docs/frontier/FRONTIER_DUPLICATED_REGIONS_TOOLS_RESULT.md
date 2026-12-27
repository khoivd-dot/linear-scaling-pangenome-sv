# Duplicated regions: how the other tools do on the genes

Status: **27 December 2026. Locityper is compared with path-walk; ctyper and Parascopy have not run on these people yet.** The people, regions and truth are those of the [main test](FRONTIER_DUPLICATED_REGIONS_RESULT.md). The [rules](FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-can-be-compared-with-each-other-tool) were fixed before the comparison was opened. What the tools cost and cover is on [another page](FRONTIER_DUPLICATED_REGIONS_TOOLS.md).

## Locityper

**Locityper finds about as many of the changes in these genes as path-walk's panel read by PanGenie, and about twice as many of its findings are wrong.** It puts 83.8% of the changes on the right copy, path-walk 83.3%. The difference is +0.5 points (-0.6 to +1.6), so neither is shown to find more. Of Locityper's findings 17.0% are wrong, of path-walk's 8.7%.

These are the 188 genes that lie whole inside a window, in 57 random regions, with 25 people and 310,874 changes. Both methods got the same reads and the same 32 to 40 panel haplotypes of a region, and neither has a quality limit here.

| Without a quality limit | Locityper | Path-walk | Difference |
|---|---|---|---|
| Changes on the right copy (**the tested number**) | 83.8% | 83.3% | **+0.5 (-0.6 to +1.6)** |
| Right copy and right genotype | 77.7% | 79.0% | -1.3 (-3.1 to +0.3) |
| Findings that are wrong | 17.0% | 8.7% | +8.2 (+6.2 to +10.4) |
| The same, without changes that kept their own spelling | 14.3% | 8.7% | |
| Changes missed | 15.6% | 15.4% | |
| of these, changes that no panel haplotype has | 8.1% | 7.5% | |

The intervals draw the 25 people again, at 5% divided by three tools. Only the first line is a test. The others describe.

### Why the share of wrong findings is given twice

Some of Locityper's haplotypes differ so much from GRCh38 that a stretch can't be aligned base by base. Its changes there keep the spelling that Locityper's output gives them, and few can match the truth. That is 10,853 of its 314,647 findings, and 9,968 of them count as wrong. For path-walk it is 378 of 283,972, with 156 wrong.

A check of these places before the comparison was opened showed that few right findings are lost this way. The wrong ones are inflated: one wrongly chosen haplotype brings hundreds of changes. Three genes hold most of them:

| Gene | Locityper's findings | wrong | of the wrong ones, own spelling |
|---|---|---|---|
| *UGT2B28* | 5,833 | 5,084 | 5,063 |
| *TRIM49D1* | 2,075 | 1,776 | 1,738 |
| *HNRNPCL2* | 1,644 | 1,597 | 1,591 |

At *UGT2B28* nine panel haplotypes carry about 24 kb of other sequence. Without all such changes Locityper's share of wrong findings is still well above path-walk's.

### With each method's own limit

**With limits Locityper finds 6.5 points more (+5.4 to +7.7), because path-walk gives up answers and Locityper doesn't.** Path-walk's limit is a genotype quality of 10, chosen on the development people. It lowers the right copy to 77.3% and the wrong findings to 6.2%. No limit on the list brought Locityper [down to 5%](FRONTIER_DUPLICATED_REGIONS_SCORING.md#locityper-on-the-same-people), so it runs without one, at 17.0% wrong. The two numbers have to be read together, and this is no finding that Locityper is better.

### Beside the other panels

On the 175 random genes that all of them cover, without a limit:

| | Locityper | Path-walk | HPRC's route | Standard export |
|---|---|---|---|---|
| Changes on the right copy | 84.0% | 83.6% | 84.5% | 79.4% |
| Findings that are wrong | 16.9% | 8.1% | 8.0% | 8.2% |

Only the comparison with path-walk is part of the plan.

### The regions differ a lot

**In 25 of the 57 regions the two are within 1 point on the right copy.** Locityper is ahead by more in 15 and behind by more in 17. The median is -0.3 points, and the regions spread by 10.4 points around their mean. The interval above speaks for these 57 regions and not for others, because it only draws the people again.

- **Locityper's largest loss is `chr16:14687148-15398378`, 44 points.** In *NOMO1*, *NPIPA1* and *RRN3* it puts 16 to 19% of the changes on the right copy, path-walk 65 to 91%. In *PDXDC1*, the gene with the most changes there, it is 27 against 69%. At the locus of *NPIPA1*, *PDXDC1* and *RRN3* it could cut out only [13 of 36 haplotypes](../results/region_tool_locityper.json). That may be the reason, but it was not tested.
- **Its largest gains are on chr15:** 37 points in `chr15:84045983-84596420`, where the only gene is *GOLGA6L4* and path-walk puts none of its 343 changes on the right copy and 120 on a wrong one, and 29 points in `chr15:34378802-34640716` (*GOLGA8A* and *GOLGA8B*). The second is the region where a [very large site](FRONTIER_DUPLICATED_REGIONS_RESULT.md#a-possible-cause-found-after-the-result) spoils path-walk's panel. A [step that removes such sites](FRONTIER_DUPLICATED_REGIONS_SITES.md) has been tried since, on people already used. It is not part of this comparison.

### Regions with a disease gene

**In the three disease regions that Locityper covers it puts more changes on the right copy, 77.6% against 66.4%, with more wrong findings, 17.7% against 13.6%.** These are 24 genes. The difference is 11.2 points (7.1 to 16.2), and with limits 33.2 (26.0 to 40.2), for the same reason as above. The regions were chosen for their genes, path-walk has its two [lowest F1 of the six](FRONTIER_DUPLICATED_REGIONS_RESULT.md#regions-with-a-disease-gene) there, and three regions say nothing about others.

On the 18 genes that all cover, Locityper has 74.6% on the right copy and 18.8% wrong findings, path-walk 61.5 and 9.9, HPRC's route 68.9 and 7.0, the standard export 72.3 and 7.2.

**Locityper has no answer for 11 genes,** all *USP17L* copies in `chr4:8941476-9800170`: no panel haplotype could be cut out there. The other three disease regions have no gene that lies whole inside the window.

## How it was checked

The comparison came from [`region_genes.py`](../../pipeline/benchmark/frontier/region_genes.py) at commit f5466cc. A second program, written for this page, counted again from the tables of single people. It gives the same shares and differences, and intervals within 0.3 points. The two description lines with an interval in the first table are from that program. A third count, from the genotype files, gives the same number of changes, right copies, findings and wrong findings in every gene. It also counted the spellings.

Seven genes with a change in fewer than five people are named in the result file without counts.

## What this does not say

- **It compares two whole ways of working.** Locityper picks two whole haplotypes for a gene and its surroundings. PanGenie chooses again at each site. The result does not separate the panel from the program that reads it.
- **It says nothing about Locityper with a larger panel.** With 32 to 40 haplotypes there is often no good match for a person. In the [rehearsal](FRONTIER_DUPLICATED_REGIONS_SCORING.md#locityper-on-the-same-people) even the closest pair had 6.5% wrong findings.
- **Locityper's changes on a wrong copy are undercounted,** because it reports only at its loci: 0.4% against 0.3% for path-walk.
- **Large changes and copy numbers are not judged here.** Genes with many changes weigh more. No gene is ranked, and none is called safe for clinical use.

All numbers, gene by gene: [`region_tools_genes_main.json`](../results/region_tools_genes_main.json).
