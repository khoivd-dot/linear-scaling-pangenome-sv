# Duplicated regions: how the other tools do on the genes

Status: **27 December 2026. Locityper is compared with path-walk; ctyper and Parascopy have not run on these people yet.** The people, regions and truth are those of the [main test](FRONTIER_DUPLICATED_REGIONS_RESULT.md). The [rules](FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-can-be-compared-with-each-other-tool) were fixed before the comparison was opened. What the tools cost and cover is on [another page](FRONTIER_DUPLICATED_REGIONS_TOOLS.md).

## Locityper

**Locityper puts more changes on the right copy than path-walk's panel read by PanGenie, +6.5 points (+5.4 to +7.7), and 17.0% of its findings are wrong against 6.2%.** That is the main reading of the rules, with each method's own quality limit. Path-walk gives up answers to its limit, and Locityper has none. **Without any limit the two find about the same:** 83.8% against 83.3%, a difference of +0.5 points (-0.6 to +1.6), with 17.0% wrong findings against 8.7%.

These are the 188 genes that lie whole inside a window, in 57 random regions, with 25 people and 310,874 changes. Both methods got the same reads and were offered the same panel haplotypes, 32 to 40 in a region. Locityper could not use all of them [at every locus](#the-regions-differ-a-lot).

| | Locityper, no limit | Path-walk with its limit | Path-walk without a limit |
|---|---|---|---|
| Changes on the right copy | 83.8% | 77.3% | 83.3% |
| **Locityper minus path-walk** | | **+6.5 (+5.4 to +7.7)** | +0.5 (-0.6 to +1.6) |
| Findings that are wrong | 17.0% | 6.2% | 8.7% |
| The same, without changes that kept their own spelling | 14.3% | not counted | 8.7% |
| Right copy and right genotype | 77.7% | 74.7% | 79.0% |
| Changes without an answer ("cannot tell") | 0.2% | 10.9% | 1.0% |
| Changes missed | 15.6% | 11.6% | 15.4% |

The intervals draw the 25 people again, at 5% divided by three tools. Only the share on the right copy has one by the rules, and there is no test of which tool is best.

**I find the reading without a limit the fairer one,** because it treats both methods alike. The rules put it second, and that order stands. No limit on the list brought Locityper's wrong findings [down to 5%](FRONTIER_DUPLICATED_REGIONS_SCORING.md#locityper-on-the-same-people) on the development people, so it runs without one. The gain of 6.5 points is therefore no sign that Locityper is better: it answers nearly everywhere, and more of its answers are wrong.

### Why the share of wrong findings is given twice

The second share was added to the rules on 27 December 2026, after Locityper had run and before the comparison was opened. Some of Locityper's haplotypes differ so much from GRCh38 that a stretch can't be aligned base by base. Its changes there keep the spelling that Locityper's output gives them, and few can match the truth. That is 10,853 of its 314,647 findings, and 9,968 of them count as wrong. For path-walk it is 378 of 283,972, with 156 wrong.

A check of these places before the comparison was opened showed that few right findings are lost this way. The wrong ones are inflated: one wrongly chosen haplotype brings hundreds of changes. Three genes hold most of them:

| Gene | Locityper's findings | wrong | of the wrong ones, own spelling |
|---|---|---|---|
| *UGT2B28* | 5,833 | 5,084 | 5,063 |
| *TRIM49D1* | 2,075 | 1,776 | 1,738 |
| *HNRNPCL2* | 1,644 | 1,597 | 1,591 |

Without all such changes Locityper's share of wrong findings is still well above path-walk's.

### Beside the other panels

On the 175 random genes that all of them cover, without a limit:

| | Locityper | Path-walk | HPRC's route | Standard export |
|---|---|---|---|---|
| Changes on the right copy | 84.0% | 83.6% | 84.5% | 79.4% |
| Findings that are wrong | 16.9% | 8.1% | 8.0% | 8.2% |

Only the comparison with path-walk is part of the plan.

### The regions differ a lot

**Without a limit, the two are within 1 point on the right copy in 25 of the 57 regions.** Locityper is ahead by more in 15 and behind by more in 17. The median is -0.3 points, and the regions spread by 10.4 points around their mean. The intervals above speak for these 57 regions and not for others, because they only draw the people again.

- **Locityper's largest loss is `chr16:14687148-15398378`, 44 points.** In *NOMO1*, *NPIPA1* and *RRN3* it puts 16 to 19% of the changes on the right copy, path-walk 65 to 91%. In *PDXDC1*, the gene with the most changes there, it is 27 against 69%.
- **Few usable haplotypes may be one reason, and not the only one.** At [eight loci](FRONTIER_DUPLICATED_REGIONS_TOOLS.md#the-main-run) under 90% of the panel's haplotypes could be cut out for Locityper. Nine genes of the random regions lie there, *NPIPA1*, *PDXDC1* and *RRN3* among them with 13 of 36. In these nine Locityper has 49.5% on the right copy and path-walk 75.0%; in the other 179 it is 85.7 against 83.7%, with 16.6 against 8.6% wrong findings. This split was made after the result and only describes. *NOMO1* does badly at a locus that isn't among the eight, and in the disease set Locityper does better than path-walk at the *USP17L* copies from *USP17L24* to *USP17L30*, with 6 of 38.
- **Its largest gains are on chr15:** 37 points in `chr15:84045983-84596420`, where the only gene is *GOLGA6L4* and path-walk puts none of its 343 changes on the right copy and 120 on a wrong one, and 29 points in `chr15:34378802-34640716` (*GOLGA8A* and *GOLGA8B*). The second is the region where a [very large site](FRONTIER_DUPLICATED_REGIONS_RESULT.md#a-possible-cause-found-after-the-result) spoils path-walk's panel. A [step that removes such sites](FRONTIER_DUPLICATED_REGIONS_SITES.md) has been tried since, on people already used. It is not part of this comparison.

### Regions with a disease gene

**In the three disease regions that Locityper covers it puts more changes on the right copy, 77.6% against 66.4%, with more wrong findings, 17.7% against 13.6%.** This is without a limit. Two of the regions, with 12 of the 24 genes, are also among the 57 random ones, so those genes count in both sets. The difference is 11.2 points (7.1 to 16.2), and with limits 33.2 (26.0 to 40.2), for the same reason as above. The regions were chosen for their genes, path-walk has its two [lowest F1 of the six](FRONTIER_DUPLICATED_REGIONS_RESULT.md#regions-with-a-disease-gene) there, and three regions say nothing about others.

On the 18 genes that all cover, Locityper has 74.6% on the right copy and 18.8% wrong findings, path-walk 61.5 and 9.9, HPRC's route 68.9 and 7.0, the standard export 72.3 and 7.2.

**Locityper has no answer for 11 genes,** all *USP17L* copies in `chr4:8941476-9800170`: no panel haplotype could be cut out there. The other three disease regions have no gene that lies whole inside the window.

## How it was checked

The comparison came from [`region_genes.py`](../../pipeline/benchmark/frontier/region_genes.py) at commit f5466cc. A second program, written for this page, counted again from the tables of single people. It gives the same shares and differences, and intervals within 0.3 points. The lines on genotypes, missing answers and missed changes in the first table are from that program. A third count, from the genotype files, gives the same number of changes, right copies, findings and wrong findings in every gene. It also counted the spellings.

Seven genes with a change in fewer than five people are named in the result file without counts.

## What this does not say

- **It compares two whole ways of working.** Locityper picks two whole haplotypes for a gene and its surroundings. PanGenie chooses again at each site. The result does not separate the panel from the program that reads it.
- **It says nothing about Locityper with a larger panel.** With 32 to 40 haplotypes there is often no good match for a person. In the [rehearsal](FRONTIER_DUPLICATED_REGIONS_SCORING.md#locityper-on-the-same-people) even the closest pair had 6.5% wrong findings.
- **Locityper's changes on a wrong copy are undercounted,** because it reports only at its loci: 0.4% against 0.3% for path-walk.
- **Large changes and copy numbers are not judged here.** Genes with many changes weigh more. No gene is ranked, and none is called safe for clinical use.

All numbers, gene by gene: [`region_tools_genes_main.json`](../results/region_tools_genes_main.json).
