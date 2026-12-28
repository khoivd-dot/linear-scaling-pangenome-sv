# Duplicated regions: how the other tools do on the genes

Status: **28 December 2026. [Locityper](#locityper) and [ctyper](#ctyper) are compared with path-walk; Parascopy has not run on these people yet.** The people, regions and truth are those of the [main test](FRONTIER_DUPLICATED_REGIONS_RESULT.md). The [rules](FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-can-be-compared-with-each-other-tool) were fixed before each comparison was opened. The two tools cover different genes, so their numbers can't be set side by side, and no test compares them with each other. What the tools cost and cover is on [another page](FRONTIER_DUPLICATED_REGIONS_TOOLS.md).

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

## ctyper

**ctyper puts more changes on the right copy than path-walk's panel read by PanGenie, +4.6 points (+2.7 to +6.7), and 10.5% of its findings are wrong against 6.6%.** That is the main reading of the rules, with each method's own quality limit. As with Locityper, only path-walk has a limit and gives up answers to it. **Without any limit there is no clear difference:** 80.9% against 82.5%, or -1.7 points (-3.5 to +0.4), with 10.5% wrong findings against 9.2%. About a fifth of ctyper's wrong findings are only [written differently](#why-the-share-of-wrong-findings-is-given-twice-1), nearly all of them in one gene. Without them it has 8.6%.

These are the 167 genes that ctyper covers in 49 random regions, with the same 25 people and 264,843 changes. Both methods got the same people's reads. They did not get the same known sequences: ctyper chooses from [its authors' database](FRONTIER_DUPLICATED_REGIONS_TOOLS.md#ctyper), which holds none of these people, and path-walk from a panel of 16 to 20 people.

| | ctyper, no limit | Path-walk with its limit | Path-walk without a limit |
|---|---|---|---|
| Changes on the right copy | 80.9% | 76.3% | 82.5% |
| **ctyper minus path-walk** | | **+4.6 (+2.7 to +6.7)** | -1.7 (-3.5 to +0.4) |
| Findings that are wrong | 10.5% | 6.6% | 9.2% |
| The same, without changes that kept their own spelling | 8.6% | not counted | 9.2% |
| Found on any copy | 86.2% | 76.7% | 83.1% |
| Right copy and right genotype | 78.0% | 73.5% | 78.0% |
| Changes without an answer ("cannot tell") | 11.0% | 11.6% | 1.1% |
| Changes missed | 7.8% | 12.0% | 16.0% |

The intervals are made as for Locityper. Only the share on the right copy has one by the rules.

**Here too I find the reading without a limit the fairer one,** for the reason given [above](#locityper). The gain of 4.6 points is no sign that ctyper is better.

### What it sees and can't place

**ctyper misses half as many changes as path-walk without a limit, 7.8% against 16.0%, but leaves more of them open.** Its "cannot tell" has two parts of about the same size:

- **5.0% of the changes are seen, and the copy is open.** ctyper names three or more alleles at such a place, and nothing says which of them lie there. They count as "found on any copy". Examples are *NPIPB11* (5% on the right copy, 83% on any), *CLEC18B* (18 and 93%) and *RSPH10B* (39 and 91%).
- **For 6.0% it gives no answer.** It names no allele at the place, or only one, which lacks the change. *TRIM64* is the clearest case: 97% of its changes have no answer.

Some of this silence comes from the database and from my reading of it, not from ctyper's choice:

- **The place of an allele is taken from ctyper's published table,** which gives each allele one place on GRCh38. For *TRIM64* and its sister gene *TRIM64B* nearly all alleles stand at the sister. A person gets 3.6 alleles there on average and 0.2 at *TRIM64*, where two and two would be usual. *NPIPB12* loses its alleles to *NPIPB13* in the same way. So ctyper sees these copies, and the table puts them elsewhere.
- **Parts of some covered genes have no answer at all,** because GRCh38's own alleles in the database leave them out: 26% of *THOC3* and 35% of *ACTR3C*, but only 2% of all covered genes together. In *THOC3* no allele reaches these parts. In *ACTR3C* alleles of other people do, and the conversion doesn't use them there. That can cost ctyper 0.4 points at most.
- **For *PRAMEF1* I have no explanation.** The table has 126 alleles there, and ctyper names none of them in anybody.

Whether that suits someone depends on the question. If the copy matters, there is no clear difference between ctyper and path-walk. If it is enough to know that a person has the change on one of the copies, ctyper finds more, 86.2% against 83.1%. That difference has no interval by the rules and is only described.

### Why the share of wrong findings is given twice

By the [rule made for Locityper](#why-the-share-of-wrong-findings-is-given-twice), it stands here with and without the changes that kept the tool's own spelling. For ctyper that is 5,120 of its 239,652 findings, and 4,938 of them are wrong. Nearly all of these, 4,713, lie in one gene, *ANKRD36B*. Without them ctyper's wrong findings are 8.6%, a little under path-walk's 9.2%.

**For ctyper 8.6% is the fairer number,** because in *ANKRD36B* its sequence is right. In 14 answers a stretch of this gene, 24,000 to 35,000 bases of GRCh38 long, kept its own spelling. Each time ctyper's sequence is 34 bases or fewer from one of the person's two assembled ones, and 11,000 to 14,000 bases from GRCh38's. The reference answer writes the stretch with a few changes of 50 bases or more, which these tables leave out. ctyper's table writes it with hundreds of small ones, and all of them count as wrong. This was looked at after the result was known.

### Beside the other panels

On the 154 random genes that all of them cover, without a limit:

| | ctyper | Path-walk | HPRC's route | Standard export |
|---|---|---|---|---|
| Changes on the right copy | 81.1% | 82.9% | 84.0% | 78.2% |
| Found on any copy | 86.0% | 83.5% | 84.6% | 79.5% |
| Findings that are wrong | 10.4% | 8.6% | 8.3% | 8.8% |

Only the comparison with path-walk is part of the plan.

### The regions differ even more

**Without a limit ctyper is ahead by more than 1 point in 26 of the 49 regions and behind by more in 18.** The median is +1.3 points and the mean -2.0, because a few losses are very large. The regions spread by 18.2 points around that mean. The intervals above speak for these regions only.

- **The largest losses are places where the copy is open or there is no answer:** 65 points in `chr16:29035180-29638675` (11% on the right copy, 61% on any), 52 points in `chr16:74328242-74556263` (21 and 86%) and 33 points in `chr11:89570068-90117839` (34 and 47%).
- **The largest gains are in regions that are hard for path-walk:** 35 points in `chr16:2534142-2691053`, where the only gene is *PDPK1*, and 32 points in `chr15:34378802-34640716` (*GOLGA8A* and *GOLGA8B*). In the second a [very large site](FRONTIER_DUPLICATED_REGIONS_RESULT.md#a-possible-cause-found-after-the-result) spoils path-walk's panel, and Locityper gains there as well.

### Regions with a disease gene in ctyper

**In the three disease regions that ctyper covers it puts more changes on the right copy, 72.1% against 63.3%, with fewer wrong findings, 8.8% against 17.1%.** This is without a limit, in 33 genes. The difference is 8.8 points (1.3 to 16.0), and with path-walk's limit 30.9 (20.8 to 39.5). Two of these regions are also among the 49 random ones, so their genes count in both sets. As with Locityper, the regions were chosen for their genes, path-walk does badly in two of them, and three regions say nothing about others.

*DRD5* and *DEFB131A* have no answer, because the database lacks them. The *USP17L* copies that Locityper can't answer are covered here.

## How it was checked

Both comparisons came from [`region_genes.py`](../../pipeline/benchmark/frontier/region_genes.py), Locityper's at commit f5466cc and ctyper's at 33ef5c6. A second program, written for this page, counted again from the tables of single people. It gives the same shares and differences, and intervals within 0.3 points for Locityper and 0.1 for ctyper in the random regions. The lines on genotypes, missing answers and missed changes in Locityper's first table are from that program. A third count, from the genotype files, gives the same number of changes, right copies, findings and wrong findings in every gene, for both tools. It also counted the spellings.

For each tool, seven genes with a change in fewer than five people are named in the result file without counts.

## What this does not say

- **It compares two whole ways of working.** Locityper picks two whole haplotypes for a gene and its surroundings, and ctyper one whole allele for each copy of a gene. PanGenie chooses again at each site. The result does not separate the panel from the program that reads it.
- **For ctyper "right copy" also tests its table.** A copy that ctyper recognises counts as misplaced or missing if the published table puts that allele at the sister gene.
- **For ctyper the known sequences differ as well.** Its database has 100,727 alleles in the 62 regions and was made by others. Whether its answers come from the method or from the database can't be told here.
- **ctyper's authors [advise against](https://github.com/ChaissonLab/Ctyper/tree/main/tools/Annotation/VCF) using changes read from its alleles in population studies.** It is made to name the allele of each gene copy and the number of copies. Neither is judged here.
- **It says nothing about Locityper with a larger panel.** With 32 to 40 haplotypes there is often no good match for a person. In the [rehearsal](FRONTIER_DUPLICATED_REGIONS_SCORING.md#locityper-on-the-same-people) even the closest pair had 6.5% wrong findings.
- **Changes on a wrong copy are undercounted for both tools,** because they report only at their loci: 0.4% for Locityper and 0.3% for ctyper and path-walk.
- **Large changes and copy numbers are not judged here.** Genes with many changes weigh more. No gene is ranked, and none is called safe for clinical use.

All numbers, gene by gene: [`region_tools_genes_main.json`](../results/region_tools_genes_main.json) for Locityper and [`region_tools_genes_ctyper.json`](../results/region_tools_genes_ctyper.json) for ctyper.
