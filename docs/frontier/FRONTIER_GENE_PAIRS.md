# Other genes with near-identical copies: can the SMN method be used there? (B02)

Status: **tried on the reads of twelve development people (27 December 2026). By the limits set before, the method works at *TNXB*, *PMS2*, *OTOA* and *IKBKG*. *CYP2D6*, *CYP21A2*, *STRC* and *GBA1* missed the limit for wrong claims.** Most of these wrong claims came from [two faults in my programs](#two-faults-in-my-programs). [After the repair](#second-comparison-after-the-repair) all eight genes are within the limits in the same people, but at *GBA1* 8% of the claims on the disease gene are still wrong. A result that counts needs new people. The rules were written and agreed with B06 before any assembly was counted. They are Claude's proposals.

## The question

SMN1 and SMN2 are one case of a common problem: a disease gene has a copy that looks almost the same, and a test can't tell which of the two carries a change. At SMN, long reads alone could name the gene ([check on twelve people](FRONTIER_SMN_LONG_READS.md#result-pass)). **Does the same method, with one set of settings for all genes, work at other genes that matter to patients?**

One method, long reads alone, no graph and no comparison of methods.

## What is already known

From a PubMed search on 26 December 2026. It was a short one, so a longer search has to come before any claim that something is new.

- **HiFi reads with a special program work well.** Paraphase was run on [160 duplicated regions](https://doi.org/10.1038/s41467-025-57505-2), and nine of its groups are medically relevant. In [86 people with 125 known variants at 11 such places](https://doi.org/10.1016/j.ajhg.2026.04.014), ordinary callers found 95 of the variants and Paraphase the other 30.
- **HiFi reads with ordinary mapping are not enough everywhere.** A [Korean study](https://doi.org/10.1038/s41525-026-00555-2) counts 645 medically relevant genes that short reads don't resolve, and predicts that 226 of them stay unresolved with long reads.
- **Nanopore reads** have been used gene by gene: [*CYP21A2* from whole genomes](https://doi.org/10.1101/2025.02.07.25321404) with a small graph (Parakit), [*STRC*](https://doi.org/10.1038/s41598-025-27816-x) and its [gene conversions](https://doi.org/10.1093/clinchem/hvag004) after PCR, and [the alpha-globin genes](https://doi.org/10.1093/clinchem/hvag181). A [kit tested in five laboratories](https://doi.org/10.1016/j.jmoldx.2026.10.010) amplifies several of these genes first.
- **At *NCF1***, [one method](https://doi.org/10.3389/fimmu.2025.1640496) works on short or long reads. 42 of its 48 people had Illumina data and 6 had nanopore genomes.

What this could add: one naming rule for many genes on uncorrected whole-genome nanopore reads, checked change by change against complete assemblies, with changes on the wrong copy counted apart.

## The candidates

I didn't choose the genes. The list joins the 11 places of the 2026 study, the nine groups of the Paraphase paper and the B00 thread's list. The diseases are from [ClinVar's gene table](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/gene_condition_source_id) (read on 26 December 2026).

The part of each gene that has a copy was mapped to all of GRCh38. "Places that differ" are single bases and small insertions or deletions between the two copies in GRCh38. The last column is the side that will name the copy, with the number of bases of the next 10 kb that don't fit the nearest other copy. "Before" and "after" follow the gene's own direction. *CYP2D6*, *TNXB*, *PMS2*, *STRC* and *GBA1* lie on the minus strand.

| Gene and copy | Disease or use | Copied part | Places that differ | Longest stretch without one | Named by |
|---|---|---|---|---|---|
| *SMN1*, *SMN2* (control) | spinal muscular atrophy | whole gene, 28.9 kb | 28 | 8.1 kb | after the gene, 106 |
| *CYP2D6*, *CYP2D7*, *CYP2D8P* | response to many drugs | whole gene, 4.4 kb | 198 | 0.7 kb | before the gene, 8,936 |
| *CYP21A2*, *CYP21A1P* | congenital adrenal hyperplasia | whole gene, 3.3 kb | 61 | 0.4 kb | after the gene, 5,677 |
| *TNXB*, *TNXA* | a form of Ehlers-Danlos syndrome | 5.0 kb at the end | 27 | 1.2 kb | inside *TNXB*, all |
| *PMS2*, *PMS2CL* | Lynch syndrome | 18.1 kb at the end | 265 | 1.1 kb | inside *PMS2*, all |
| *STRC*, *STRCP1* | hearing loss | whole gene, 19.2 kb | 221 | 2.4 kb | before the gene, 5,060 |
| *OTOA*, *OTOAP1* | hearing loss | 32.8 kb at the end | 183 | 2.2 kb | inside *OTOA*, all |
| *IKBKG*, *IKBKGP1* | incontinentia pigmenti, immune deficiency | 9.2 kb at the end | 6 | 2.7 kb | inside *IKBKG*, all |
| *GBA1*, *GBAP1* | Gaucher disease, risk of Parkinson's disease | 7.8 kb at the end | 326 | 0.8 kb | start of *GBA1* and before it, 9,692 |
| *HBA2*, *HBA1* | alpha thalassemia | 0.7 of 0.8 kb | 3 | 0.5 kb | after *HBA2*, all |
| *NCF1*, *NCF1B*, *NCF1C* | chronic granulomatous disease | whole gene, 15.3 kb | 74 and 74 | 1.8 kb | after the gene, 154 |

*CYP2D8P* is third in its row because it also covers 84% of *CYP2D6*, at 91% identity.

### Left out before the count

The naming rule needs one copied part that is repeated in one piece, at no more than three places in GRCh38. These don't have that:

| Gene | Why |
|---|---|
| *PKD1* | six other copies, which hold different parts of the gene |
| *ABCC6* | two copies, and one of them holds only a third of what the other holds |
| *CFH* and *CFHR1* to *CFHR5* | different parts of the genes are copies of different partners |
| *OPN1LW*, *OPN1MW* | four copies in a row in GRCh38. Their surroundings are copies too, 0.2% different over 75 kb |
| *RPGR* | no copy of 1.5 kb or more elsewhere |
| *SHOX* | its second copy is the same gene on the Y chromosome. X and Y exchange this part like any two chromosomes |

For *PKD1*, *ABCC6*, *RPGR* and *SHOX* the 2026 study found all known variants with ordinary callers, so little is lost there. The *OPN1* and *CFH* genes would need a rule of their own.

## The naming rule, the same for every gene

1. **One side names the copy.** It is the side where GRCh38's copies differ more within 10 kb. For three copies the closest two decide. For *SMN* this gives the 10 kb after the gene, which is the rule used so far.
2. Each 10 kb is compared with the same 10 kb beside every copy in GRCh38. The score is matching bases minus differences, with an insertion or deletion counted once. A changed base therefore costs two points, one for the lost match and one for the difference. Only alignments that lie within 2 kb of their place count.
3. **The best copy needs a lead of 10.** Otherwise there is no name.
4. The gene itself never helps to name a copy, because a part of it can come from the other gene. The side that doesn't name it only raises a flag.

**For molecules the lead is 20 points.** SMN's own program, which the check on twelve people tested, asks for 10 fewer differences, and that is about 20 points here. The count on assemblies keeps 10, because it always sees the whole 10 kb. A molecule often covers only a part of it, and there a short converted stretch could give it the wrong name. B06 asked for this before any read was opened. Nothing is tuned per gene.

## The count on assemblies

[`gene_pairs.py`](../../pipeline/benchmark/frontier/gene_benchmark/gene_pairs.py) finds every copy in the Release 2 assemblies of the **20 people of the old graph panel** (40 haplotypes) and names it by the rule. A copy is a place that holds at least 80% of the copied part at 90% identity. The twelve people whose reads could be used are among the 20.

- A haplotype counts if all its copies lie on one contig, the contig goes on far enough that a missing copy would have been seen, and HPRC's checks flag nothing within 10 kb of a copy.
- **Missing or extra copies:** the number of copies per haplotype.
- **Is the name right?** The 40 kb beyond the naming 10 kb give a second name by the same rule. They are not independent of the assembly, but they are different sequence.
- **Converted copies:** a named copy that has the other gene's base at three or more distinguishing places in a row.
- **Changes that could be checked:** small differences from the copy's own gene in GRCh38, outside tandem repeats and runs of one base.

### Who is left alone

Nobody outside the 20 panel people is read, neither their assemblies nor their reads. That leaves out the 32 final SMN people, the 25 people for the duplicated regions, the test people whose SMN reference is sealed, and all candidates for *CYP2D6*. The panel people's *CYP2D6* has been open since the pilot.

## The rule for choosing genes

Written before the count. B06 asked for the points per person, the spread of the changes and the second look at the disease gene, also before the count. **Every gene that meets all five points is read, and no other.** *SMN* is read in any case, as the control.

| Point | Limit | Why |
|---|---|---|
| Complete haplotypes | at least half | With fewer, a later test would not find enough people with a reference. At *SMN* itself both haplotypes were usable in 38 of 78 people, so a stricter limit could exclude the control |
| Complete people | at least 8 of the twelve | Reads come from both haplotypes, so a person counts only if both are complete. A man has one X chromosome |
| Copies that get a name | at least 95% | The same limit as for wrong claims at SMN |
| Second name | at least half of the named copies have one, and it agrees in 95% of all and in 95% of the copies named as the disease gene | Few copies prove little, and many right copies of the other genes could hide a wrong disease gene |
| Changes to check | at least 60 in the complete people of the twelve, with at least one in 8 of them | The least number of judged claims in SMN's check. Sixty without an error still allow about 6% wrong |

- A gene that fails is named with the point it fails. One that fails only at the last point has **too few changes to test**. That says nothing about the method.
- For every gene the page will give the reasons for incomplete haplotypes, the number of different changes and how many of them lie in the disease gene. Where fewer than 80% of the haplotypes are complete, every sentence about the gene will say that it holds for completely assembled haplotypes only.
- The limits don't change after the count.

## Result of the count

**Corrected on 27 December 2026.** The first count missed *CYP2D7* and *CYP2D8P* in three haplotypes that have *CYP2D6* twice ([why](#two-faults-in-my-programs)). The repeated count, at commit d0d1818, changes only the rows of *CYP2D6*: three haplotypes have four copies and not two, 123 copies are named and not 117, and there are 662 changes to check and not 624. The other ten rows and the choice of genes are exactly the same. The tables show the new numbers.

Run on 26 December 2026 at commit ae17dd4 on Google Cloud, in one hour, and again on 27 December ([all numbers](../results/gene_benchmark/gene_pairs_count.json)). 40 haplotypes of the 20 panel people.

**Eight genes meet every point and are read:** *CYP2D6*, *CYP21A2*, *TNXB*, *PMS2*, *STRC*, *OTOA*, *IKBKG* and *GBA1*.

**Two are not read:**

- ***HBA2*: too few changes to test.** The twelve people carry five in all. The gene is short, and naming works on the assemblies.
- ***NCF1*: the second name disagrees.** The next 40 kb give another name for 31 of the 35 *NCF1* copies, always *NCF1C*. The 10 kb on the other side agree with the first name. So the fault may lie in how GRCh38 arranges the sequence further out. The count can't settle that, and the rule doesn't ask for the reason.

| Genes | Complete haplotypes | Copies on a haplotype: haplotypes | Named by 10 kb | Same name by the next 40 kb | The same for the disease gene | Read |
|---|---|---|---|---|---|---|
| *SMN1*, *SMN2* | 40 of 40 | 1: 9, 2: 31 | 71 of 71 | **64 of 69** | 42 of 44 | as the control |
| *CYP2D6*, *CYP2D7*, *CYP2D8P* | 40 of 40 | 3: 37, 4: 3 | 123 of 123 | 123 of 123 | 43 of 43 | yes |
| *CYP21A2*, *CYP21A1P* | 40 of 40 | 1: 3, 2: 35, 3: 2 | 79 of 79 | 51 of 51 | 40 of 40 | yes |
| *TNXB*, *TNXA* | 40 of 40 | 1: 3, 2: 35, 3: 2 | 79 of 79 | 54 of 54 | 40 of 40 | yes |
| *PMS2*, *PMS2CL* | 40 of 40 | 2: 40 | 80 of 80 | 80 of 80 | 40 of 40 | yes |
| *STRC*, *STRCP1* | 39 of 40 | 2: 38, 3: 1 | 79 of 79 | 79 of 79 | 40 of 40 | yes |
| *OTOA*, *OTOAP1* | 38 of 40 | 2: 3, 3: 34, 4: 1 | 112 of 112 | 112 of 112 | 38 of 38 | yes |
| *IKBKG*, *IKBKGP1* | 32 of 32 | 2: 31, 3: 1 | 64 of 65 | 64 of 64 | 32 of 32 | yes |
| *GBA1*, *GBAP1* | 39 of 40 | 2: 39 | 78 of 78 | 78 of 78 | 39 of 39 | yes |
| *HBA2*, *HBA1* | 40 of 40 | 1: 7, 2: 33 | 73 of 73 | 72 of 73 | 33 of 33 | no |
| *NCF1*, *NCF1B*, *NCF1C* | 35 of 40 | 3: 35 | 104 of 105 | **73 of 104** | **4 of 35** | no |

The haplotypes that aren't complete have a flagged place near a copy (*STRC*, *GBA1* and one at *OTOA*, three at *NCF1*), copies on several contigs (one at *OTOA*) or a contig that ends too soon (two at *NCF1*). Eight haplotypes have no copy at *IKBKG*. They count as the second haplotype of a man, who has one X chromosome. The public list of the 1000 Genomes people confirms it: each of the eight belongs to a man, and none of the other twelve people is one.

**By this rule *SMN* itself would fail.** The next 40 kb agree in 64 of 69 copies, which is 93%, and the limit is 95%. *SMN* is read in any case, as decided before the count. For the other five the two stretches point to different genes, and the count can't say which one is right. For the 32 people of the SMN study this means: their result shows whether the reads find the gene that the 10 kb name, as the reference does. In copies like these five, both could name the same wrong gene, and the result would not show it.

**Converted copies and changes to check.** A converted stretch here is three or more distinguishing places in a row with the other gene's base.

| Disease gene | Named copies | With a converted stretch | Changes in the twelve people | Different ones | Of these on the disease gene |
|---|---|---|---|---|---|
| *SMN1* | 46 | 26 | 501 | 138 | 72 |
| *CYP2D6* | 43 | 15 | 662 | 170 | 60 |
| *CYP21A2* | 40 | 8 | 270 | 57 | 31 |
| *TNXB* | 40 | 10 | 412 | 85 | 35 |
| *PMS2* | 40 | 27 | 1,340 | 327 | 146 |
| *STRC* | 40 | 4 | 596 | 283 | 55 |
| *OTOA* | 38 | 16 | 1,468 | 456 | 136 |
| *IKBKG* | 32 | 5 | 170 | 37 | 18 |
| *GBA1* | 39 | 0 | 159 | 27 | 16 |
| *HBA2* | 33 | 1 | 5 | 5 | 4 |
| *NCF1* | 35 | 2 | 652 | 239 | 53 |

- A change is counted once per person. In the eight chosen genes, between a third (*GBA1*) and three fifths (*STRC*) are bases of the other gene. Those are the changes that ordinary mapping is most likely to put in the wrong place.
- **GRCh38 lacks a copy at *OTOA*.** 35 of 38 haplotypes have three or more copies. The extra ones are all named *OTOAP1*, so changes on two different pseudogene copies fall under one name. The disease gene isn't affected.
- *GBA1*, *IKBKG* and *CYP21A2* have the fewest different changes. Their error rates will rest on the same few changes seen in many people.

## The limits for the reads

These are SMN's, for each gene by itself, fixed before any read is opened. There is no verdict over all genes together. Both numbers are given with their 95% intervals, because with as few as 60 claims a gene can pass or fail by luck.

| Result | When |
|---|---|
| Works in the development people | at most 5% of the judged claims are wrong, and at least 80% of the changes are found on the right gene, as a mean over people |
| Doesn't work | one of the two limits is missed |
| Open | fewer than 8 people with usable runs, or fewer than 60 judged claims |

Wrong claims are changes on the wrong gene, on both genes when one has it, and changes that no copy has. The disease gene's own two numbers stand beside the total: the share of its changes that are found on it, and the share of wrong claims among all claims made on it, also when the change belongs to another copy. A change reported on two genes when one has it counts as wrong. The genes are chosen on the same twelve people whose reads come next, so **this error rate is a development figure only**. A claim about any gene needs people who took no part in it.

## Reading the files

Reading the public files is what costs, so they are read once for all chosen genes. `gene_pairs.py targets` adds the windows of the chosen genes (each copy with 10 kb on both sides) to those of SMN, and `smn_long_reads.py keep` keeps every molecule with a part that fits one of them. The molecules are stored encrypted. The calling can then be worked out without opening the files again.

*SMN* goes along as the control. The calls made for it here are compared with those of the [first reading](FRONTIER_SMN_LONG_READS.md) of the same people.

## Naming and calling

[`gene_pairs_reads.py`](../../pipeline/benchmark/frontier/gene_benchmark/gene_pairs_reads.py) does for every gene what `smn_long_reads.py` does for SMN.

1. The molecules are aligned to the window of each copy by itself.
2. A molecule can hold several copies, for example *HBA2* and *HBA1*, which lie 3.8 kb apart. Each part of it that covers a copy gets its own name, by the rule above. A part that ends too soon on the naming side has no name.
3. longcallD calls each copy from its own molecules, with SMN's settings. Bases it leaves out are added by count, and insertions and deletions seen on one strand only are dropped.
4. The calls are compared with the assemblies by the matching rules of the [gene benchmark](FRONTIER_GENE_SCORING.md#matching). Only people whose copies are all known count. Set aside are tandem repeats and runs of one base, stretches with a difference of 50 bases or more, and stretches the comparison with GRCh38 could not read.

Unnamed molecules are placed on the disease gene, and a change that only they show counts as found without a gene. A base that only shows where two genes differ is dropped.

The naming was tried on invented molecules before any real one: pieces of up to 30 kb cut from the windows in GRCh38, with 1% of the bases changed. No piece got a wrong name at any of the eleven genes. Such pieces come from GRCh38 itself, so this tests the program and not the rule.

## First comparison, as run

The reads were opened once, on 26 and 27 December 2026 (commit db4c63b, 7.3 hours, about $2.75). All twelve people were read without a failure, all 30 runs belong to their person, and no gene is missing in anybody. The calls were compared once by the limits above ([data](../results/gene_benchmark/gene_pairs_reads_first.json)). At *OTOA* and *IKBKG* not everybody has a complete reference.

| Disease gene | People | Judged claims | Wrong | Found on the right gene | Disease gene alone: wrong | Disease gene alone: found | By the limits |
|---|---|---|---|---|---|---|---|
| *SMN1* (control) | 12 | 488 | 0.4% (0 to 0.9%) | 97.2% (92.6 to 100%) | 0.3% (0 to 1.1%) | 96.8% (91.8 to 100%) | works |
| *CYP2D6* | 12 | 654 | **6.3% (1.3 to 17.1%)** | 97.9% (96.3 to 98.9%) | 1.7% (0 to 5%) | 99.2% (97.5 to 100%) | **does not work** |
| *CYP21A2* | 12 | 287 | **6.3% (3.8 to 8.5%)** | 99.7% (99 to 100%) | **11.1% (7 to 14.8%)** | 100% (100 to 100%) | **does not work** |
| *TNXB* | 12 | 421 | 2.1% (1.1 to 3.3%) | 100% (100 to 100%) | 3.5% (1.5 to 6%) | 100% (100 to 100%) | works |
| *PMS2* | 12 | 1,340 | 1.3% (0.9 to 1.8%) | 98.6% (97.6 to 99.3%) | 2.2% (1.3 to 3.4%) | 99.6% (99.1 to 100%) | works |
| *STRC* | 12 | 633 | **6% (3.5 to 10.8%)** | 100% (100 to 100%) | **15% (11.6 to 21.3%)** | 100% (100 to 100%) | **does not work** |
| *OTOA* | 11 | 1,460 | 1% (0.8 to 1.2%) | 98.5% (97.6 to 99.4%) | 2% (1.4 to 3.3%) | 99.8% (99.4 to 100%) | works |
| *IKBKG* | 11 | 155 | 1.3% (0 to 4%) | 100% (100 to 100%) | 1.5% (0 to 4.5%) | 100% (100 to 100%) | works |
| *GBA1* | 12 | 203 | **21.7% (13.6 to 28%)** | 100% (100 to 100%) | **32.6% (21 to 42.3%)** | 100% (100 to 100%) | **does not work** |

**By the limits, the method works at *TNXB*, *PMS2*, *OTOA* and *IKBKG*, and does not work at *CYP2D6*, *CYP21A2*, *STRC* and *GBA1*.** All four miss the limit for wrong claims. Their changes were found (98 to 100%). On the disease gene alone *CYP21A2*, *STRC* and *GBA1* miss the same limit by more: 11%, 15% and 33% of the claims made there are wrong. Calls without a gene name count there, because their molecules are placed on the disease gene. Without them no gene has more than 2% wrong claims on the disease gene ([data](../results/gene_benchmark/gene_pairs_reads_first.json)). So I looked at each wrong claim. An interval of 100 to 100% only says that nothing was missed here. An error seen in none of 12 people could still occur in up to 26% of people.

### Two faults in my programs

**1. Molecules without a name.** They are placed on the disease gene, although many come from its copy. A base that only shows where the two genes differ should be dropped. The program asked this for one change at a time. It failed where such differences lie close together and longcallD spells them in another way than the comparison of the two genes does. Molecules without a name made 37 of the 38 wrong claims at *STRC*, all 44 at *GBA1* and 17 of 18 at *CYP21A2*. Nearly all lie at a few such places, which came up again in most people. The repair asks for all unnamed changes within 15 bases together. **It has a price:** if the disease gene really carries its copy's bases at such a place, and only molecules without a name show it, the call is dropped too. Such conversions cause disease at *GBA1* and *CYP21A2*, so these cases are counted.

**2. Missing copies in the reference.** [The count](#result-of-the-count) looked for copies with the sequence of the disease gene only. Where *CYP2D6* occurs twice on a chromosome, minimap2 doesn't report the less similar copies. **In three of the 40 haplotypes *CYP2D7* and *CYP2D8P* were missed, and the haplotype was still called complete.** The reads show both copies, and the published gene annotation of these haplotypes confirms *CYP2D7*. About 30 of the 41 wrong claims at *CYP2D6* come from there. The repair looks for every copy that GRCh38 has. The numbers of the count were therefore wrong at *CYP2D6*, and have been [corrected](#result-of-the-count).

### The plan for a second comparison

Written on 27 December 2026, after the first comparison and before any other:

- The copies are counted again in the same 20 people, with the repaired program. The rule for choosing genes is applied again, and a changed answer is reported.
- The same calls are compared once more with the new reference and the first repair. No read is opened again. Naming, calling and limits stay as they are.
- **What the second result may decide.** A gene that failed first and passes then is "within the limits after a repair made on the same people". It does not count as "works". A gene that passed first and fails then counts as failed. If the new count no longer chooses a gene that was read, its numbers stay, without a verdict. If it chooses another gene, that gene is named as not read.
- **A check of the reference by the reads.** `complete()` can't notice a copy that minimap2 doesn't report. So for each person and gene the genes that the named molecules show (at least five molecules) are compared with those of the reference. The number of people who disagree is given before and after the repair. This finds a gene that is missing in both haplotypes, and not one that is missing in only one of them.
- **How much of the reference changes.** The ends of each copy now come from the copy that fits best, so other places can move too. The number of added and removed changes is given for each gene, and how many of the added ones lie on a gene that the person lacked before.
- **The price of the first repair:** the comparison runs with and without it. Given for each gene are the number of calls it drops, and the number of changes on the disease gene that are found without the repair and not with it.
- **The first result stays on this page beside the second.** The repairs were made after the errors had been seen in the same people. The second result can therefore show whether these two faults explain the errors. It can't show how well the method does in new people. That needs people who were not used to find the faults.
- The [SMN study](FRONTIER_SMN_LONG_READS.md#result-in-32-new-people) keeps its program and its numbers. The first repair is switched on for this page only.

### What else can be seen

- **Some changes are found and still count as wrong.** At one place of *CYP2D7* and one of *PMS2CL*, calls and reference write the same group of neighbouring changes in two ways. Each time this gives one missed change and one false call. It is not repaired.
- **The control finds a little less than SMN's own program**, 97.2% against 99.4% in the same people, with a reference that is made a little differently. Inside the gene and outside repeats 447 calls are the same, 15 of the first reading are missing and 5 are new. The lead of 20 points gives fewer molecules a name (1,174 against 1,349). Where a person has several copies of *SMN1*, one of them can lose its molecules and with them its changes. A general rule has this price at *SMN*.

## Second comparison, after the repair

**The same calls, the same people, the same limits. Everything in this section comes after two repairs that were made on these twelve people.** It was run once, on 27 December 2026 at commit 4566f84 ([data](../results/gene_benchmark/gene_pairs_reads_second.json)). The recount took 56 minutes and about $0.20.

| Disease gene | Judged claims | Wrong: first | Wrong: after the repair | Found on the right gene | Disease gene alone, wrong: first | Disease gene alone, wrong: after | What it may be called |
|---|---|---|---|---|---|---|---|
| *SMN1* (control) | 488 | 0.4% | 0.4% (0 to 0.9%) | 97.2% (92.6 to 100%) | 0.3% | 0.3% (0 to 1.1%) | works |
| *CYP2D6* | 663 | 6.3% | 1.7% (1.3 to 2.1%) | 98.6% (98.2 to 99%) | 1.7% | 0.5% (0 to 1.7%) | within the limits after a repair made on the same people |
| *CYP21A2* | 272 | 6.3% | 1.1% (0 to 2.2%) | 99.7% (99 to 100%) | 11.1% | 1.5% (0 to 3.3%) | within the limits after a repair made on the same people |
| *TNXB* | 419 | 2.1% | 1.7% (0.9 to 2.5%) | 100% (100 to 100%) | 3.5% | 2.4% (0.6 to 4.4%) | works |
| *PMS2* | 1,332 | 1.3% | 0.8% (0.4 to 1%) | 98.6% (97.6 to 99.3%) | 2.2% | 0.6% (0 to 1.1%) | works |
| *STRC* | 598 | 6% | 0.5% (0 to 1.1%) | 100% (100 to 100%) | 15% | 0.9% (0 to 2.3%) | within the limits after a repair made on the same people |
| *OTOA* | 1,450 | 1% | 0.3% (0.1 to 0.4%) | 98.5% (97.6 to 99.4%) | 2% | 0.3% (0 to 0.8%) | works |
| *IKBKG* | 155 | 1.3% | 1.3% (0 to 4%) | 100% (100 to 100%) | 1.5% | 1.5% (0 to 4.5%) | works |
| *GBA1* | 167 | 21.7% | 4.8% (1.8 to 8.6%) | 100% (100 to 100%) | 32.6% | **8.1% (2.9 to 14.8%)** | in total within the limits after a repair made on the same people, **on the disease gene alone not** |

**The two faults explain most of the errors.** *CYP2D6*, *CYP21A2*, *STRC* and *GBA1* are now within the limits in total. That doesn't mean that the method works there: the faults were found in these people, and the same people can't confirm the repair. The four genes that worked before still do.

***GBA1* stays doubtful.** In total 4.8% of its claims are wrong, just under the limit of 5%, and the interval reaches 8.6%. Of the claims on the disease gene itself 8 in 99 are wrong, which is 8.1% and over the limit. All eight come from molecules without a gene name. Six of them lie within five bases of a place where *GBA1* and *GBAP1* differ, so they may be the same fault in a form that the repair doesn't catch. That is a guess: I haven't shown it, and the other two lie 13 and 85 bases away. A laboratory would have to leave out calls without a gene name. Without them no wrong claim is left on *GBA1*, and all its changes are still found.

### The checks

- **The choice of genes doesn't change.** The same eight are chosen, and no other.
- **The reference against the reads.** Before the repair the named molecules showed other genes than the reference in fewer than five people, all at *CYP2D6*. Now they agree in everybody at every gene. This check finds a gene that is missing in both haplotypes, and not one that is missing in only one of them.
- **How much of the reference changed.** 38 changes came in at *CYP2D6*, and all of them lie on a gene that the person seemed to lack before. Nothing was removed, and at the other genes nothing changed at all.
- **The price of the repair for unnamed calls.** It drops 85 calls at *STRC*, 55 at *GBA1*, 44 at *CYP21A2*, 42 at *OTOA*, 39 at *PMS2* and 2 at *TNXB*. No change on a disease gene was lost with them. That says little about conversions that cause disease. None of the 39 *GBA1* copies in the count has a converted stretch, so there was hardly anything to lose.

### What it needs next

People who took no part here. A gene is only shown to work, or not to, when its limits are applied to them once, with the programs as they are now.

## What it can't show

- Twenty people are few. A kind of rearrangement seen in none of 40 haplotypes can still be on up to 9% of haplotypes.
- The panel people have no known disease of these genes. Disease-causing deletions and fusions will hardly occur.
- Assemblies can be wrong at exactly these places. Haplotypes with flagged errors are left out, which may leave out the hardest ones.
- The names of the method and of the reference come from the same 10 kb, as at SMN. A copy whose surroundings have moved gets a wrong name in both.
