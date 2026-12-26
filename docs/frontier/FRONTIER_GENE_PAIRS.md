# Other genes with near-identical copies: can the SMN method be used there? (B02)

Status: **the count on assemblies is done (26 December 2026). [Eight genes](#result-of-the-count) are read next, with *SMN* as the control.** The rules were written and agreed with B06 before any assembly was counted. They are Claude's proposals. No read has been opened for these genes yet, so nothing here says how well the method works on reads.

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

Run on 26 December 2026 at commit ae17dd4 on Google Cloud, in one hour ([all numbers](../results/gene_benchmark/gene_pairs_count.json)). 40 haplotypes of the 20 panel people.

**Eight genes meet every point and are read:** *CYP2D6*, *CYP21A2*, *TNXB*, *PMS2*, *STRC*, *OTOA*, *IKBKG* and *GBA1*.

**Two are not read:**

- ***HBA2*: too few changes to test.** The twelve people carry five in all. The gene is short, and naming works on the assemblies.
- ***NCF1*: the second name disagrees.** The next 40 kb give another name for 31 of the 35 *NCF1* copies, always *NCF1C*. The 10 kb on the other side agree with the first name. So the fault may lie in how GRCh38 arranges the sequence further out. The count can't settle that, and the rule doesn't ask for the reason.

| Genes | Complete haplotypes | Copies on a haplotype: haplotypes | Named by 10 kb | Same name by the next 40 kb | The same for the disease gene | Read |
|---|---|---|---|---|---|---|
| *SMN1*, *SMN2* | 40 of 40 | 1: 9, 2: 31 | 71 of 71 | **64 of 69** | 42 of 44 | as the control |
| *CYP2D6*, *CYP2D7*, *CYP2D8P* | 40 of 40 | 2: 3, 3: 37 | 117 of 117 | 117 of 117 | 43 of 43 | yes |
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
| *CYP2D6* | 43 | 15 | 624 | 169 | 60 |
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

Unnamed molecules are placed on the disease gene, and a change that only they show counts as found without a gene.

The naming was tried on invented molecules before any real one: pieces of up to 30 kb cut from the windows in GRCh38, with 1% of the bases changed. No piece got a wrong name at any of the eleven genes. Such pieces come from GRCh38 itself, so this tests the program and not the rule.

## What it can't show

- Twenty people are few. A kind of rearrangement seen in none of 40 haplotypes can still be on up to 9% of haplotypes.
- The panel people have no known disease of these genes. Disease-causing deletions and fusions will hardly occur.
- Assemblies can be wrong at exactly these places. Haplotypes with flagged errors are left out, which may leave out the hardest ones.
- The names of the method and of the reference come from the same 10 kb, as at SMN. A copy whose surroundings have moved gets a wrong name in both.
