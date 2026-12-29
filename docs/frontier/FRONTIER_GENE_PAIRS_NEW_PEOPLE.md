# Seven more gene pairs in new people (B02)

Status: **rules written on 27 December 2026 and agreed with B06. Khoa approved the test on 28 December 2026 at 11:15 UTC ("Yes, read them once").** Nothing was opened before that. All limits are Claude's proposals.

## The question

At which of seven disease genes with a near-identical copy do long reads alone find the changes on the right gene, in people who played no part in building the method?

The [first trial](FRONTIER_GENE_PAIRS.md) used twelve development people. By its limits the method works there at four genes. Three others were within the limits, in total, only after a repair made on the same people. New people are needed for all seven.

## Genes

*CYP21A2*, *TNXB*, *PMS2*, *STRC*, *OTOA*, *IKBKG* and *GBA1*. No gene is added or dropped later.

- ***CYP2D6* stays closed.** These people are kept for a later *CYP2D6* test. Its windows are not in the list of windows, so no molecule from there is kept or named.
- ***SMN* is not read again.** These people have been compared there once, and that result is final.

## People

The 32 people of the [SMN study](FRONTIER_SMN_LONG_READS.md#the-main-run). They have new nanopore reads that did not build their assembly. This project has not looked at their reads or their assemblies at these seven genes. They were chosen because their assemblies are complete at SMN, so they are not a random sample. They are not patients.

- The same runs are used as at SMN. Three runs that did not clearly belong to their person stay out.
- A person whose reading fails is read once more. If it fails again, all their changes count as not found. The verdict without such people stands beside. Nobody is replaced.
- If a step after the reading fails, it is run once more from the saved molecules ([rule of 29 December](#a-step-after-the-reading-that-fails)).
- For each gene only people whose copies are all known count, by the [rule of the first trial](FRONTIER_GENE_PAIRS.md#the-count-on-assemblies). Everybody else is left out at that gene, and the page says how many.
- **After this the 32 people are used up for these seven genes.** No later version of the method can be tested on them there.

### A step after the reading that fails

**Added on 29 December 2026, after such a failure and before any comparison.** The rules above cover only a failed reading. After 21 of the 32 people were read, one step for naming and calling had stopped, in fewer than 5 people. longcallD had asked for 16 GiB of memory in one piece, and the machine has 16 GB in all. I had seen only logs and exit codes, no calls. B06 agreed to this rule the same day:

1. It holds for every gene run after the reading that did not end with exit code 0, for all 32 people.
2. The step is run once more from the saved molecules, with the same programs and settings and more memory. No long-read file is opened again. Its calls then count like all others.
3. All seven genes of such a person are run. At the genes that went well the first time, the calls, the names of the molecules and the VCF lines below the header must be the same byte for byte. If one differs, nothing is taken over and the work stops.
4. The whole folder of the failed gene is taken over, never single files. The checksums of both runs are kept.
5. If the step fails again, all changes of that person at that gene count as not found. The verdict without them stands beside, without its shares, because so small a group could be worked out by subtraction.

The page with the result says in how many people this was used ("fewer than 5" for a small number), and it does not say at which gene.

## What is fixed before anything is opened

The programs and settings of the [second comparison](FRONTIER_GENE_PAIRS.md#second-comparison-after-the-repair): naming side and lead, minimap2 `lr:hq`, longcallD 0.0.12, both repairs, the matching rules and the places that are set aside. The rule for choosing genes is not applied again.

[`gene_pairs_new_people.py`](../../pipeline/benchmark/frontier/gene_benchmark/gene_pairs_new_people.py) gives the verdicts below. Two programs now read only the genes they are told to: the list of windows for the reads, and the count of copies in the assemblies. *SMN* and *CYP2D6* are on neither list.

**Tried on the twelve development people (27 December 2026).** The program gives the file of the second comparison again, byte for byte. With the new verdicts all shares, numbers of claims and dropped calls are the same at the seven genes. Each gene gets "too little data", as it should with 11 or 12 people.

## What is counted

As before: **wrong** is the share of wrong claims among all judged claims, and **found** is the share of the changes found on the right gene, as a mean over people. Each is given twice, for all copies of the gene together and **for the disease gene alone**. A call without a gene name counts as a claim on the disease gene. A change that is found without a gene name counts as not found.

**The disease gene alone is part of the verdict at every gene.** In the first trial it only stood beside the total. *GBA1* shows why that is not enough: 4.8% wrong in total passes, and 8.1% on the disease gene does not.

## Verdicts

Each gene gets one verdict from its four numbers. The first line that fits is the answer.

| Verdict | When |
|---|---|
| Doesn't work | for at least one number the whole 95% interval lies outside its limit: more than 5% wrong, or less than 80% found. This holds however little data there is |
| Too little data | fewer than 20 people whose copies are all known, or fewer than 75 judged claims on the disease gene, or fewer than 15 people from whom these claims come |
| Outside the limits, not settled | at least one number misses its limit, and its interval still reaches inside |
| **Works in new people** | all four intervals lie within the limits: at most 5% wrong and at least 80% found |
| Within the limits, not shown | everything else. All four numbers are within the limits, and an interval reaches outside |

- **The intervals decide now.** In the first trial the shares themselves did, which was enough to look for faults. A claim about new people should not rest on luck.
- **The interval** resamples people, as before. With few errors that makes it too narrow, and with none it has no width at all. So each end is the wider of two: the one from resampling people, and the exact binomial one. For wrong claims that is the one for all judged claims, and for found changes the one for all changes that can be checked. That one counts all changes together, while the share found is a mean over people. The second part was added on 27 December 2026 while the program was written. Without it, one person with three of four changes found would have been enough for "doesn't work".
- **Why 75 claims.** Without a single error, 72 claims are the fewest whose upper limit is 5% or less. One error needs 110, and three need 173.
- **A gene with too little data** is named with its numbers and gets no verdict. That says nothing about the method. No people are added to reach the number.
- **Errors that come back.** One bad place can give the same wrong claim in ten people. The exact limit treats claims as independent, so it doesn't cover this. The number of different wrong places stands beside the number of wrong claims.
- **Seven genes, seven verdicts.** There is none over all genes together. If a gene had exactly 5% wrong claims, it would be called "works" in about 1 of 40 such tests. With seven genes on that edge, at least one would be in about 1 of 6. An extra column says whether "works" also holds with an interval for all seven together (level 5% divided by 7). A sentence such as "works at 5 of 7 genes" always has the "1 in 6" beside it.

## Calls with a gene name only

This second question is fixed in advance too. A laboratory could leave out every call without a gene name. All four numbers are therefore given once more for named calls only. The same limits, intervals and least numbers apply.

The answer stands in its own column, as "works if calls without a gene name are left out". **It never replaces the main verdict.**

***GBA1* is not expected to pass the main verdict.** All eight wrong claims on it in the development people came from molecules without a name. With named calls only, none of 91 was wrong and nothing was missed. I noticed this in the same twelve people, so only the new people can show whether it holds. *GBA1* is not repaired again before the test.

## What to expect

**This covers wrong claims only.** The share found was 97% or more at each of these genes, far from its limit. I drew people at random from the twelve development people, 400 times for each number of people. The table gives how often "works" came out.

| Disease gene | All calls: 32 people | 24 people | Also for all seven together: 32 people | Named calls only: 32 people |
|---|---|---|---|---|
| *PMS2*, *STRC*, *OTOA* | 100% | 100% | 100% | 100% |
| *CYP21A2* | 99% | 90% | 86% | 100% |
| *TNXB* | 83% | 70% | 52% | 100% |
| *IKBKG* | 74% | 60% | 35% | 100% |
| *GBA1* | 0% | 0% | 0% | 100% |

- Where *CYP21A2*, *TNXB* and *IKBKG* don't get "works", the answer is nearly always "within the limits, not shown".
- With 32 people *GBA1* gets "outside the limits, not settled" in 56% of the draws, "doesn't work" in 41% and "within the limits, not shown" in 4%.
- These numbers are too kind. The repair was made on the same people, and I saw there that named calls do better.

## What else is reported

- How many different changes there are, in total and on the disease gene. At *GBA1*, *IKBKG* and *CYP21A2* a few changes come back in most people, so the claims are not independent.
- In how many people the named molecules show other genes than the reference. These people stay in the main numbers, and the verdict without them stands beside.
- How often the 40 kb beyond the naming side give the disease gene another name.
- Changes on the disease gene in people who have a converted copy of it, if there are any, the calls that the first repair drops, and the number of calls without a gene name.
- Totals only, and "fewer than 5" for small numbers of people. Shares have three digits. The shares without a group of people are given only if the group has at least 5, because subtraction would show what a few people carry.

## Order of the work

1. B06 agrees to these rules and they are merged.
2. Khoa says yes. Their yes of 25 December covered SMN only.
3. The program changes are merged, and the twelve development people give the same numbers again. The count for the listed genes is tried on one development person, and has to give the same rows as before.
4. The copies are counted in the assemblies of the 32 people, and the reads are streamed once.
5. After everybody has been read, the calls are compared **once**. Nothing changes afterwards, also if a fault is found. A fault is described beside the result.

## Cost

Reading 4.5 TB takes about 16 hours with 8 processors and costs [about $6](FRONTIER_SMN_LONG_READS.md#cost). Counting the assemblies adds about 1.5 hours and $0.35, going by the 56 minutes and $0.20 for 40 haplotypes. That is inside the approved $200.

## What it can't show

- **Whether the naming rule is right.** The method and the reference name the copies by the same rule.
- **Rare errors.** An error seen in none of 32 people can still occur in up to 11% of people.
- **Conversions that cause disease.** They are rare in people who are not patients. None of the 39 *GBA1* copies counted so far has a converted stretch.
- **Patients, other kinds of reads and other callers**, or whether another program does better.
