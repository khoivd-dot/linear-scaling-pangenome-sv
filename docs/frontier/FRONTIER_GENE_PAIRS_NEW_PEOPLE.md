# Seven more gene pairs in new people (B02)

Status: **draft rules, written on 27 December 2026. Nothing is opened.** Khoa has not been asked yet and decides whether it runs at all. B06 has to agree to the rules first. All limits are Claude's proposals.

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
- A person whose reading fails is read once more. If it fails again, all their changes count as "cannot tell". Nobody is replaced.
- For each gene only people whose copies are all known count, by the [rule of the first trial](FRONTIER_GENE_PAIRS.md#the-count-on-assemblies). Everybody else is left out at that gene, and the page says how many.
- **After this the 32 people are used up for these seven genes.** No later version of the method can be tested on them there.

## What is fixed before anything is opened

The programs and settings of the [second comparison](FRONTIER_GENE_PAIRS.md#second-comparison-after-the-repair): naming side and lead, minimap2 `lr:hq`, longcallD 0.0.12, both repairs, the matching rules and the places that are set aside. The rule for choosing genes is not applied again.

Two things have to be written before the start: a list of windows without *SMN* and *CYP2D6*, and the verdicts below. Before the start, the whole program has to give the numbers of the second comparison again for the twelve development people.

## What is counted

As before: **wrong** is the share of wrong claims among all judged claims, and **found** is the share of the changes found on the right gene, as a mean over people. Two things change against the first trial.

**1. The disease gene alone is part of the verdict, at every gene.** Both shares are given for all copies together and for the disease gene alone. In the first trial the second pair only stood beside the first. *GBA1* shows why that is not enough: 4.8% wrong in total passes, and 8.1% on the disease gene does not.

**2. The verdict is about calls with a gene name.** Some molecules can't be given to a gene. The method lists a change that only they show as "gene unknown", and the first trial counted it as a claim on the disease gene. Here it is no claim about a gene. If the person has the change, it counts as **not found**. A laboratory that needs to know the gene can't use such a call.

**The second choice comes from the twelve development people.** All eight wrong claims on *GBA1* came from molecules without a name. With named calls only, none of 91 was wrong and nothing was missed. The new people test whether that holds.

**The count of the first trial stands beside it**, with every call without a gene name as a claim on the disease gene, by the same limits and in a column of the same table. If a gene works only with named calls, every sentence about it says so.

## Verdicts

Each gene gets one verdict. The first line that fits is the answer.

| Verdict | When |
|---|---|
| Too little data | fewer than 20 people whose copies are all known, or fewer than 75 judged claims on the disease gene, or fewer than 15 people from whom these claims come |
| Doesn't work | more than 5% wrong or less than 80% found, in total or on the disease gene alone |
| **Works in new people** | the whole 95% interval is within the limits: at most 5% wrong and at least 80% found, in total and on the disease gene alone |
| Not shown | everything else. The shares are within the limits, but an interval reaches past them |

- The numbers of claims and people are higher than the 60 and 8 of the first trial. B06 proposed that the disease gene needs enough claims of its own.
- **The intervals decide now.** In the first trial the shares themselves did, which was enough to look for faults. A claim about new people should not rest on luck.
- **The interval** resamples people, as before. With few errors that makes it too narrow, and with none it has no width at all. So the upper limit for wrong claims is the larger of two: the one from resampling people, and the exact binomial one for the number of claims.
- **Why 75 claims.** Without a single error, 72 claims are the fewest whose upper limit is 5% or less. One error needs 110, and three need 173.
- **A gene with too little data** is named with its numbers and gets no verdict. That says nothing about the method. No people are added to reach the number.
- There is no verdict over all genes together. If a gene had exactly 5% wrong claims, it would be called "works" in about 1 of 40 such tests. With seven genes on that edge, at least one would be in about 1 of 6. The page will say so.

## What to expect

I drew people at random from the twelve development people, 400 times for each number of people. The table gives how often a gene stays within the limit for wrong claims with its whole interval.

| Disease gene | Calls with a gene name: 32 people | 16 people | Unnamed calls counted too: 32 people | 16 people |
|---|---|---|---|---|
| *PMS2*, *OTOA* | 100% | 100% | 100% | 100% |
| *STRC* | 100% | 100% | 100% | 98% |
| *CYP21A2* | 100% | 100% | 99% | 71% |
| *TNXB* | 100% | 100% | 82% | 39% |
| *IKBKG* | 100% | 98% | 72% | 23% |
| *GBA1* | 100% | 100% | 0% | 0% |

These numbers are too kind, because the faults were repaired and the second choice was made in the same people. Under the rule above 16 people would get no verdict. Their columns show what is lost if many assemblies are incomplete.

## What else is reported

- How many different changes there are, in total and on the disease gene. At *GBA1*, *IKBKG* and *CYP21A2* a few changes come back in most people, so the claims are not independent.
- In how many people the named molecules show other genes than the reference. These people stay in the main numbers, and the numbers without them stand beside.
- How often the 40 kb beyond the naming side give the disease gene another name.
- Changes on converted copies, if there are any, the calls that the first repair drops, and the number of calls without a gene name.
- Totals only, and "fewer than 5" for small numbers of people. Nothing about one person.

## Order of the work

1. B06 agrees to these rules and they are merged.
2. Khoa says yes. Their yes of 25 December covered SMN only.
3. The two program changes are merged, and the twelve development people give the same numbers again.
4. The copies are counted in the assemblies of the 32 people, and the reads are streamed once.
5. After everybody has been read, the calls are compared **once**. Nothing changes afterwards, also if a fault is found. A fault is described beside the result.

## Cost

Reading 4.5 TB takes about 16 hours with 8 processors and costs [about $6](FRONTIER_SMN_LONG_READS.md#cost). Counting the assemblies adds about 1.5 hours and $0.35, going by the 56 minutes and $0.20 for 40 haplotypes. That is inside the approved $200.

## What it can't show

- **Whether the naming rule is right.** The method and the reference name the copies by the same rule.
- **Rare errors.** An error seen in none of 32 people can still occur in up to 11% of people.
- **Conversions that cause disease.** They are rare in people who are not patients. None of the 39 *GBA1* copies counted so far has a converted stretch.
- **Patients, other kinds of reads and other callers**, or whether another program does better.
