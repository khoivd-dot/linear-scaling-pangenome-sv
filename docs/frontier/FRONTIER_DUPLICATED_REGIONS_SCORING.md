# Duplicated regions: how the study is scored, and how large it has to be (B06, B09)

Status: **draft of 24 December 2026, written before any graph, call or read of these regions existed.** The design is in [FRONTIER_DUPLICATED_REGIONS.md](FRONTIER_DUPLICATED_REGIONS.md). The cutoffs below are Claude's proposals. Khoa approves them with the design and its cost, before the main run.

**Nine random regions are too few. I recommend 30.** Nine can show a gain of 5.9 points, the mean of Test 2, only if regions differ by 4 points or less (standard deviation). They can show 3 points only if regions hardly differ. Thirty can show 3 points up to a spread of 4.6. More people do not help: 25 and 50 give almost the same answer. The graphs of 30 regions are estimated at about $1.50 for the standard panel instead of $0.50, and each person's reads are read once whatever the number of regions.

## The primary comparison

**Path-walk against the standard export, both read by PanGenie from the same 30x reads, in regions drawn at random.** The question is about duplicated regions in general, so a region counts once, whatever its length and however many people were tested in it.

1. For each person and region, the F1 of each panel arm, scored as in [Test 2](FRONTIER_REALISTIC2.md): `rtg vcfeval`, genotypes have to match, only duplicated bases, only where both of the person's haplotypes can be judged.
2. The gain is path-walk's F1 minus the standard panel's, in points. The mean over people gives one gain per region.
3. Regions of one readability group count equally. The three groups are weighted by the 35, 44 and 63 regions they were drawn from, so the result speaks for all 142.
4. The 95% interval comes from the spread of the regions inside their groups (t distribution, 27 degrees of freedom with 30 regions). The spread of the people is added, because the same people are tested everywhere. This makes the interval a little too wide. In simulated studies without a true gain, at least 95% of the intervals held zero (400 studies for each of four settings).

**Path-walk is called better if the whole interval lies above zero and the mean gain is at least 1 point.** Both conditions come from Test 2. The number of regions where it is ahead and behind is always given beside it.

`region_score.py score` does this and gives totals only.

### Who is in it

- **A person counts in a region with at least 20 truth records there.** An F1 from fewer is mostly noise. This depends on the assembly alone and is settled before any call.
- **A region needs 20 such people.** Otherwise the next region of its group takes its place, also before any call. The program lists every region that was passed over, and each one needs a written reason.
- **A run that fails is repeated once.** If it fails again it counts as no calls, for that arm. Nobody is left out because of a bad result.
- **All four arms are scored on the same truth records.** If `vcfeval` gives up on a stretch in one arm, the stretch is left out for all.
- All regions and people are scored once, at the end. Nobody looks at gains before that, and the number of regions does not change after the first look.

## Three steps, one after the other

A win over a weak baseline would mislead. Path-walk is therefore tested against three panels, in this order, each at the 5% level. Testing ends at the first step that is not shown, so the three tests together keep the 5%.

| Step | Path-walk against | What a gain allows us to say |
|---|---|---|
| 1 | the standard export | Better than the export this project has used so far |
| 2 | the same without the 10 kb limit | The gain does not come from a filter setting of ours |
| 3 | HPRC's route (Minigraph-Cactus) | Better than the route the field uses |

If step 1 holds and step 2 does not, the text says that the limit may explain the gain. Steps after the end are reported with their numbers and the word "not tested". The other pairs of panels are described only.

## How large the study has to be

The smallest mean gain, in points, that is shown with 90% power with 50 people:

| Spread between regions (SD, points) | 9 regions | 18 regions | 30 regions | 45 regions |
|---|---|---|---|---|
| 0 | 1.5 | 1.0 | 0.7 | 0.6 |
| 2 | 3.1 | 1.9 | 1.5 | 1.2 |
| 4 | 5.6 | 3.5 | 2.6 | 2.1 |
| 6 | 8.2 | 5.1 | 3.9 | 3.1 |
| 8 | 10.9 | 6.8 | 5.1 | 4.1 |
| 10 | 13.5 | 8.5 | 6.4 | 5.1 |

These figures assume a spread of 8 points between people inside one region. Test 2 had 3.7, but on about 1,900 records per person. A middle-sized region here may have about 500, and fewer records mean more noise. With 3.7 or 12 instead of 8, the figures change by at most 0.8 points, mostly where the regions hardly differ. All values, also for 25 people, are in [`region_study_size.json`](../results/region_study_size.json) (`region_score.py power`).

**The spread between regions is unknown.** No published comparison of two exports by region was found ([search](FRONTIER_LITERATURE.md#findings-that-affect-the-design)). Test 2 is one region, and it was picked and worked on for months, so its 5.9 points may be more than an average region gives.

**The three development regions cannot settle it.** A standard deviation from three values is too rough: the true one can be from 0.6 to 4.4 times the measured one (90% interval). It also mixes the differences between the three groups into the spread. So:

- The validity of the result does not depend on a guess. The interval uses the spread that the main regions show.
- The number of regions is fixed now, at 30, and not after the development regions. These are the next ones in the [drawn order](FRONTIER_DUPLICATED_REGIONS.md#the-draw), ten for each group, so nothing new has to be drawn.
- The development regions show other things that the plan needs: the spread between people, the records per person, the share that can be judged, the cost, and whether the four panels can be built at all.
- If their measured spread is above 5 points, Khoa hears before the main run that even 30 regions may show nothing smaller than 3 to 4 points.

**If the budget is short, cut people before regions.** Going from 50 people to 25 changes the figures for 30 regions by at most 0.4 points. The per-gene results below do gain from 50. If a region costs far more than expected, 18 is the lowest number I would run as a test. With nine I would call the study descriptive from the start.

## The set with disease genes

- **It is reported apart and never averaged with the random set.** Its six regions answer another question: what happens at genes that matter to patients.
- Each region gets its gain with an interval over people. That interval speaks for this region only. The mean over the six is printed without a test, because six regions in three groups cannot carry one.
- One region (*HYDIN*) is also the eighth in the drawn order of its group and so belongs to the 30. It is run once and appears in both reports.
- **22q11.2 with new people is a repeat of Test 2, and outside both sets.** It counts as repeated if the interval over people lies above zero and the mean gain is at least 1 point.

## Matching: one spelling for all arms

One variant can be written as one long allele or as several short ones. The four panels do this differently, and a score that counts records would then compare spellings.

1. **Every arm's genotypes are turned back into sequence.** For each bubble, the two haplotypes that PanGenie chose are spelled out and aligned to GRCh38 with the program and settings that made the truth. The variants that come out are scored. The arm's own records are never scored directly. The result with the arm's own spelling, as in Test 2, is printed beside it.
2. **This route has to pass a test on development people before anything else is scored.** Giving each arm the truth's own haplotypes for the bubbles its panel covers has to return an F1 of at least 99.5 on those bubbles. The same haplotypes through two arms may differ by at most 0.5 points. If not, the route is repaired first.
3. **Large variants are scored apart.** `vcfeval` silently skips every allele over 1,000 bases. I tested this with version 3.13: of three deletions of 900, 1,100 and 3,000 bases it scored the first alone. Test 2 has the same limit. F1 is therefore a result for changes up to 1 kb, and over 99% of these are small ones.

| Class, by the longer allele | Matched by | Reported as |
|---|---|---|
| Single bases | `vcfeval` | share found, inside F1 |
| Insertions and deletions under 50 bases | `vcfeval` | share found, inside F1 |
| 50 bases to 1 kb | `vcfeval`, and the tolerant rule | share found, inside F1, and with the tolerant rule |
| 1 to 10 kb | tolerant rule | share found and share of calls that are right |
| over 10 kb | tolerant rule | the same |

- The tolerant rule is the project's own: same kind, both ends within 500 bases, size and sequence at least 70% alike. If one arm still writes a large change in pieces, neighbouring pieces of the same kind on one haplotype of one bubble are joined first, for the truth and for all arms alike.
- Insertions and deletions are listed apart, and so are duplications where the inserted sequence is a copy of its neighbour.
- A class is given by the truth's record. The share found then has the same denominator in every arm. No F1 is given per class, because a wrong call has no truth record to take its class from. Wrong calls are counted by their own size instead.
- Classes describe the result. They are not tested.

## For each gene: right copy, wrong copy, missed, cannot tell

The table covers every protein-coding gene that is at least half duplicated, in both sets. It uses the [gene benchmark's matching](FRONTIER_GENE_SCORING.md#matching). Each change that a person carries in a gene ends in one of four classes:

| Class | Meaning |
|---|---|
| Right copy | reported at the gene copy that carries it |
| Wrong copy | reported at a similar copy that does not carry it, or at both |
| Missed | the method gives an answer here, and the change is not in it |
| Cannot tell | no answer, an answer below the method's quality limit, or an answer that leaves the copy open |

- The four add up to all changes the person carries where the truth is complete. A change that no panel person has stays in, because a patient's change would too. For the panel arms the missed ones are split into "not in the panel" and "in the panel".
- **Wrong findings** are given beside the table: changes reported in a gene copy that does not have them, per person.
- Whether the genotype is right as well is a separate column.
- A wrong copy can be seen only if the similar copy lies in a region that the method was run on. Otherwise the gene is marked "wrong copy cannot be seen". For these genes the class is empty and never zero.
- The interval resamples people. A gene where fewer than 20 people carry a change gets counts without an interval.
- **The quality limit is set by one rule for every method.** On the development people and regions, it is the lowest limit at which at most 5% of the definite answers are wrong, with at least 60 answers. If no limit reaches that, the method runs without one and the table says so. The primary F1 uses no limit, as in Test 2.
- Genes are not ranked, and no gene is called safe for clinical use.

## What can be compared with each other tool

F1 over a region is for the four panel arms only. The other tools answer different questions, so each one is compared on what it gives. What they give was read on 24 December 2026 from the tool's page or paper. None was run here.

| Tool | What it gives | Compared on | Not compared on |
|---|---|---|---|
| ctyper | the closest known allele for each gene copy, and the number of copies ([page](https://github.com/ChaissonLab/Ctyper)) | the gene table, with the changes read from the chosen alleles; the number of copies | region F1. Its authors do not recommend the VCF it can write for association studies |
| Locityper | the two best haplotypes from a panel, for one locus at a time ([paper](https://doi.org/10.1038/s41588-025-02362-4)) | the gene table, with the changes read from the chosen haplotypes | changes that no panel haplotype has, which it cannot call. They count as missed and are also shown apart |
| Parascopy | copy numbers, in total and per copy; variants with a genotype for each copy and one summed over the copies ([output](https://github.com/tprodanov/parascopy/blob/main/docs/call_output.md)) | the gene table; "found on any copy"; the number of copies | region F1. Its [paper](https://doi.org/10.1016/j.xhgg.2026.100653) says most variants cannot be given to one copy, so many will be "cannot tell" |
| SDrecall | extra variant calls, placed on the coding copy ([paper](https://doi.org/10.1186/s13059-025-03928-5)) | the share found and the wrong findings, together with the ordinary caller it is made to complete | copy number. It is built to miss little, and its paper reports a precision of about 40% |

Three rules keep this fair:

- **"Found on any copy" is printed for every method.** It is right copy, wrong copy and copy left open together. A tool that finds the change and honestly leaves the copy open is then not treated like one that saw nothing.
- **Each method is judged on the genes it covers**, and all methods once more on the genes that all of them cover. A gene outside a tool's list is "not covered" and not "missed".
- **Two haplotype tools use a panel.** With their own databases they may know more people than our panels do, or the test people themselves. A tool runs with a database that holds none of the test people, and the size of the panel is given. Where it can be built from our panel people, that version is the main one.

I also propose one line for what laboratories have today: the public GATK calls of the same 1000 Genomes 30x reads, if they can be had for these people. I have not checked that. It would show whether any of these methods improves on ordinary calling.

**No fishing.** There is no test between tools and no "best tool" by its rank alone. For each tool the difference from path-walk in "right copy" is given with an interval. The level is 5% divided by the number of tools that ran, and 5% covers them all. Settings are the authors' defaults, except for the quality limit above. Every tool that was planned is named in the result, also if it failed or could not be run.

## What stops the study

| When | Check | If it fails |
|---|---|---|
| Before any graph | both haplotypes cross the region in enough panel people, and the readable share holds in their copies ([next check](FRONTIER_DUPLICATED_REGIONS.md#a-second-set-regions-with-a-disease-gene)) | next region of the group |
| Before any call | 20 people with 20 truth records, and at least half of the duplicated bases can be judged on average | next region of the group |
| Panels | the share of panel haplotypes left unknown differs by at most 5 points between path-walk and the standard panel | the cause is written down before a call is made. The region stays if the cause is how the method works |
| Development people | outside duplications at least 95% of genotypes agree, as in Test 2 | the read handling is repaired first |
| Development people | the spelling test above passes | the route is repaired first |
| Cost | the estimate from the development run lies within the ceiling | fewer people first, then Khoa decides |

A gain or a loss on the development regions stops nothing and changes no rule here.

## What the result will not say

- Nothing about places that failed the screen, such as SMN, or about regions over 1.5 Mb.
- Nothing about sequence that the assemblies do not resolve. The share of duplicated bases that could be judged stands beside every result.
- The truth and the reads come from the same cell lines, so a change that arose in culture counts as a true one.
- PanGenie reads all four panels. Another genotyper may rank them differently.
