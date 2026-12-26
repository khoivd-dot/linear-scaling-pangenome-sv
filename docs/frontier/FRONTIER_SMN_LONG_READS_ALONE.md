# SMN with long reads alone: scoring and rules (B06)

Status: **done. The rules were fixed on 25 December 2026, and the 32 people were compared once, on 26 December ([result](FRONTIER_SMN_LONG_READS.md)).** Khoa saw the design with its cost and approved the main run on 25 December, on the condition that the check on twelve people passes. It passed. Khoa chose this study on 24 December, and the rules were first written before any long read was opened. The cutoffs are Claude's proposals. The comparison of path-walk with vg at SMN is [closed](FRONTIER_GENE_LONG_READS_SCORING.md#recommendation-after-b07s-count), and nothing here tests a graph.

## The question

**Of the small changes that people really carry in SMN1 and SMN2, how many do public long reads find on the right gene, how many on the wrong one, how many are missed, and for how many can the reads not tell?**

The study describes one method. It tests no hypothesis and has no winner. Long reads are already used on SMN in patients ([papers](FRONTIER_LITERATURE.md#findings-that-affect-the-design), point 7). What this could add is a check of each change against complete assemblies, in people without the disease. Whether someone has done that already has to be searched for properly before anything is published.

## People and reads

- **32 people**: the SMN candidates with HPRC's new R10.4.1 reads, confirmed by B02. There were 33 until the lists were built. One occurs in an earlier test of this project and is left out. These reads did not help build the Release 2 assemblies that serve as the reference ([data](FRONTIER_GENE_LONG_READS_DATA.md)).
- **Uncorrected reads only.** Correction could change the bases that tell the genes apart.
- **The method** is [step 1, 2, 4 and 5 of B07's description](FRONTIER_GENE_LONG_READS_ARMS.md#how-each-arm-would-work), without a panel. A molecule gets its gene from the 10 kb after the gene.
- **Development people come first**: one to measure cost, then eight more, then [twelve people](FRONTIER_SMN_LONG_READS.md#twelve-people-the-repair-has-not-seen) whom the finished steps have not seen. None of them is among the 32.

I propose one more line on the same reads, because it costs almost nothing: the same caller after ordinary mapping, without the naming step. It shows what a laboratory gets that does nothing special at SMN. It is described beside the method and not tested against it.

## What is counted

The matching and the reference are those of the [gene benchmark](FRONTIER_GENE_SCORING.md#matching). One unit is one change on one gene.

| Result | Meaning | Classes in `match.py` |
|---|---|---|
| Found, right gene | reported on the gene that carries it | `correct_copy` |
| Wrong gene | reported on the other gene, or on both when one has it | `wrong_copy`, `over_placed` |
| Missed | the method gives an answer here without the change | `missed.absent`, `missed.no_record`, `missed.unphased`, `missed.conflict`, `missed.search_limit` |
| Cannot tell | reported without a gene, or no answer at this place | `unassigned`, `placement_unverified`, `missed.no_call`, `missed.unsupported`, `missed.failed` |

The four add up to all changes in the reference whose gene is known. **The main number is the share found on the right gene, as a mean over people.** Beside it stand:

- the other three shares, in the same way;
- **false findings**: changes reported on a gene that is shown not to have them, per person and per 10 kb that could be judged;
- how many people have every change right and no false finding;
- the number of SMN1 and SMN2 copies, against the assembly and, for the total of both, the [independent count](FRONTIER_GENE_REFERENCE.md#an-independent-copy-total), and the number of copies that carry a change;
- single bases apart from insertions and deletions, and these apart inside and outside runs of one base;
- the same result with the reads thinned to 30x and 15x. This tells a laboratory how much sequencing it needs.

**What "right gene" does not prove.** The method and the reference name a gene by the same 10 kb. A low share on the wrong gene therefore shows that molecules reach that stretch and are read correctly. It does not show that the rule is right for every person. The independent copy count does not test the rule either, because it gives only the total of both genes. This page called it an outside check of the rule until 26 December 2026, which was wrong.

Two counts on assemblies of people used before show how often the 10 kb and another sign point to different genes:

- The exon 7 base that doctors tell SMN1 and SMN2 apart by names the other gene in [8 of 180 copies](FRONTIER_GENE_REFERENCE.md#why-the-rule-changed-on-23-december-2026) (4%, 95% interval 2 to 9%).
- The 40 kb beyond the 10 kb name the other gene in [5 of 69 copies](FRONTIER_GENE_PAIRS.md) (7%, 2 to 16%).

Genes exchange sequence, so neither sign is always right, and these are not error rates of the method. **Both numbers stand beside the result, with the sentence that the error rate of this study doesn't contain them.** Added on 26 December 2026, before any call of the 32 people was compared with an assembly.

## How precise 32 people are

The interval resamples people. Its half-width depends on how much people differ:

| Spread between people (SD, points) | 20 people | 25 people | 32 people |
|---|---|---|---|
| 1.5 | 0.7 | 0.6 | 0.5 |
| 3 | 1.4 | 1.2 | 1.1 |
| 5 | 2.3 | 2.1 | 1.8 |
| 7.5 | 3.5 | 3.1 | 2.7 |
| 10 | 4.7 | 4.1 | 3.6 |

In the eight development people the spread was about 7.5 points, before the repair that B02 made afterwards. In the nine people of the check it was about 1.5.

If a kind of error is seen in none of 32 people, up to 11% of people could still have it (exact 95% interval; 14% with 25 people and 17% with 20). So the study can say that an error is not common, and never that it does not happen. This sentence belongs in every summary.

With a median of [36.5 usable changes](../results/gene_benchmark/smn_variant_count.json) per person, 32 people carry roughly 1,200. They are not 1,200 independent tests, because many people share the same changes. The number of different changes is therefore given as well.

## What stops it

| When | Check | If it fails |
|---|---|---|
| Before a read is opened | B02's list of allowed runs for each person, with its checksum | that person is left out |
| Before a read is opened | someone has read HPRC's terms for these reads, whose paper is not out | nothing is published. Khoa decides whether to compute |
| One development person | cost of reading about 137 GB, times the number of people | above the ceiling: Khoa decides |
| Each run | it matches the person's known genotypes away from SMN and CYP2D6. B02's page gives the margin, which was set after the check and before any of the 32 was read | the run is left out before the calling. A person without a usable run is left out of the main numbers. Beside them stands the share if all changes of such people count as "cannot tell". The number of runs and people left out is reported first |
| Twelve people the steps have not seen | [B02's gate](FRONTIER_SMN_LONG_READS.md#twelve-people-the-repair-has-not-seen): at least 60 judged claims, at most 5% wrong, at least 80% of the changes found on the right gene as a mean over people, an answer for everyone | back to development. The main people are not read |
| Before the main run | at least 20 confirmed people. After it, at least 20 with a usable run | the result is called a pilot |
| Main run | none on results. A failed run is repeated once, then counts as "cannot tell" | |

This one gate replaces two, on 24 December 2026 and before these people's reads were opened. The thresholds and test people of the old pilot were planned for it, but too few of them have the new R10.4.1 runs. Eight development people were read before, and the settings come from them.

The 80% is new. The old gate asked for 50%, because short reads were expected to place only a part. In B07's count reads of this length place 99.98% of the changes, so a method that finds fewer than 80% has a fault that should be repaired first.

The main people are read once with fixed settings. The result is reported whatever it is, and the settings are not changed afterwards.

## What it will not say

- It gives no advice for a patient, and it does not test the detection of spinal muscular atrophy. The people are not patients, and few of them, if any, lack SMN1.
- It says nothing about HiFi reads, older nanopore reads or other callers.
- Reads and reference come from the same cell line, and both contain nanopore data ([limits](FRONTIER_GENE_LONG_READS_DATA.md#is-the-assembly-still-a-fair-reference)). Insertions and deletions in runs of one base count only where HiFi reads support them.
