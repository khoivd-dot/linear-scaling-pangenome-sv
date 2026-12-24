# Gene benchmark: draft registration for the SMN question (B10)

**This is a draft, not a registration.** Written on 23 December 2026, before any pilot call existed. It follows the registration template in Khoa's benchmark kit and collects what the other documents have settled, so that the open items are visible. It binds nobody until the freeze steps at the end are done and Khoa has signed it. No final case is unlocked by it.

| Field | Entry |
|---|---|
| Version | 0.3, draft, on hold |
| Locus and question | SMN1/SMN2, one confirmatory question |
| Approver | Khoa. Not yet approved |
| Registered with | Nowhere yet. Where to register is Khoa's choice |

## Question

**On hold since 24 December 2026.** The pilot showed that short reads cannot tell which of the two SMN genes most variants are on ([evidence](FRONTIER_GENE_REFERENCE.md#which-short-words-tell-smn1-from-smn2)). The question below therefore cannot be scored as written. Khoa chose on 24 December to keep it and move to long reads, so the entries below that rest on short reads will be replaced.

Among independently verified small variants whose paralog is known, how much does B+ change the share found on the correct paralog compared with A+, on held-out short reads? The estimate is the mean over people of the difference B+ minus A+, with equal weight for each person. A positive value favours path-walk. The formula, the denominators and the treatment of failed runs are in [FRONTIER_GENE_SCORING.md](FRONTIER_GENE_SCORING.md#primary-question).

Everything else is secondary or exploratory: structural variants, copy counts, exon-block dosage, phase, every CYP2D6 endpoint, B+ against C+, arm D and the specialist callers. None of them can rescue a failed primary question.

This study cannot show:

- carrier status or any clinical meaning;
- that path-walk finds variants missing from its panel, because the readout reports only changes the panel has;
- results for people unlike the candidates, who come from public long-read assemblies and passed an anchoring check;
- what a copy was originally, when gene conversion has replaced the gene together with its surroundings.

## People

| Item | State |
|---|---|
| Where candidates come from | 144 people with public HPRC Release 2 assemblies and short reads, not used by this project and not related to anyone it used |
| Upper limit for SMN | 52 to 59 people with both haplotypes anchored, depending on how much outside sequence is required |
| Choice of that length (5, 20 or 100 kb) | Open. The pilot used 20 kb, which leaves 55 people |
| Permission, specimen identity and kinship | Not reviewed for anyone |
| Groups | Families stay together. The split into evaluation and calibration people has not been drawn |
| Panel | Donors, relatives and cohort overlap are checked against the evaluation list by keyed digest before a graph is built |
| Prior exposure | Recorded per tool. Nobody whose calls were read in a software check may be evaluated |

## Reference

The rules are in [FRONTIER_GENE_REFERENCE.md](FRONTIER_GENE_REFERENCE.md). Variants come from the person's own assembly, on copies named by the 10 kb downstream of the gene. Absence counts only inside the person's mask.

One requirement is met at SMN and not at *CYP2D6*. The rules ask for a total copy number that the assembly did not contribute to. In the pilot it comes from the short reads that the arms also use, which is allowed for development only. **Without an independent total for the final people, their masks stay closed and the primary question cannot be scored.** This has to be solved before a freeze.

Two public read sets could supply it: the 1000 Genomes phase 3 low-coverage genomes, which are a different library, and HPRC's Omni-C reads in people whose assembly was phased from their parents. By a comparison of ID lists alone, one or the other exists for 50 to 56 of the 52 to 59 SMN candidates, and nobody is in both. The MLPA workbook covers 14 to 16. Both were tested on development people, by a pass rule written before the test. Both passed at SMN and both failed at *CYP2D6* ([result](FRONTIER_GENE_REFERENCE.md#result-usable-at-smn-not-at-cyp2d6)). At *CYP2D6* only the 3 to 5 candidates in GeT-RM have an independent total.

## Arms and settings

| Item | State |
|---|---|
| A+, B+, C+ | Same panel people, same graph for A+ and B+, same reads, same readout |
| Graph settings | PGGB v0.6.0 as in the 22q11.2 development graph |
| Cut of each haplotype | By the two outer ends of the interval ([rule](FRONTIER_GENE_ARMS.md#the-ends-of-the-interval)) |
| Stretches path-walk did not compare | Treated as unknown by the readout, through the coverage file. B's variant file alone would show them as GRCh38 |
| Readout rule (k and minimum molecules) | None is possible at SMN. The plan was to choose it on four development people by [written steps](FRONTIER_GENE_ARMS.md#who-sets-the-thresholds) |
| Number of graph builds | Open. The pilot builds two and shows how much the result depends on the build |
| Final panel | Open. The pilot's panel is 20 development people |
| Frozen code, images and references, with hashes | At the freeze |

## Statistics

| Item | State |
|---|---|
| Interval | 95%, whole families resampled, both arms kept together, 10,000 replicates, fixed seed |
| Benefit margin | Open. The larger of 1 point and the upper bound of the rerun noise |
| Limits for wrong copies, lost coverage and false calls | Open. The larger of a floor and the rerun noise, with a ceiling above which they stay open |
| Development families needed for that noise | Open. The four test people of the pilot are too few, so their values are provisional |
| Minimum families | Open. With 50 to 59 families the study can show a true gain of 4 points with 90% power, or 5 points without bases that only match the other gene |
| Several questions | One confirmatory question, so no correction. Everything else is reported without a claim |
| Looks at the result | One |

"Added value" needs the lower bound of the gain above the margin and the upper bound of all three harms within their limits. While any limit is blank the scorer calls the result exploratory. An interval that includes zero is inconclusive and does not show that the arms are equal.

## Order of work and access

1. The custodian fixes reference, masks and windows, and records their checksums.
2. Khoa signs the dated protocol with its code, image and list hashes and a cost ceiling for the final run.
3. The arms run on reads alone. Every planned cell gets a row, including failures. Allowed retries: a job that stopped for a technical reason, with the same settings.
4. The calls are sealed by checksum before anyone opens the reference.
5. Two Opus agents review masked packets. Their results are labelled AI-reviewed.
6. The frozen reference is scored once. Corrections go into a second, separate analysis.

A known weakness: all task threads share one project folder, so the separation between custodian and callers is a rule and not a lock. Under the plan the result stays exploratory until someone independent holds the evaluation labels.

## What must be settled before a freeze

| Open item | Who | Depends on |
|---|---|---|
| Independent total copy number at *CYP2D6* for the final people (SMN is solved) | B02, B01 | A third source, such as HPRC's new nanopore reads, tested by the same rule |
| Someone independent to hold the evaluation labels | Khoa | A person or service outside this project |
| Permission and specimen identity of the candidates | B01, Khoa | Review of the data terms |
| A long-read design with its cost | B02, B06, B07, B00, approved by Khoa | Independent long reads for enough people |
| Margins, limits and minimum families ([table](FRONTIER_GENE_DECISIONS.csv), all blank) | B06, approved by Khoa | More development families than the pilot has |
| Cost ceiling for the final run | Khoa | Cost measured in the pilot |

## Versions and deviations

| Date | Version | Change |
|---|---|---|
| 2026-12-23 | 0.1 | First draft |
| 2026-12-23 | 0.2 | Links to the pilot gate and the decision table; possible sources for the total copy number |
| 2026-12-24 | 0.3 | On hold: no marker tells SMN1 from SMN2. Reviewer practice passed |
| 2026-12-24 | 0.4 | Independent copy totals: both sources usable at SMN, neither at *CYP2D6* |
