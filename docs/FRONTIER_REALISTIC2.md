# Frontier realistic test 2: pre-registration (DRAFT, not yet fixed)

Status: **draft for Khoa's review (2026-12-11), revised after an advisor review the same day. Nothing in it has run on a new person.** It is fixed once Khoa approves it and the commit is pushed; from then on the "What is not changed after seeing results" rule applies. The first realistic test (`FRONTIER_REALISTIC.md`) dropped the claim, and its verdict stands. This is a new test with new people, not a rerun.

## Why a second test

The diagnosis (`FRONTIER_GENOTYPING_NEXT.md`) found that the first test measured a broken setup. PanGenie estimates read coverage from the largest peak of its histogram of graph k-mer counts. The first test's index covered all of chr22. The peak was 1 for all 5 low-group people whose PanGenie log could be checked (HG002, HG00350 and HG03654 had no log). The likely reason, supported by the fix below but not isolated (the fix changes two things), is that reads recruited from elsewhere on chr22 hit graph k-mers once or twice and outnumber the region's k-mers. The fix was chosen on development data only (run 48702519238, `frontier_runs/frontier_diagnose_rep2.json`):

| Index (recruited reads, 7 development people) | PanGenie coverage estimate | Outside-SD genotype concordance (standard panel, truvari) |
|---|---|---|
| First test: chr22 + SD partners | 1 for 5 people, 25-26 for 2 | 0.59-0.98 |
| **Fix: chr22 masked with N outside 18.4-21.7 Mb, + SD partners, + every panel k-mer seen elsewhere in GRCh38** | 25-32, the same as on region reads for every person | 0.970-0.987 |
| Rejected: first index with PanGenie `-c` (all read k-mers) | 122-156 | 0.943-0.977 |
| Control: fixed index, region reads | 25-32 | 0.971-0.988 |

**How the fix was chosen, and what was visible.** The two candidates (masked index, `-c`) and the mask bounds (the region's 100 kb read-recruitment flanks, 18.5-21.6 Mb, plus another 100 kb) were set before the run; no other mask was tried. The selection rule was the gate from `FRONTIER_GENOTYPING_NEXT.md` (outside-SD concordance at least 0.95 for every person): the masked index passed for all 7, `-c` failed for HG00738 (0.943) and HG02984 (0.949). The in-SD numbers were visible when the choice was made and also favoured the masked index: path-walk's in-SD F1 gain on these 7 development people was +0.082 median (7 of 7 positive) with it, +0.031 with `-c`, +0.042 with the first index, and +0.092 on region reads. So the choice cannot be shown to be blind to the outcome metric. It does not touch the new people.

## Design (everything not listed here is as in `FRONTIER_REALISTIC.md`)

- **Graph and panels:** unchanged. The panels of run 46495187304 (one monolithic PGGB build of 22q11.2 from the 20 samples of `tier4/haps_heldout.tsv`; vg deconstruct and path-walk panels, `max_missing = 1`).
- **Reads:** unchanged. Every primary read of each person's whole-genome 30x file, in 8 shards, kept by BBDuk if it shares a 31-mer with the region, its flanks or a panel allele (k-mers seen more than 10 times elsewhere in GRCh38 dropped).
- **Index (the one change):** PanGenie-index on chr22 masked with N outside chr22:18,400,001-21,700,000, plus the 60 genomicSuperDups partner intervals of 22q11.2 (`tier4/r22_sd_partners.bed`), plus one record per candidate panel 31-mer seen at least once elsewhere in GRCh38 (the `re-elsewhere` set, 481,878 records on the panels of run 46495187304; the test's run must reproduce that count exactly). Built as in `frontier/diagnose.sh` with `DIAG_FIX=1`; for this test the realistic workflow's index step builds it.
- **Known gap of the masked index:** the elsewhere set holds single-allele candidate k-mers. A k-mer spanning two nearby panel alleles that also occurs elsewhere on chr22 was flagged by the first index and is not flagged by this one, which may affect the two panels differently. Before the test, the number of unique k-mers per panel in the first and the masked index is reported for the development panels.
- **Scoring:** unchanged. rtg vcfeval in genotype-match mode against each person's diploid truth, inside the callable regions, split by GIAB v3.3 segdups; truvari alongside.

## People

- **Development (never scored for the verdict):** the 11 people of the first test (NA18906, HG02984, HG01109, HG00738, HG02135, HG02178, HG00350, HG00320, NA20870, HG03654, HG002), plus HG00673 and HG00733 from earlier runs.
- **New held-out people:** ten HPRC release 2 samples with a 1000 Genomes 30x NYGC CRAM (2504 or 698-related index), two per superpopulation, not in the graph panel and not a development person. The first test's rule is continued: per superpopulation the candidates sorted by name, shuffled with `random.Random(42)` (the same seed, no other seed tried), development people removed, and the next two in that order whose CRAM, CRAI and both winnowmap GRCh38 BAMs answer HTTP 200. A candidate who is a first-degree relative of a panel sample or of another chosen person (1000 Genomes pedigree file) is skipped. If a superpopulation has fewer than two eligible people, the shortfall is filled from the superpopulations in the order AFR, AMR, EAS, EUR, SAS. The selection script and the actual list go into this file before it is fixed.
- **HG002 (decision pending, Khoa):** HG002 is the only person with a truth set made outside this project (GIAB Q100 v5.0q), but it is not independent: it was in the first test and in the diagnosis, and on region reads its path-walk gain is already known (−0.015, run 48684476479), which would trigger criterion 3. Run 48710522058 shows its value with the fixed index before the test. Options: keep criterion 3 with that value written here first; replace HG002 with a person not yet seen who has an outside truth set; or drop criterion 3 and decide on criteria 1-2 over the ten new people. This draft is not fixed until that choice is made.

## Precondition (checked on development data before any new person is run)

With the fixed index, every one of the 11 people of the first test must reach outside-SD truvari genotype concordance of at least 0.95 with the standard panel. Seven have passed (0.970-0.987, run 48702519238). The other four (HG002, HG00350, HG01109, HG03654) are being re-streamed (run 48703495981) and will be checked the same way. If any of them fails, the test does not run; a new fix is checked on all 11 and needs a new pre-registration.

## Missing data and stopping rule

- Each read batch is retried as in the first test (5 attempts, then a local CRAM copy). A person whose shards or genotyping still fail is a technical failure.
- A technical failure is replaced by the next eligible person of the same superpopulation in the shuffled order, only before any genotype output of the run has been looked at, and at most once per slot. Replacements are listed as deviations.
- If fewer than 8 new people complete, there is no verdict; the run is reported as incomplete.
- No person is excluded for poor genotyping (for example low outside-SD concordance); that is reported as quality control next to the verdict.

## Primary metric and kill criteria (unchanged from the first test)

Per person, the paired in-SD genotype-match F1 difference (vcfeval, path-walk minus deconstruct). Any one of these drops the claim:

1. The median paired in-SD gain across the held-out people is below 0.01.
2. The 95% bootstrap interval of the mean gain (10,000 resamples of people) includes 0.
3. The HG002 gain against GIAB Q100 v5.0q is 0.005 or less.

"Held-out people" in criteria 1 and 2: depends on the HG002 decision above.

## What a pass would mean

Path-walk panels genotype 22q11.2 SDs better than the standard panel from k-mer-recruited reads of whole-genome 30x files with a region-masked PanGenie index, in ten people not used to build or tune the method. It would say nothing about other loci, a genome-wide index or other read depths.

## What is not changed after seeing results

The people, the region, the panels, the index, the read handling, the scorer and the three criteria. Any later change goes in a "Deviations" section with its reason, as in the first test.

## Cost

One GitHub run: 10 people × 8 read shards (4-18 minutes each in the first test, more with S3 retries), at about 20 jobs at a time, then one genotyping job per person: about 3-5 hours wall time. GitHub runners are free on this public repository. Recruited reads are kept 5 days; if genotyping has to be redone after that, the reads are streamed again.
