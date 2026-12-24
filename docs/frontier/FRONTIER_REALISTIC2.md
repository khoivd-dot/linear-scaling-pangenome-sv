# Frontier realistic test 2: pre-registration (fixed 2026-12-11) and results

Status: **fixed.** Khoa approved this document as written on 2026-12-11 at 17:15 UTC, after two advisor reviews and before any new person was run. From this commit on, the "What is not changed after seeing results" rule applies; any change goes in a Deviations section. The first realistic test (`FRONTIER_REALISTIC.md`) dropped the claim, and its verdict stands. This is a new test with new people, not a rerun.

Run: stage `frontier-realistic`, `masked_index=true`, `from_run=46495187304`, `rep=t2`, from branch `claude/project-thread-cccjtl`. Summary: `docs/results/frontier_runs/frontier_realistic_rept2.json`.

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
- **Index (the one change):** PanGenie-index on chr22 masked with N outside chr22:18,400,001-21,700,000, plus the 60 genomicSuperDups partner intervals of 22q11.2 (`tier4/r22_sd_partners.bed`), plus one record per candidate panel 31-mer seen at least once elsewhere in GRCh38 (the `re-elsewhere` set, 481,878 records on the panels of run 46495187304; the test's run must reproduce that count exactly). Built by `frontier/masked_ref.sh`, the same script `frontier/diagnose.sh` uses with `MASKED_INDEX=1`; the realistic workflow builds it when dispatched with `masked_index=true`, and stops if the elsewhere set is not 481,878 records.
- **Known gap of the masked index:** the elsewhere set holds single-allele candidate k-mers. A k-mer spanning two nearby panel alleles that also occurs elsewhere on chr22 was flagged by the first index and is not flagged by this one, which may affect the two panels differently. The run's index summary reports, per panel, the bubbles, the bubbles with no unique k-mer and the unique k-mers in both the first test's index and the masked index. This depends only on the panels, not on anyone's reads, and is reported, not used to decide anything.
- **Scoring:** unchanged. rtg vcfeval in genotype-match mode against each person's diploid truth, inside the callable regions, split by GIAB v3.3 segdups; truvari alongside.

## People

- **Development (never scored for the verdict):** the 11 people of the first test (NA18906, HG02984, HG01109, HG00738, HG02135, HG02178, HG00350, HG00320, NA20870, HG03654, HG002), plus HG00673 and HG00733 from earlier runs.
- **New held-out people:** ten HPRC release 2 samples with a 1000 Genomes 30x NYGC CRAM (2504 or 698-related index), two per superpopulation, not in the graph panel and not a development person. The first test's rule is continued: per superpopulation the candidates sorted by name, shuffled with `random.Random(42)` (the same seed, no other seed tried), development people removed, and the next two in that order whose CRAM, CRAI and both winnowmap GRCh38 BAMs answer HTTP 200. A candidate who is a first-degree relative of a panel sample or of another chosen person (1000 Genomes pedigree file) is skipped. If a superpopulation has fewer than two eligible people, the shortfall is filled from the superpopulations in the order AFR, AMR, EAS, EUR, SAS. NA12878 and its first-degree relatives are skipped too. Script: `frontier/select_realistic2.py` (candidates from the HPRC release 2 assembly index, `assemblies_release2_v1.0.index.csv`, 234 samples). Its `--check-first-test` mode, which leaves out the test-2 skips, reproduces the first test's ten people exactly, so the rule is the same one. Its output is `tier4/haps_realistic2.tsv`:

  | Superpopulation | New people (population) |
  |---|---|
  | AFR | NA19468 (LWK), HG02622 (GWD) |
  | AMR | HG01150 (CLM), HG02293 (PEL) |
  | EAS | NA18960 (JPT), HG02040 (KHV) |
  | EUR | HG00272 (FIN), NA20827 (TSI) |
  | SAS | HG03804 (BEB), HG03927 (BEB) |

  Each has a truth made the same way as in the first test (dipcall-style calls from the HPRC winnowmap GRCh38 alignments of both haplotypes; NA18960's assemblies sit in the HPP folder of the HPRC bucket). None of the ten has been used in the frontier work. HG03927's chr21 assemblies were one haplotype pair of the Tier 4 chr21 scaling graphs (`tier4/haps_arm.tsv`), which is another chromosome and another question, so it stays eligible; this is listed here so the reader can judge.
- **Rule-3 person: NA12878 (Khoa's choice, 2026-12-11), in place of HG002.** HG002 is not independent any more: it was in the first test and the diagnosis, and its region-read path-walk gain is already known (−0.015, run 48684476479). NA12878 has a truth set made outside this project, the GIAB HG001 v4.2.1 GRCh38 small-variant benchmark, and has not been used anywhere in this project. Reads: its 1000 Genomes 30x NYGC CRAM (ERR3239334), handled like everyone else's (no subsampling). Two limits, stated before the run: HG001 v4.2.1 covers small variants only (no SV benchmark), and its benchmark regions cover 2.12 Mb of the 2.9 Mb region but only 326 kb of the 932 kb of segmental-duplication sequence in it, so NA12878's in-SD F1 rests on 521 truth records (of 3,236 inside its benchmark regions in 18.6-21.5 Mb; counted from the GIAB files, no reads involved). Those 326 kb are the SD sequence GIAB could resolve with short and linked reads, so they are probably the easier SDs, not a random sample of them; and because the truth is small variants only, any larger PanGenie call inside the benchmark regions counts as a false positive, which need not hit the two panels equally. Rule 3 therefore checks the claim on easier, small-variant SD sites, not on the same mix the HPRC people's truth covers. Its genotypes in the region are unphased (none of the 3,437 records carries a phased GT); vcfeval's genotype match ignores phase, but `giab_truth.py` puts every heterozygous ALT on haplotype 2, so NA12878's haplotype-level truvari numbers, outside-SD concordance included, are biased down and are not comparable to the 0.95 gate; they are reported as quality control only. The output keys keep their test-1 names (`hg002_gain`, `3_hg002`, `sensitivity_without_hg002`); in this test they hold NA12878's values, and `rule3_person` says so. HG002 becomes a development person.

## Precondition (checked on development data before any new person is run)

With the fixed index, every one of the 11 people of the first test must reach outside-SD truvari genotype concordance of at least 0.95 with the standard panel. **Met for all 11 (0.970-0.987).** Seven passed in run 48702519238; the other four (HG002 0.986, HG00350 0.981, HG01109 0.977, HG03654 0.981) were re-streamed (run 48703495981) and passed in run 48710522058 (`frontier_runs/frontier_diagnose_rep3.json`), with PanGenie coverage estimates of 29-38, the same as on their region reads.

Also visible on development data, and stated so the reader can weigh it: with the fixed index, path-walk's in-SD F1 gain over the 11 development people is +0.082 median (bootstrap interval of the mean +0.038 to +0.086, 10 of 11 positive). HG002 is the one loss (−0.027 against GIAB Q100), which would have fired criterion 3 had HG002 stayed the rule-3 person; Khoa chose NA12878 before this number was seen (the swap was decided on HG002's region-read result, −0.015).

## Missing data and stopping rule

- Each read batch is retried as in the first test (5 attempts, then a local CRAM copy). A person whose shards or genotyping still fail is a technical failure.
- A technical failure is replaced by the next eligible person of the same superpopulation in the shuffled order, only before any genotype output of the run has been looked at, and at most once per slot. Replacements are listed as deviations.
- If fewer than 8 new people complete, there is no verdict; the run is reported as incomplete.
- NA12878 has no superpopulation slot and is not replaced. If its genotyping fails, or its in-SD F1 cannot be computed, criteria 1 and 2 run on the new people alone and the result is "dropped" if either fires, otherwise "not confirmed (NA12878 missing)".
- The truth job builds every person's truth at once, so if it fails, nobody is genotyped; it is fixed and rerun before any genotype output exists, which is not a deviation.
- No person is excluded for poor genotyping (for example low outside-SD concordance); that is reported as quality control next to the verdict.

## Primary metric and kill criteria (unchanged from the first test)

Per person, the paired in-SD genotype-match F1 difference (vcfeval, path-walk minus deconstruct). Any one of these drops the claim:

1. The median paired in-SD gain across the held-out people is below 0.01.
2. The 95% bootstrap interval of the mean gain (10,000 resamples of people) includes 0.
3. The NA12878 gain against GIAB HG001 v4.2.1 is 0.005 or less.

"Held-out people" in criteria 1 and 2: the ten new people plus NA12878 (as HG002 was counted in the first test). The same numbers without NA12878 (`sensitivity_without_hg002` in the output) are reported as a sensitivity result and do not change the verdict. The 8-person minimum of the stopping rule counts the ten new people only. Computed by `frontier/realistic.py` with `REALISTIC_TABLE=haps_realistic2.tsv`.

## What a pass would mean

Path-walk panels genotype 22q11.2 SDs better than the standard panel from k-mer-recruited reads of whole-genome 30x files with a region-masked PanGenie index, in eleven people (ten new, plus NA12878 against an outside truth) not used to build or tune the method. It would say nothing about other loci, a genome-wide index or other read depths.

## What is not changed after seeing results

The people, the region, the panels, the index, the read handling, the scorer and the three criteria. Any later change goes in a "Deviations" section with its reason, as in the first test.

## Cost

One GitHub run (stage `frontier-realistic`, `masked_index=true`, `from_run=46495187304` for the panels, before those panels expire on 2026-12-30): 11 people × 8 read shards (4-18 minutes each in the first test, more with S3 retries), at about 20 jobs at a time, then one genotyping job per person: about 3-5 hours wall time. GitHub runners are free on this public repository. Recruited reads are kept 5 days; if genotyping has to be redone after that, the reads are streamed again.


## Results (run 48834212284, 2026-12-11)

**The pre-registered claim survives.** All three kill criteria were checked by `frontier/realistic.py` in the run itself (`frontier_runs/frontier_realistic_rept2.json`), and none fires:

| Criterion | Rule (claim dropped if) | Result |
| --- | --- | --- |
| 1 | median paired in-SD gain < 0.01 | +0.060 |
| 2 | 95% bootstrap interval of the mean includes 0 | +0.038 to +0.080 |
| 3 | NA12878 gain vs GIAB HG001 v4.2.1 <= 0.005 | +0.011 |

All 11 held-out people completed (10 new + NA12878; the 8-person minimum is met). Path-walk beat the standard panel inside SDs for all 11.

| Person | Standard panel, in-SD F1 | Path-walk, in-SD F1 | Gain | In-SD truth records |
| --- | --- | --- | --- | --- |
| NA19468 | 0.587 | 0.710 | +0.123 | 2,741 |
| NA20827 | 0.716 | 0.815 | +0.099 | 1,680 |
| HG00272 | 0.751 | 0.834 | +0.083 | 1,930 |
| HG02293 | 0.774 | 0.854 | +0.080 | 2,222 |
| HG02040 | 0.778 | 0.855 | +0.077 | 1,716 |
| NA18960 | 0.806 | 0.865 | +0.060 | 2,129 |
| HG02622 | 0.642 | 0.686 | +0.044 | 2,130 |
| HG01150 | 0.815 | 0.850 | +0.035 | 1,919 |
| HG03927 | 0.828 | 0.856 | +0.029 | 1,346 |
| NA12878 | 0.870 | 0.880 | +0.011 | 521 |
| HG03804 | 0.716 | 0.724 | +0.008 | 2,104 |

vcfeval genotype-match F1 inside GIAB v3.3 segdups, within each person's callable regions. Without NA12878 (sensitivity result, not the verdict): median +0.068, interval +0.043 to +0.084.

**What else the run shows (reported, not part of the verdict):**

- **Outside SDs, path-walk is slightly worse.** Its vcfeval F1 outside SDs is below the standard panel's for all 11 people, by 0.004 to 0.022 (for example 0.905 vs 0.894 for HG00272; same vcfeval scoring as the verdict). The gain is specific to the duplications, which suggests keeping the standard panel outside them (not tested here). The same loss was visible in development (0.009 to 0.021 for all 11).
- **Genotyping quality control.** Outside-SD truvari genotype concordance with the standard panel was 0.955 to 0.994 for every person (NA12878 0.994 despite the haplotype split noted above). Judged by concordance (PanGenie's coverage estimate is not recorded in this run's summary), the first test's failure did not recur.
- **The rule-3 margin is thin.** NA12878's gain (+0.011) is just over the 0.005 threshold, on 521 easier, small-variant SD sites. It comes entirely from precision: false positives fall from 94 to 68 while recall drops (0.910 to 0.889). Against a small-variant-only truth, fewer false positives may partly mean fewer larger calls the truth cannot credit, not better genotyping. HG03804's gain (+0.008) is the smallest of the ten new people.
- **Index k-mers (known-gap check).** The masked index has about 7% fewer unique k-mers than the first test's index for both panels (standard: 472,034 vs 507,381; path-walk: 430,954 vs 464,643), and about 390 (standard) and 360 (path-walk) more bubbles with no unique k-mer. The loss is similar for the two panels.

## Deviations

- **Jobs refused for billing, then retried.** The repository was private when the run started, so GitHub Actions billed minutes, and GitHub refused to start 14 read jobs (HG03804, HG03927, NA12878) for "failed payments or spending limit". Khoa made the repository public and the failed jobs were rerun (attempt 2, `rerun-failed-jobs`). All 11 genotyping jobs and the summary ran again in attempt 2 on the same index and reads. No person was replaced. The attempt-1 summary was committed automatically (9ed2d99, 19:00 UTC) before the three people were genotyped: it held vcfeval results for the other 8 (median +0.078, interval +0.057 to +0.094, claim "not confirmed (NA12878 missing)"). From that point the replacement rule could no longer apply, and none was needed. Attempt 2 (6ee9407) reproduced those 8 gains to four decimals and is the reported result.
- **Cost line.** "GitHub runners are free on this public repository" was wrong at the time of fixing: the repository was private.

- **Note added on 23 December 2026, not part of the registration.** The path-walk panel shows GRCh38 where path-walk had not compared a haplotype. In duplications, 12.8% of the truth records lie where that happened for at least one panel haplotype. Scoring the saved calls without those stretches leaves path-walk ahead in 11 of 11 people. The verdict and every number above are unchanged. See [FRONTIER_GENE_ARMS.md](FRONTIER_GENE_ARMS.md#stretches-that-path-walk-did-not-compare-and-test-2).
- **Correction of the scoring code, 24 December 2026.** `realistic.read_haploid` kept one truth record where a haplotype has two at the same position with the same REF (a changed base with an insertion right behind it). It now keeps both. Counted in the saved truth files, this lost 1 of 29,711 in-SD records, in HG02293; NA12878, whose margin is thin, lost none. One record cannot change a criterion, so nothing was rescored and the numbers above stand.

## What this does and does not show

In ten people never used to build or tune the method, plus NA12878 against an outside truth, path-walk panels genotype 22q11.2 segmental duplications better than the standard vg deconstruct panel from k-mer-recruited whole-genome 30x short reads, with a region-masked PanGenie index. The gain (median +0.060 F1) is smaller than on the 11 development people with the same index and read handling (+0.082, same scorer; development numbers were visible when the fix was chosen), though the intervals overlap (+0.038 to +0.086 there) and comes with a small loss outside duplications.

It does not show: other loci or a genome-wide index; other read depths; that path-walk beats dedicated tools (Locityper, ctyper, Parascopy), which were not compared; or that the truth inside SDs is right, since ten of the eleven people's truth comes from assembly alignments to GRCh38, the same kind of alignment the path-walk caller uses. A head-to-head with those tools, on their own loci and on less circular truth, is a separate test to pre-register.
