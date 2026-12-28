# Gene benchmark: copy-specific variants in SMN1/SMN2 and CYP2D6

Protocol version 0.1, 2026-12-23. Status: development. Nothing here is registered, no evaluation label has been opened, and no accuracy result exists for either gene.

The question is whether a variant recovered by path-walk exists in the sample and belongs to the gene copy we report. SMN1/SMN2 tests variant attribution. CYP2D6/CYP2D7 tests agreement with established callers. The work follows Khoa's plan of 18 December 2026 (tasks B00 to B14), which extends the plan of 14 December (P00 to P13). All earlier registrations, verdicts and negative results stay as they are.

## Baseline (B00)

The reference revision is `5bf11756bafaa54135d6d99716e49091541e9dc3`. On 2026-12-23 `main` was still at that commit.

| Check | Result |
|---|---|
| Files changed since the pin | 0 |
| Realistic test 1 and test 2 verdicts, recomputed from the committed summaries | dropped; survives |
| Test 2 mean in-SD genotype F1, deconstruct and path-walk | 0.7528 and 0.8117 |
| Test suite | 322 passed, 2 skipped (samtools missing) |
| Kit checksums, marker counts, fixture scores and overlap probe | all match the kit |

This replay recomputes summary counts. It did not rebuild a graph, process reads or rerun a genotyper. The record is [`baseline.json`](../results/gene_benchmark/baseline.json).

### Archives

GitHub deletes the panel files of run 46495187304 on 30 December 2026. All six of that run's artifacts and the 26 that remained from Test 2 (run 48834212284) were copied to private project storage on 2026-12-23. Every copy matches the SHA-256 that GitHub reports. The Test 2 read shards and index inputs expired on 16 December and were not recovered. The gene studies do not need them, because both cover 22q11.2 only.

## Names and contracts

[`schema.py`](../../pipeline/benchmark/frontier/gene_benchmark/schema.py) holds the arm and endpoint names and checks every table row. Modules import it and never copy its lists.

| Arm | What it is |
|---|---|
| A, B, C | Deconstruction, path-walk, and direct assembly alignment without a graph, from the same donors |
| A+, B+, C+ | The same three panels with one shared copy-evidence readout on held-out reads |
| S:tool | A specialist: SMNCopyNumberCaller, Parascopy, Cyrius, Aldy or Stargazer |
| D, E | Exploratory. D is path-walk with two export faults repaired; E is the regional candidate from the 14 December plan |

| Endpoint | Value | Notes |
|---|---|---|
| `smn.small_variant` | present or absent, with a copy | Proposed primary endpoint; contrast B+ minus A+ |
| `smn.sv` | present or absent, with a copy | |
| `smn.block_dosage` | decimals for exons 1-6 and 7-8 | SMN1 and SMN2 together; cannot assign a variant to a gene |
| `smn.gene_cn` | whole counts: SMN1 full, SMN2 full, partial | |
| `smn.phase` | copies on each homolog | 1+1 and 2+0 are different values |
| `cyp2d6.small_variant`, `cyp2d6.sv` | present or absent, with a copy | |
| `cyp2d6.region_cn` | whole counts by segment | `5utr`, `intron2`, `intron6`, `exon9` |
| `cyp2d6.structure`, `cyp2d6.diplotype` | two ordered haplotypes | Homologs may swap; tandem order and repeats may not |

The checks reject a row in the cases that would make missing evidence look like a result:

- a no-call, failure or unsupported cell that carries a value or lacks a reason;
- a negative reference label without a callable mask;
- a call marked resolved while alternatives remain;
- an exon 7 marker type or any other name used where a physical gene copy is required;
- a sum of copies given where separate counts are required.

One `execution` row per planned cell records whether a method ran, so a donor with no findings cannot be confused with a job that never finished.

## Who owns what

| Task | Files | May see evaluation labels |
|---|---|---|
| B00, B08, B10, B11, B14 lead | `schema.py`, `budget.py`, `bundle.py`, this document, README, workflow | No |
| B01, B02, B12 custodian | `eligibility.py`, `reference.py`, `anchors.py`, `variant_count.py`, `person_reference.py`, `pilot.py`, `review.py` | Yes, in a private workspace |
| B03, B07 graph | `arms.py`, `copy_evidence.py`, `locus_pilot.sh`, `locus_pilot.py` | No |
| B04 SMN | `smn.py` | No |
| B05 CYP2D6 | `cyp2d6.py` | No |
| B06, B09, B13 evaluator | `score.py`, `match.py`, `check_results.py` | Only after predictions are sealed |

The task threads share one project folder, so this separation is a working rule and has no technical enforcement. Under the plan, results stay exploratory until someone independent holds the evaluation labels.

This repository is public. Sample-level labels, calls and identities stay out of commits, pull requests and CI logs. Only aggregate counts and keyed digests may be committed.

## Compute and cost

Khoa's rule is that experiments run on their Kaggle notebook or Google Cloud credit. The `run` table accepts only `kaggle`, `gcp` and `local_synthetic` as a backend. Synthetic unit tests also run in the working container and in CI.

Google Cloud has worked since 2026-12-23, 13:55 UTC, with a limit of 12 CPUs at once over all regions. Every machine gets a time limit with automatic deletion, and each one is checked afterwards, because a stopped machine keeps its disk. Kaggle has answered every request with "Too many requests", so it is unproven. Its [documentation](https://www.kaggle.com/docs/notebooks) lists 4 CPU cores, 30 GB of memory and 12-hour sessions; those figures came from a search summary. The 22q11.2 jobs ran on 4-core, 16 GB GitHub machines.

`budget.py` scales the measured 22q11.2 job hours to a planned stage. For a pilot of four development donors, two loci and two graph builds each:

| Item | Estimate |
|---|---|
| Compute, with every job run twice to allow for retries | 143 vCPU hours |
| Kaggle | about 36 session hours, free |
| Google Cloud | about $21: $9.37 of compute at $0.0655 per vCPU hour, plus $12 for a 500 GB disk for one week |
| Ceiling, raised by Khoa from $50 to $200 on 2026-12-24 | $200 in total, including what is spent, with 20% held back |

The two graph builds also supply the rerun noise that B06 needs for its margins. A second sample of reads would cost extra.

The unit costs come from another locus, so the first development donor has to be measured before the rest are launched. Arm C, the new readout and the specialist callers have not been measured and are not in the estimate. The compute price is the n2-highmem-16 on-demand rate in us-central1 ($1.048 an hour for 16 vCPUs) from third-party price lists, and the disk price also needs checking against the calculator. The main long-read run needs Khoa's approval of its design and estimate first.

```bash
python3 pipeline/benchmark/frontier/gene_benchmark/budget.py --donors 4 --loci 2 --graph-replicates 2 \
    --usd-per-vcpu-hour 0.0655 --fixed-usd 12 --ceiling-usd 200
```

### Job queue

State on 2026-12-24, 00:30 UTC: every job is done except 21, which is running, and the SMN parts of 12 and 13. Those stopped before any SMN read was scored, because the readout cannot name the gene there (jobs 23 and 25). Khoa has since chosen to keep the SMN question and move to long reads. Everything so far comes to about $6 by estimate; the bill has not been checked.

| Order | Job | Pass when |
|---|---|---|
| 1 | B03: convert the two archived 22q11.2 panels with the audit counters on | The output equals the archived bubbles VCF, and path-walk shows 3,957 skipped edits |
| 2 | B06: `calibrate_22q.sh` (PR 25) on the saved Test 2 calls of ten people already used in the project | It writes `constants_22q.json` and `families_22q.json` for ten people |
| 3 | B01: replay the roster screen in a private notebook, run by the custodian | The aggregate counts equal the kit's `roster_counts.json` |
| 4 | B02: `anchors.py` (PR 21) in the same private notebook, on the private candidate list and the public HPRC Release 2 checks | It prints counts by first failing reason for SMN and CYP2D6 |
| 5 | B04: SMNCopyNumberCaller v1.1.2 unit tests, then one public CRAM (14.9 GB, plus 3.3 GB of reference) | The caller's tests pass and the run finishes, with its time and memory recorded |
| 6 | B05: Cyrius v1.1.1 on the same public CRAM as job 5, a software check only | The run finishes and its output parses, with its time and memory recorded |
| 7 | B07: rebuild the 22q11.2 graph, which the archives do not hold, and export arms A to D from it (PR 29) | Every stage finishes with the pinned tools, and the graph's paths and the panels pass the audit |
| 8 | B07: genome-wide k-mer count for the copy-evidence check | A count file exists for the pinned reference, with its digest and settings recorded |
| 9 | B02: count the usable SMN variants per person, only in people this project has already used | It writes the distribution over people, with no per-person row in the public result |
| 10 | B06: repeat the family simulation with the SMN counts of job 9 | It writes power at 50 and 59 families and the smallest gain each can show |
| 11 | B02: the same count for CYP2D6 and CYP2D7, then job 10 for CYP2D6 | It writes the distribution over people, and the repeated SMN count equals job 9 |
| 12 | B07: first part of the SMN and CYP2D6 pilot ([`locus_pilot.sh`](../../pipeline/benchmark/frontier/gene_benchmark/locus_pilot.sh) at 12f08a1): both graphs twice, all arms, the k-mer count and the readout of four thresholds people | Every step finishes, or a set limit stops the run and is recorded |
| 13 | B07: second part, the four test people on both graph builds, with the readout rules chosen from job 12 | B02's reference and masks exist, the rules are named first, and the calls are checksummed before anyone compares them |
| 14 | B07: repeat the export check of job 7 on both strands (`--both-strands`), on the saved 22q11.2 exports | It reports, for each arm, how many segments outside the main strand are wrong or were never compared. Done; job 19 explains nearly all of the 1,009 further segments |
| 15, 16 | B07: count how much of Test 2 lies in stretches that path-walk had not compared, then score the saved calls again without them | The original counts repeat exactly, and both scores are reported. Done: path-walk stays ahead in 11 of 11 people inside duplications ([details](FRONTIER_GENE_ARMS.md#stretches-that-path-walk-did-not-compare-and-test-2)) |
| 17 | B07: how much of the panel's gene copies each arm leaves open (`locus_pilot.py unknown`) | One share per arm, locus and build. Done for all four builds |
| 18, 19 | B07: why the shares and the export check differ between the arms, from assemblies and exports alone | A cause is named for each arm. Done; job 20 supplied the cause for deconstruct ([details](FRONTIER_GENE_ARMS.md#what-the-exports-do-with-the-smn-genes)) |
| 20 | B07: the same from committed code on every build, and whether the 10 kb filter hides missing SMN genes in arm A | The raw deconstruct output is compared with the filtered one, and the side version A-keep is written |
| 21 | B02: total gene copies from 1000 Genomes low-coverage and HPRC Omni-C reads, development people only | The rule written before the run gives an outcome for each source and locus ([rule](FRONTIER_GENE_REFERENCE.md#the-test-on-development-people)). Done: both sources pass at SMN (35 of 37 and 20 of 21 people right) and fail at *CYP2D6* (56 of 72 and 20 of 34) |
| 22 | B02: real HG002 reads at both loci for the reviewers' practice cases | 12 cases per locus exist, with the answer key worked out by the written rules |
| 23 | B07: name the SMN panel copies by the reference's rule and count what then marks each gene (`locus_pilot.sh panels`), with one CYP2D6 readout repeated | The counts exist before any SMN read is scored, and the repeated rows are identical. Done: they are, and in B, C and D nothing marks either gene |
| 24 | B07: arm A's side version with its large site split into records (`arm_a_deletions.py`) | At most 5% of the real gene copies are lost on both builds. Done: 2 of 71 on each |
| 25 | B07: the count of job 23 made from the assemblies themselves | It shows whether the genes or the exports are the cause. Done: the genes |
| 26 | B06: repeat the calibration of job 2 with the matching rule added after the CYP2D6 pilot | The chosen settings stay the same, or the change is recorded before the registration. Done: they stay the same ([details](FRONTIER_GENE_SCORING.md#fifth-result-the-changed-matching-rule-on-22q112-2026-12-24)) |
| 27 | B07: which share of SMN variants a long molecule can place on its gene, and what each arm's panel adds, on molecules cut from assemblies (`molecule_reach.py`) | The shares exist for 10 to 100 kb before any long read is opened. Done: 99.98% at the length of the best public set, without a panel; B places at most 0.02% that A does not ([details](FRONTIER_GENE_LONG_READS_ARMS.md)) |
| 28 | B00: share of each duplicated region that short words can read, from the reference alone (`region_screen/`) | 22q11.2 and *CYP2D6* pass, *SMN1* and *SMN2* fail; otherwise no region is chosen with this rule. Done: all four as expected, 226 of 273 regions pass ([details](FRONTIER_DUPLICATED_REGIONS.md)) |
| 29 | B07: which drawn regions the panel people's assemblies cross and short words can still read there; then the four panels of three development regions (`region_people.py`, `region_panels.sh`) | A development region and ten more exist in each group, the two places with a known answer come out as expected, and time and memory are known for each step. Done: the groups are full, *SMN* came out as expected, 22q11.2 was not measured because of a badly chosen window, and a region takes 7 to 17 minutes on 4 processors ([details](FRONTIER_DUPLICATED_REGIONS_PANELS.md)) |
| 30 | B02: SMN from the new nanopore reads of one development person, from the public files to variants per gene (`smn_long_reads.py`) | Every run matches the person's published genotypes, and time and memory are known for each step. Done ([result](FRONTIER_SMN_LONG_READS.md#the-first-person)) |
| 31 | B00: ctyper with its authors' database on one person of Test 2 | Time, memory and the format of its output are known. Done: 27 minutes on 4 processors, 0.86 processor hours and 9.1 GB, so about $5 for 50 people ([data](../results/gene_benchmark/tool_costs.json)). For each gene copy it names the closest allele of its database and how that allele aligns to GRCh38. The bases of a change are not in the output, but the authors' published allele table has them ([details](FRONTIER_DUPLICATED_REGIONS_TOOLS.md#ctyper)). This run says nothing about how good ctyper is, because its database holds this person |
| 32 | B07: ten people of Test 2 with short reads, five panels, the three development regions (`region_genotypes.sh`) | The scoring program's own check passes in all three regions, the rule written before any read picks path-walk's version, and the cost of a person and of a region is known. Done: all 150 runs worked, and the other 34 regions should cost about $17 with 25 people or $31 with 50 ([details](FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md)). The scoring check failed at first. It passes since two repairs of the scoring route, both made before any score was read ([details](FRONTIER_DUPLICATED_REGIONS_SCORING.md)), and the rule picks `--exact` |
| 33 | B02: SMN from the new nanopore reads of eight more development people | A first error rate by the rules written beforehand. Done: 254 of 269 changes on the right gene, none on the wrong one ([result](FRONTIER_SMN_LONG_READS.md)) |
| 34 | B05: Locityper on three people of Test 2, with our own panel at the genes of the three development regions | Time, memory and what its answers look like as changes on GRCh38. Done: about $3 for 50 people. A second run confirmed two repairs of its loci ([details](FRONTIER_DUPLICATED_REGIONS_TOOLS.md)) |
| 35 | B04: Parascopy on ten people of Test 2 | Time and memory of each step, and whether a fit on so few people can be used. Done: about $16 for 50 people, and the fit cannot be used ([details](FRONTIER_DUPLICATED_REGIONS_TOOLS.md#parascopy)) |
| 36 | B02: SMN from the new nanopore reads of twelve people of the old pilot's panel, with the repaired steps | The limits written before their reads are opened hold, or no candidate is read. Done: all limits hold ([data](../results/gene_benchmark/smn_long_reads_check.json)) ([rules](FRONTIER_SMN_LONG_READS.md#twelve-people-the-repair-has-not-seen)) |
| 37 | B04: SDrecall on people of Test 2 | Time, memory and the format of its output are known. Its published program moves some reads to another chromosome, so the job repairs that first |
| 38 | B07: the rest of the regions that were drawn, checked with the 20 people of the panel | It is known for each region whether the panel can be built there. Done: 111 of 142 regions pass, 18, 34 and 59 in the three groups that need 15, 20 and 25 |
| 39 | B06: the gene table of the ten development people once more | A copy of a gene is also found when it differs by 3% or more. Done ([correction](FRONTIER_DUPLICATED_REGIONS_SCORING.md)) |
| 40 | B07: the steps of the main run on the three development regions and the ten people already used, as a rehearsal | Every step ends well and leaves what the next one needs. Done on 25 December |
| 41 | The main run: 60 random regions and six with a disease gene, 25 new people | Truth from the assemblies, final list of regions, panels, genotypes, then the check and the scores in one run ([order](FRONTIER_DUPLICATED_REGIONS_SCORING.md)). The panels ([data](../results/region_panels_main.json)) and genotypes ([data](../results/region_genotypes_main.json)) are done. The first scoring run stopped by the program's own safety check, before anybody opened a score, and all regions were scored again. Done on 26 December: the first step, no worse than HPRC's route, is not shown ([result](FRONTIER_DUPLICATED_REGIONS_RESULT.md)) |
| 42 | B04, B05: Locityper, ctyper and Parascopy on the same 25 people | Each tool's quality limit is set on development people first ([details](FRONTIER_DUPLICATED_REGIONS_TOOLS.md)). Locityper is [done](FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md): more changes on the right copy than path-walk with its quality limit, about as many as without it, and two to three times as many wrong findings. ctyper is [done](FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md#ctyper) with much the same answer: +4.6 points with path-walk's limit, no clear difference without it. Parascopy is being prepared on 60 other people |
| 43 | B02: SMN from the new nanopore reads of 32 new people | It starts only if job 36 keeps its limits, which it did. Done on 26 December: 1,230 of 1,233 changes on the right gene, none on the wrong one, 9 false calls ([result](FRONTIER_SMN_LONG_READS.md#result-in-32-new-people)) |
| 44 | Done, B07, 27 December: a fifth way to make the panel, `vg deconstruct -L 0.9` without vcfwave, in the three development regions with the ten people already used | [The answer is open](FRONTIER_DUPLICATED_REGIONS_CLUSTER.md#result). `-L 0.9` kept too little and was not genotyped. The same command without `-L` is 0.26 points of F1 behind `--exact` on average, but 1.09 behind in one region, where the limit was 1.0. No recommendation for or against it |
| 45 | Done, B02, 27 December: the SMN method on other pairs of genes that look alike, with the twelve people of job 36 | [Compared twice](FRONTIER_GENE_PAIRS.md#second-comparison-after-the-repair). *TNXB*, *PMS2*, *OTOA* and *IKBKG* were within the limits at once. *CYP2D6*, *CYP21A2*, *STRC* and *GBA1* are after a repair made on the same people, and at *GBA1* 8% of the claims on the disease gene are still wrong. Only new people can confirm it: job 52 |
| 46 | Done, B07 and B06, 27 December: set rare long deletions aside, so that they no longer join the small sites under them in path-walk's panel | [Better by the rules](FRONTIER_DUPLICATED_REGIONS_SITES.md#result) in ten people already used: +10.1 points of F1 on average in 21 regions picked for it, one region loses 7.6. HPRC's panel gains 3.6 from the same step. It is an option, off by default, and changes nothing in the main result |
| 47 | Done, B07, 27 December: count how many sites this project's own last step drops from each panel, because more than 20% of the haplotypes have no genotype there | [6.2% of the standard export's remaining changes](FRONTIER_DUPLICATED_REGIONS_PANELS.md#sites-that-the-last-step-drops), 2.5% in HPRC's route and none in path-walk's panel. What that means for the scores is open and is job 49 |
| 48 | Done, B07 and B06, 27 December: write a stretch that path-walk could not compare as missing and not as GRCh38 | An [option](FRONTIER_DUPLICATED_REGIONS_PANELS.md#sites-that-the-last-step-drops), `--missing-outside`, off by default. Only one region changes by more than a little, so there is no test with reads |
| 49 | Done, B06 and B07, 27 December: how much F1 does the 20% limit cost the standard export? | [Open](FRONTIER_DUPLICATED_REGIONS_MISSING.md#result). It gains 0.88 points on average without the limit (-0.05 to +1.81), all of it in five of 19 regions. Ten people already used. The limit stays, and the main result does not change |
| 50 | Done, B07 and B06, 27 December: remove small changes under a deletion that the same person is called to carry | [Not taken](FRONTIER_DUPLICATED_REGIONS_JOINED.md#result). It gives one region 5.9 points back and costs another 6.9, where the deletions themselves were called wrongly. The step of job 46 keeps its two files |
| 51 | B06, B07: a test of path-walk with the step of job 46 on people and regions that are not used yet | [Approved](FRONTIER_DUPLICATED_REGIONS_NEW_TEST.md) by the owner on 28 December: 75 regions and 25 people, about $24 to $36, HPRC's route with the same step included. The rules are fixed, the people are drawn, and their truth is being made. Their reads are opened after the panels are built |
| 52 | B02, B06: test seven of the gene pairs of job 45 once in the 32 people of the SMN study | [Rules](FRONTIER_GENE_PAIRS_NEW_PEOPLE.md) and program are merged. About $6.35. The owner approved it on 28 December. The people are read once and are used up for these genes afterwards |
| 53 | Done, B07 and B06, 27 December: choose the panel haplotypes for each person from their reads | [Not worth a run](FRONTIER_DUPLICATED_REGIONS_HAPLOTYPES.md), answered from saved genotypes. A choice can't bring back the 9% of true single-base changes that no panel haplotype has |
| 54 | Done, B07 and B06, 28 December: how many of these changes would a panel of 100 haplotypes hold? | [More](FRONTIER_DUPLICATED_REGIONS_LARGER_PANEL.md#result): the share that no haplotype has falls from 5.26% to 2.84%, enough by the rule to build such panels. That is a trial of its own on development people. It comes after job 51 and has no rules yet |
| 55 | B05, B06: is a change that ctyper and path-walk both report more reliable? | [Rules](FRONTIER_DUPLICATED_REGIONS_AGREEMENT.md) and program are merged. Nine development people in 21 regions used before, from saved answers, at most $2 |

#### Results of the first jobs

**Job 1, export audit.** Both panels were reproduced byte for byte. Counting each call once per haplotype that carries it, path-walk skips 3,957 of 232,699 calls (1.7%) when the panel is built; deconstruct skips none. Of the skipped calls, 2,842 (72%) overlap an earlier call only in shared padding bases, so the changes themselves do not overlap. The skips touch all 40 haplotypes, and 3,029 of them lie inside segmental duplications. Deconstruct instead loses 14,975 of 216,257 calls (6.9%) to missing genotypes. Files: [`audit_22q_pathwalk.json`](../results/gene_benchmark/audit_22q_pathwalk.json), [`audit_22q_deconstruct.json`](../results/gene_benchmark/audit_22q_deconstruct.json).

**Job 2, scoring calibration.** The job ran twice on ten people already used in the project. The rules written down beforehand give a cluster gap of 10 bp (it was 50), at most 6 changes per joint search (it was 10, then 8 after the first run) and a false-call gap of 10 bp (unchanged). [`FRONTIER_GENE_SCORING.md`](FRONTIER_GENE_SCORING.md) has the reasoning.

The job also simulates how many families a study needs. The first run drew the two arms' errors independently, although both arms use the same reads, so its family numbers are not used. The second run corrects this. It assumes a mean gain of 2.9 percentage points, half of what these ten people showed, and asks that 90% of simulated studies clear a margin of 1 point.

| Usable variants per person | Families needed | Studies with a clear answer at 60 families |
|---|---|---|
| about 2,000, as at 22q11.2 | 25 | 100% |
| 100 | 40 | 98% |
| 30 | more than 60 | 64% |
| 10 | more than 60 | 28% |
| 3 | more than 60 | 14% |
| 1 | more than 60 | 9% |

Sizes above 60 were not tried. The gain at SMN may differ from 22q11.2, so no minimum number of families is set yet.

**Job 3, roster screen.** The aggregate counts equal the kit's `roster_counts.json`. At most 144 people could supply assembled SMN and CYP2D6 variants, 1,039 SMN dosage, 98 a CYP2D6 diplotype and 15 separate SMN1 and SMN2 counts. Nobody is confirmed for any endpoint, because permission and specimen identity have not been reviewed. Counts: [`eligibility.json`](../results/gene_benchmark/eligibility.json).

**Job 4, anchor check.** Of those 144 people, 52 to 59 have both SMN haplotypes on a contig that reaches sequence outside the duplicated block, depending on how much outside sequence is required. For CYP2D6 it is 97 to 132. In 28 to 32 people, HiFi and ONT reads can also both be judged over at least 90% of the SMN copies. These are upper limits; files missing for ten people could raise them slightly. Details: [`FRONTIER_GENE_REFERENCE.md`](FRONTIER_GENE_REFERENCE.md).

**Job 5, SMNCopyNumberCaller.** The caller's 37 tests passed, and all 19 fields of its published example (one public 1000 Genomes sample) were reproduced. The caller took 13 seconds and the whole job 201, mostly the 18.1 GB download, so more CPUs would save little on further genomes.

**Job 6, Cyrius.** Its 22 tests passed. On the same sample it ran in 33 seconds of wall time (95 CPU seconds, 0.6 GB), its output had every expected field, and a second run was identical.

Jobs 5 and 6 check the installation and say nothing about accuracy.

**Job 9, usable SMN variants per person.** Of 78 people already used in the project, 38 had both SMN haplotypes anchored. They carry a median of 36.5 usable variants in SMN1 and SMN2 together (quartiles 24 and 45.75, from 0 to 59). In 23 people there are at least 30, and in nobody 100. Counts: [`smn_variant_count.json`](../results/gene_benchmark/smn_variant_count.json), made with [`variant_count.py`](../../pipeline/benchmark/frontier/gene_benchmark/variant_count.py).

An earlier count the same day is not used. Its naming rule left 51 of 91 SMN copies without a gene name, because it relied on the sequence upstream of the gene, which does not separate SMN1 from SMN2. B02 wrote the corrected rule down before counting again.

**Job 7, matched arms on 22q11.2.** All four arms ran on a rebuilt 22q11.2 development graph. Of 3.13 million segments, the export misrepresents the assembly in 2,227 for A, 2,634 for B, 194 for C and 386 for the exploratory arm D; a further 4,914, 32, 3,175 and 32 could not be resolved. This checks each export against the assemblies it was made from, so it measures faithful writing and not accuracy, and C's low count is no evidence that C is accurate. When the graph was built a second time, 93.0% of A's calls and 88.3% of B's were found in both builds (89.1% and 82.2% inside segmental duplications). These shares are not the rerun noise of the scoring rules and fill in no margin. Details: [`FRONTIER_GENE_ARMS.md`](FRONTIER_GENE_ARMS.md).

**Job 10, study size with the counted variants.** At most 59 candidates have both SMN haplotypes anchored. With 50 to 59 families, the study would show a true gain of 4 points with 90% power, or 5 points when bases that only match the other gene are left out. At the assumed gain of 2.9 points the power is 50% to 62%, so no family number is set. The number of variants per person is real SMN data, but the gain and the way the arms disagree still come from 22q11.2. The figures are optimistic, mainly because variants on one haplotype tend to be found or missed together and some candidates will drop out. Details: [`FRONTIER_GENE_SCORING.md`](FRONTIER_GENE_SCORING.md).

Khoa decided on 2026-12-23, 18:11 UTC, to keep the SMN question on these terms and to run the pilot first.

**Job 11, the same for CYP2D6.** 74 of the 78 people had both haplotypes anchored. They carry a median of 12 usable variants on CYP2D6 (at most 26, and none in eight people) and 43 on CYP2D6 and CYP2D7 together (at most 67). With 97 to 132 families, the smallest gain the study would show with 90% power is 6 points for CYP2D6 alone, 3 to 4 with CYP2D7, and 4 to 5 when bases that only match the other gene are left out. As at SMN, the gain and the way the arms disagree come from 22q11.2, and the figures are optimistic. The repeated SMN count equals job 9 apart from one corrected flag. Counts: [`cyp2d6_variant_count.json`](../results/gene_benchmark/cyp2d6_variant_count.json). Details: [`FRONTIER_GENE_SCORING.md`](FRONTIER_GENE_SCORING.md).

**Job 12, the pilot.** It takes 28 people the project has already used, from 28 families: 20 in the graph panel, four to set the readout's thresholds and four to test. None is a candidate for the final evaluation or a known relative of one. The first part is expected to take 3 to 6 hours and cost $2 to $4, and Google deletes the machine after 10 hours at the latest. That is far below the $21 estimated above, which counted a separate set of jobs for each donor and a week of disk. The pilot can show cost, failures and a first gain at each locus. It cannot support a claim about accuracy, because its reference comes from the same kind of assemblies as the panel.

The pilot stopped twice at the first step, at 19:14 and 19:56 UTC, because not all 40 SMN haplotypes could be cut out of their assemblies. In seven of them large parts of the SMN block are inverted, and in two others the aligner lost one end. The assemblies themselves are complete. The step now places each haplotype by the two outer ends of the interval only. A separate short run at 20:12 UTC cut all 40 haplotypes at both loci within 100 bp of the expected place, so nobody had to be left out.

The tests that followed showed a fault in path-walk (arms B and D). When the larger part of a haplotype is inverted, path-walk turns the whole haplotype round, does not compare what lies outside the inversion, and writes it as GRCh38. Only its coverage file shows this. The copy readout uses that file and treats such stretches as unknown. Whoever uses the VCF alone is misled. This was seen on invented sequence. The pilot counts how often it happens at SMN. At 22q11.2 (jobs 14 to 16) path-walk left out 3.8% of the sequence, and that does not explain its gain in Test 2. Details: [`FRONTIER_GENE_ARMS.md`](FRONTIER_GENE_ARMS.md).

The first SMN graph took 46 minutes. Its exports show that the two graph methods lose different things at SMN. In the graph, SMN1 and SMN2 share nearly all their nodes. The deconstruct export (arm A) gives two gene copies to all nine haplotypes that have one, and most of its copies contain wrong bases. The path-walk export (arm B) gets the copies it reports almost right, but it leaves out an inverted copy in seven of 40 haplotypes. The two effects work in opposite directions. The SMN test people were therefore not read until job 20 had explained it. At CYP2D6 neither arm leaves a gene copy open, on either build.

The reference for the pilot people is ready. As a check on it, B02 counted the gene copies a second time from short reads. The counts match the assemblies in 37 of 37 people at SMN and 69 of 73 at CYP2D6. The arms read the same short reads, so this is no independent evidence. Counts: [`person_reference.json`](../results/gene_benchmark/person_reference.json).

**Job 13, CYP2D6 in the four test people.** Every check written beforehand passed. A+ made 166 claims that could be judged and B+ 167, and none was wrong. B+ placed one more variant on the correct copy than A+, out of 185 (0.6 points). Four people cannot show a gain, and this difference is below the smallest margin proposed (1 point). C+ first looked 2.2 points better than B+, because the scorer gave no credit for one stretch that can be written in several equal ways. That was repaired for every arm after the result had been seen. Scored again, B+ and C+ are equal, and B+ minus A+ stays the same. The result by the original rules stays the pilot's result; [the gate](FRONTIER_GENE_PILOT_GATE.md#result-at-cyp2d6) shows both.

**Jobs 20 and 24, the missing SMN copies in arm A.** The raw deconstruct output has the deletion in all nine haplotypes that lack a copy. It is part of one large site that holds both genes, and this project's own 10 kb filter removes that site. The side version of A that keeps it loses 2 of 71 real copies on each build, so it passes the 5% check.

**Jobs 23 and 25, SMN.** The readout places a variant on a gene with short pieces of sequence that at least 90% of that gene's copies have and none of the other gene's. For SMN there are none, at 31, 51 or 71 bases, in the 71 assembled copies of the panel. B02 found the same in 183 named copies, partly from the same people ([counts](FRONTIER_GENE_REFERENCE.md#which-short-words-tell-smn1-from-smn2)). Allowing the marker on 5% of the other gene's copies does not help. Naming the copies by the exon 7 base c.840 does give markers, but they reach only about a tenth of each gene. Exchange between the two genes has mixed their sequence too much. So the primary question, SMN variants on the correct gene copy, has no answer with short reads and this readout. No SMN read has been scored, and the SMN reference of the test people is still sealed.

**Job 22, practice for the reviewers.** Both Opus agents gave 24 exact answers out of 24 on real HG002 reads ([`reviewer_practice.json`](../results/gene_benchmark/reviewer_practice.json)). They passed, but cases near the limits were left out, so this does not measure how they do on doubtful evidence.

## Synthetic integration (B08)

On 2026-12-23 the branches of PRs 21 to 26 were merged in a local test branch, without conflicts. The first round, at 11:23 UTC, found the problems below. The second, at 13:35 UTC with the fixes in, gave 584 passed and 2 skipped (samtools), and 586 passed after the last readout fix. In both, `tests/test_gene_integration.py` took invented donors through the eligibility tables, the arms, the copy readout, two specialist parsers, the scorer and the independent checker. Arm A needs Docker, so arm C's records stood in for it. This shows that the modules fit together and says nothing about accuracy.

| Finding | Owner | State |
|---|---|---|
| Nothing assembled the scorer's input, and specialist rows for other endpoints stopped a run | B08 | `bundle.py` added; it counts every row it leaves out |
| Endpoints have different eligible donors, but the scorer expects one donor set | B08 | One bundle per endpoint, checked |
| A 60-base replacement is a small variant to the readout and an SV to the matcher, which stops the whole run | B07 | Fixed in PR 23 (`f1aedb4`): the longer allele decides |
| A donor with four extra bases in a run of A is also called as carrying the panel's two-base form | B07 | Fixed in PR 23 (`f1aedb4`): only k-mers that span the whole repeat count, otherwise no call |
| A donor missing one base of a run of A is also called as carrying a panel deletion that starts just before that run | B07 | Fixed in PR 23 (`f65f09f`): a k-mer needs three bases beyond the variant on each side. With k = 31 a repeat can then be at most 25 bases long after the change |
| The Cyrius parser always wrote replicate 0 | B05 | Fixed in PR 26 (`fd1cda4`) |

In 400 random invented donors, weighted towards repeats, no run stopped. The matcher counted 684 of 944 planted changes on the correct copy, 107 without a copy and 150 with no record. The readout only reports changes the panel has. There were 4 false calls at first, 2 after `f1aedb4` and none after `f65f09f`. B07 chose the three bases while looking at these donors, then ran two other random sets: false calls went from 1 and 2 to 0, and each set lost two correct calls. A donor allele that the panel lacks can still be taken for a panel allele it matches over those bases.

All six pull requests were merged to `main` on 2026-12-23, in the order 24, 21, 22, 23, 25, 26. The merged tree gave 586 passed and 2 skipped.

## Protocol skeleton

| Item | State | Decided by |
|---|---|---|
| Primary question: correctly assigned recovery of paralog-resolved SMN small variants, B+ minus A+, mean of within-donor differences | On hold: short reads cannot name the gene | Khoa |
| Eligible donors, family groups, partitions | Open | B01 |
| Reference evidence and callable masks | [Rules drafted](FRONTIER_GENE_REFERENCE.md), thresholds open, no label opened | B02 |
| Matching and scoring rules | [Drafted](FRONTIER_GENE_SCORING.md); calibration has run on 22q11.2 data, adoption is open | B06 |
| Copy-evidence rule and its threshold | CYP2D6: 51-base words and at least 3 molecules, [chosen before the test people were read](FRONTIER_GENE_PILOT_GATE.md). SMN: none possible | B07 and B06, on development data only |
| Specialist versions, licences and required inputs | In progress | B04, B05 |
| How the pilot is judged | [Written before its first call](FRONTIER_GENE_PILOT_GATE.md); cutoffs not approved | B09 |
| Benefit margin, harm limits, minimum families | Open, with a proposed rule for each in the [decision table](FRONTIER_GENE_DECISIONS.csv); blank margins keep a claim exploratory | B09 |
| Registration, access check and approved budget | [Draft with the open items](FRONTIER_GENE_REGISTRATION.md); nothing is registered or approved | B10 |

Gate G0 (ready to develop) is on hold. The baseline, scope, synthetic checks and pilot budget are done. The pilot has a result at CYP2D6. At SMN it showed that the primary question cannot be answered with short reads as it is written. On 2026-12-24 Khoa chose to keep the question and use long reads. A design and a cost estimate come first.

## Changes to the plan

On 2026-12-23 Khoa asked for improvements to be added to the plan directly. Each entry names the task that proposed it.

| Date | Task | Change | Reason |
|---|---|---|---|
| 2026-12-23 | B00 | Allow only Kaggle, Google Cloud and synthetic local runs as backends | Khoa's compute rule; the plan had allowed the GitHub workflow |
| 2026-12-23 | B00 | Require a callable mask for every negative reference label | Five of the 12 earlier marker checks had noncallable truth and a path-walk output of `ref` |
| 2026-12-23 | B00 | Hold back 20% of any cost ceiling for verification and reruns | Leaves money to check a result after the main runs; the idea comes from Khoa's Life-Science-Research-Skill repository, with no code copied |
| 2026-12-23 | B00 | Correct the archive status: 26 result files from Test 2 were still available | The plan reported only that the read shards and index inputs were gone |
| 2026-12-23 | B03 | Take reconstruction segments from the assembly and GRCh38, never from an arm's calls | A variant that every arm misses would otherwise never appear in the table |
| 2026-12-23 | B03 | Write out the interval over which path-walk compared each haplotype | Path-walk writes 0 for a haplotype it never compared, so an unknown site reads as reference |
| 2026-12-23 | B03 | Check donor exclusion on the graph's input sequences and paths as well as the VCF columns | Dropping a column leaves the person in the graph |
| 2026-12-23 | B03 | Make arm D the path-walk export with two faults repaired (`--exact`, PR 23) | Path-walk can write one change as two records at one base, of which the panel converter drops the second, and can left-align an indel past the haplotype's own SNV. Shown on synthetic cases only; the real frequency is unknown |
| 2026-12-23 | B07 | Report D against B next to B against C | B against C mixes the effect of using the graph with the effect of how B writes its records; D against B isolates the second |
| 2026-12-23 | B07 | Check a k-mer against a genome-wide count before using it as evidence for a gene copy | A k-mer that is unique within the locus can still occur elsewhere in the genome |
| 2026-12-23 | B01 | Record eligibility per endpoint, and leave the partition empty until the split is drawn | A person can be eligible for dosage and not for variant assignment |
| 2026-12-23 | B01 | Use keyed digests (HMAC) for sample lists and pseudonyms | Public sample IDs can be enumerated, so a plain hash can be reversed by trying them all |
| 2026-12-23 | B01 | Count each eligibility stage as confirmed and as possible | An ID match leaves specimen, coverage and kinship unknown |
| 2026-12-23 | B01 | Take the MLPA workbook from the PMC open-data copy | B01 reports the same hash as the kit's pinned file, without depending on the journal site |
| 2026-12-23 | B04 | Keep quality flags and alternative calls next to the normalized value | A call made on poor data or with several candidates stays visible |
| 2026-12-23 | B01 | Pin the 1000 Genomes pedigree as an eighth source | The kit's screen removes exact IDs only and would keep a relative of someone already used |
| 2026-12-23 | B04 | Pin SMNCopyNumberCaller at v1.1.2 (commit `7fc5ca5a`) and clone it at run time | B04 reports Apache-2.0 at that tag, PolyForm Strict on later commits, and the same Python code |
| 2026-12-23 | B04 | Make no independent accuracy claim for SMNCopyNumberCaller on 1000 Genomes samples | B04 reports that its sites were chosen on them and that its 2020 paper already compares it with MLPA on 1,109 of them |
| 2026-12-23 | B04 | Flag the caller's cap, where the exon 7-8 count is lowered to the exon 1-6 count | The cap can hide a real disagreement in depth |
| 2026-12-23 | B04 | Name the caller's third count "partial" | It is a subtraction of two depth counts and does not show which gene lost the exons |
| 2026-12-23 | B04 | Leave Paraphase out and remove its arm name; the SMN comparison has no long-read caller | Khoa did not accept its licence terms. The schema version stays at 1, because no table had been written and no module used the name |
| 2026-12-23 | B05 | Count CYP2D6 copies at the four positions that TaqMan assays measure (5' UTR, intron 2, intron 6, exon 9) | Callers, graphs and assays can then be compared directly |
| 2026-12-23 | B05 | Add a level of diplotype agreement that ignores how the copies are arranged | B05 reports that the Cyrius paper scores this way, so only this level compares with its published figures |
| 2026-12-23 | B05 | Report PharmVar alleles *140 and above as a separate stratum | B05 reports that Cyrius cannot return them |
| 2026-12-23 | B05 | Pin Cyrius at v1.1.1 (commit `7c060db8`) and make no independent accuracy claim for it on GeT-RM samples | B05 reports Apache-2.0 at that tag, PolyForm Strict on master, and that these samples were used to develop it |
| 2026-12-23 | B05 | Mark diplotypes with more than two copies as partial | The callers do not observe homolog assignment or tandem order |
| 2026-12-23 | B05 | Run Cyrius as the only CYP2D6 caller for now; hold Aldy and defer Stargazer | Khoa chose Cyrius only on 2026-12-23 and has not accepted Aldy's licence. Stargazer's licence could not be read, because its site is outside the allowed network |
| 2026-12-23 | B06 | Record how many copies carry a variant, and on which haplotypes | Without dose, a homozygous variant can be counted as two events |
| 2026-12-23 | B06 | Add one execution row per planned cell | A method that found nothing looked the same as a missing job |
| 2026-12-23 | B06 | Give detection credit and no copy credit when a method reports a change on both paralogs and only one carries it | Calling everything on both copies would otherwise score full copy-correct recovery |
| 2026-12-23 | B06 | When every donor shows the same difference, let the interval allow for families not yet seen | Resampling identical values gives an interval of width zero, which would pass a harm limit without real evidence |
| 2026-12-23 | B06 | Recheck each score report with a separate program | One bug cannot hide in both |
| 2026-12-23 | B06 | Never count a CYP2D6 diplotype as exact when the tool did not fully resolve it, even if it printed a value | B05 reports that with more than two copies the tools choose the arrangement by convention. Agreement on copies alone is shown beside the exact result |
| 2026-12-23 | B02 | Name an SMN copy from an assembled contig that crosses the whole duplicated block, never from one long read | B02 reports that in GRCh38 both genes lie in one 1.48 Mb block, so most reads cannot reach unique sequence |
| 2026-12-23 | B02 | State whether each `smn.gene_cn` reference counts SMN1 by marker or by location, and never score one against the other | Conversion can move the marker bases. The reference row says so in `uncertainty`, and `bundle.py` refuses a mix |
| 2026-12-23 | B02 | Let one unread copy close a position for negatives, and an unnamed copy close the locus for that donor | The change could sit on that copy |
| 2026-12-23 | B02 | Consider the HGSVC assemblies as a further reference source | B02 reports 101 haplotypes with SMN resolved (doi:10.1038/s41586-025-09140-6). They are not screened, and 31 of the people were already used by Parascopy and SMNCopyNumberCaller |
| 2026-12-23 | B08 | Score each endpoint in its own bundle, built by `bundle.py` | Eligible donors differ by endpoint, and rows left out must be counted |
| 2026-12-23 | B06 | Choose the open scoring rules from real development data, by selection rules written down first | Khoa asked for this on 2026-12-23, and it keeps the choice from following the result |
| 2026-12-23 | B06 | Take the benefit and harm margins from rerun noise: A+ and B+ on the same development donors with a second graph build | A gain smaller than the pipeline's own variation is not a gain |
| 2026-12-23 | B06 | Print the lenient copy rule beside the strict one | Readers can see how much the strict rule matters |
| 2026-12-23 | B06 | Set harm limits from the mean rerun noise, with a ceiling; above the ceiling they stay open | A noisy pipeline would otherwise earn a looser safety limit |
| 2026-12-23 | B07 | Choose k on development data together with the repeat lengths at each locus | A repeat longer than k cannot be called, so k decides which variants can be measured |
| 2026-12-23 | B02 | Count a position as checked only inside Flagger's published mappable regions | Outside them a missing flag means the position was never judged, which is likely in the duplicated SMN block |
| 2026-12-23 | Khoa | Merge a pull request once its work is checked and confirmed | Khoa's rule of 2026-12-23. The lead merges in order: 24, 21, 22 (squashed), 23, 25, 26. Merging code approves no scoring rule, label or result |
| 2026-12-23 | B00 | Count the usable SMN variants per donor before building any pilot graph | SMN1 and SMN2 are small, and too few variants per donor would leave the primary question unanswered however many graphs are built |
| 2026-12-23 | B06 | Simulate the number of families from the events on which the two arms really disagree | Independent errors understate power for two methods run on the same reads |
| 2026-12-23 | B06 | Search at most 6 changes together per cluster instead of 8, and apply a selection rule again when one setting changes another's answer | The limit depends on the cluster gap, and that gap had moved from 50 to 10 bp |
| 2026-12-23 | B02 | Name an SMN copy from the 10 kb downstream of the gene; its place on the chromosome and its exon 7 base only raise flags | In 184 copies from people already used, the upstream flank does not separate the genes, while the downstream flank decides 183 and agrees with the exon 7 base in 172 of 180 |
| 2026-12-23 | Khoa | Two Opus agents review the reference evidence instead of two qualified people | Khoa's decision. Results must be labelled AI-reviewed, and two agents of one model can share a mistake. Both must pass on real control reads before any real packet |
| 2026-12-23 | B06 | Simulate the study size with the counted variants per person, and report the smallest gain that 50 and 59 families can show | One average hides the people with few or no usable variants |
| 2026-12-23 | B07 | Keep the rebuilt 22q11.2 graph and its exports in private storage | The original graph was never saved, and a rebuild takes 6.1 CPU hours |
| 2026-12-23 | B02 | Name a CYP2D6 copy from the gene of origin of both its ends, and count no small variants on a hybrid | The flanks separate the two genes here, unlike at SMN. A hybrid's differences follow from its structure. The limits were set before any CYP2D6 variant was counted |
| 2026-12-23 | B02 | Choose the pilot people by a rule written down first, without looking at their number of variants | Each locus then gets two routine and two difficult test people, and the choice cannot favour an arm |
| 2026-12-23 | B07 | When part of a panel copy is unknown, treat only that stretch as unknown | One missing genotype used to drop the whole 28 kb copy, which would have handicapped arm A |
| 2026-12-23 | B07, B06 | Choose the readout rule from the four thresholds people by written steps: at most 5% errors on average over A+, B+ and C+, then the highest recovery | Equal weight for the three arms keeps the rule from favouring one. Arm D is left out |
| 2026-12-23 | B06 | Print the pilot's rerun noise as provisional and set no limit from it | With five families, the intervals held the true value in only 81 to 83% of simulated studies |
| 2026-12-23 | B02 | Keep the test people's reference apart until the calls for them are finished and checksummed | Nobody can then adjust the calls to the answers |
| 2026-12-23 | Khoa | Keep the SMN question although it can only show gains of about 4 to 5 points, and run the pilot first | Khoa's decision of 2026-12-23, 18:11 UTC |
| 2026-12-23 | B02, B07 | Keep pilot people whose SMN block is inverted, and place each haplotype by the two outer ends of the interval | The first rule would have left out five people, three of them difficult at SMN, and made the panel easier than real people are. Changed before any graph existed |
| 2026-12-23 | B07 | Compare an export with its assemblies on both strands, and count apart what the main strand leaves out | The check looked at one strand only and would have hidden that path-walk writes uncompared stretches as GRCh38 |
| 2026-12-23 | B06 | Count a readout error only where the person's mask is open | Where it is closed, right claims can be confirmed but wrong ones cannot, so errors would look too rare. Changed before any pilot call existed |
| 2026-12-23 | B00 | Test the pilot's input step alone on a small machine before the long run | Two starts stopped at that step. The separate test took five minutes |
| 2026-12-23 | B09 | Write down how the pilot will be judged before any of its calls exist. No check rests on the size of the gain | Four people cannot show a gain, but they can show that a comparison does not work |
| 2026-12-23 | B02 | Look for the total copy number of the final people in read sets that neither the assembly nor the arms use | The rules demand it, and lab measurements cover too few of the candidates |
| 2026-12-23 | B09, B07 | Stop a locus when the two graph arms leave different shares of the gene copies open, until the cause is written down | A gap larger than the gain under study could produce that gain. The limit of 5 points was fixed before the SMN shares were known |
| 2026-12-23 | B06, B07 | Read path-walk also against a side version of arm A that keeps deletions of whole genes | The project's own 10 kb filter may be why arm A never shows a missing gene. Added after the SMN shares were known, before any call was read |
| 2026-12-23 | B07, B02 | Name an SMN panel copy by the reference's rule and no longer by its GRCh38 window | The two disagreed on 24 of 64 named copies in arm B, so right calls would have been scored as a wrong copy. Changed before any SMN read was scored |
| 2026-12-23 | B06 | Accept unphased records when all of an arm's records in a cluster together spell what the reference spells there | One haplotype written in two equal ways got different scores. Changed after the CYP2D6 result was seen, for every arm; both results are reported |
| 2026-12-24 | B00, B06, B07 | Score no SMN reads and keep the SMN reference sealed until Khoa has chosen how SMN goes on | Neither gene has a marker, so by the rule fixed before the count the readout can place nothing |
| 2026-12-24 | Khoa | Keep the SMN question and answer it with long reads | Khoa's decision of 00:46 UTC, after the marker counts. Short reads cannot name the gene |
| 2026-12-24 | B00, B02 | Use only long reads that did not help build the reference assemblies for any threshold or result | Otherwise an error in the assembly would count as a correct call. The first count found such reads for at most 24 SMN candidates; with HPRC's newer nanopore runs it is 33 of 55 ([data](FRONTIER_GENE_LONG_READS_DATA.md)) |
| 2026-12-24 | B06 | Pass five checks on paper before a long read is opened, among them how large a gain is possible at all | At SMN the short-read pilot was stopped by a property of the genes that could have been counted first |
| 2026-12-24 | B06, B07 | Do not compare B+ with A+ at SMN on long reads without a new decision by Khoa | A long molecule names its gene without a graph, so the two arms would differ by far less than any possible study could show |
| 2026-12-24 | B00 | Count which duplicated regions short reads can read at all before proposing a study there | At SMN this was found only after the graphs were built. The count needs no person's data and a few cents |
| 2026-12-24 | Khoa | Test path-walk in several duplicated regions with short reads, and also describe what long reads alone find at SMN | Khoa's decision of 01:12 UTC, after the long-read count |
| 2026-12-26 | Khoa | "As a rule, continuously run, improve, research as a loop" | Work goes on between the main runs. Improvements are chosen and tuned on people already used, never on the results of the final people |
| 2026-12-26 | B00 | Try `vg deconstruct -L 0.9` as a panel (job 44) | A [paper of 18 December 2026](https://doi.org/10.1186/s12864-026-13702-x) keeps carrier sets about as well this way as by counting paths, according to its authors' code repository ([notes](FRONTIER_LITERATURE.md); the full text was not read). If it also genotypes as well, users need only one standard command |
| 2026-12-26 | B00 | Take the SMN method to other pairs of genes (job 45) | Reading the files is most of the cost, so one pass can serve many genes. Which genes it can serve is not known yet |
| 2026-12-26 | B06, B07 | Cut path-walk's large sites into smaller ones (job 46) | In the main test the panels differ most where one of them has very large sites. The lead was found after the result, so it is tried on the ten development people, and a claim needs new regions and new people |
