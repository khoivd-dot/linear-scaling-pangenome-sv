# Frontier realistic held-out test: pre-registration and results

Fixed on 2026-11-30, before any run of this test, after Khoa chose the realistic test on the decision card. It answers the advisor review (`FRONTIER_HELDOUT_REVIEW.md`): region-only reads, a chr22-only PanGenie index, truvari scoring, and n = 3 development samples.

## Design

- **Graph:** one monolithic PGGB build of 22q11.2 (chr22:18.6-21.5 Mb, `-p 98 -s 10000 -k 47`, the pinned image) from release 2 samples that are not held out. The held-out people never enter the graph.
- **Held-out people:** about 10 HPRC release 2 samples that were not used to develop path-walk (not HG00673 or HG00733), each with 1000 Genomes 30x Illumina reads and HPRC winnowmap GRCh38 assembly alignments, plus HG002 (GIAB 60x HiSeq BAM, subsampled to 30x).
- **Panels:** the same two as before, from the one graph: vg deconstruct (`vcfbub -l 0 -a 10000`, vcfwave) and path-walk, merged into bubbles by `frontier/heldout.py` with `max_missing = 1`.
- **Reads:** the whole sample, not a region. Every read the sequencer produced goes into PanGenie (or every read that shares a k-mer with the panel or its flanks, if whole-genome counting does not fit a 6-hour job; the choice is recorded per run).
- **Index:** PanGenie is told about k-mers elsewhere in the genome: full GRCh38 as the reference if it fits in 16 GB, otherwise chr22 plus every UCSC genomicSuperDups partner interval of 22q11.2. Which one ran is recorded.
- **Scoring:** rtg vcfeval in genotype-match mode (the default, not `--squash-ploidy`) against each person's diploid truth, inside the truth's callable regions, split by the GIAB v3.3 segdups stratification. truvari numbers are reported alongside but are not the primary metric.

## Primary metric

Per person, the paired difference in in-SD genotype-aware F1 (vcfeval, path-walk minus deconstruct).

## Kill criteria (any one drops the claim that path-walk panels genotype SDs better)

1. The median paired in-SD gain across held-out people is below 0.01.
2. The 95% bootstrap interval of the mean gain (10,000 resamples of people) includes 0.
3. The HG002 gain against GIAB Q100 v5.0q is 0.005 or less.

## Transfer check

If either panel's in-SD recall on whole-genome reads is more than 0.05 below its region-only value for the same person, the earlier region-only numbers do not carry over, and every one of them is labelled "region reads only" wherever it is quoted.

## What is not changed after seeing results

The samples, the region, the PGGB settings, the panels, the scorer and the three criteria above. Any later change is listed in a "Deviations" section with its reason.

## Deviations

Choices the design left open, fixed on 2026-11-30 before any realistic run:

- **Held-out people** (`pipeline/benchmark/tier4/haps_realistic.tsv`): two per 1000 Genomes superpopulation, drawn by a seeded rule (candidates sorted by name, `random.Random(42)` shuffle, first two with the CRAM and both winnowmap BAMs online): NA18906, HG02984 (AFR), HG01109, HG00738 (AMR), HG02135, HG02178 (EAS), HG00350, HG00320 (EUR), NA20870, HG03654 (SAS), plus HG002. Family relations to panel members were not checked (the 1000 Genomes pedigree file could not be fetched from this container).
- **Graph panel:** all 20 samples of `tier4/haps_heldout.tsv` (40 haplotypes), HG00673 included; it is not held out here.
- **"Held-out people" in criteria 1 and 2** means all 11, HG002 included. The median and interval without HG002 are reported as a sensitivity check only.
- **Calls scored by vcfeval:** the per-call diploid records that `heldout.py primitives` makes from PanGenie's bubble genotypes (the same records truvari scores), with `--vcf-score-field QUAL` (all 60, so no threshold) and the truth's callable BED as `--evaluation-regions`. TP/FP/FN are split SD vs other by record position, as in `heldout.py score`.
- **Transfer check metric:** in-SD truvari recall, because the region-only numbers (run 46403695658, `frontier_heldout_reploo3c.json`) are truvari; only HG002 was in that run.
- **Index reference:** "full GRCh38" is the primary assembly from the NYGC analysis set (no alts, decoys or HLA; chr22 replaced by the Ensembl chr22 the panels use), because alt contigs of 22q11.2 would mark the region's own k-mers as repeated.

Change of read handling after the pre-registration (2026-12-01, before any genotype result):

- **Reads are recruited, in 8 shards per person.** Reason: one full stream of a 30x CRAM into PanGenie exceeded the 6-hour GitHub job limit (run 46490508124). Each person's CRAM or BAM is split into 8 sets of whole contigs from its header, '*' (reads with no position) included, so every primary read (no secondary, supplementary, duplicate or QC-fail records) is streamed exactly once. BBDuk (k = 31, exact matches) keeps a read if it shares a 31-mer with chr22:18.5-21.6 Mb (the region with 100 kb flanks) or with a panel allele plus 30 bp each side. A merge job concatenates the 8 shards and runs PanGenie once per panel.
- **Repeat filter:** a candidate k-mer is dropped from the recruiting set if jellyfish counts it more than 10 times in GRCh38 (the index's primary assembly) outside the flanked region and the 60 SD-partner intervals. Without the filter, Alu and L1 k-mers would recruit a large share of the genome. A read carrying a filtered k-mer is still recruited if any other 31-mer in it matches, so only reads with nothing but repeat k-mers in the region are lost. PanGenie's counts of those k-mers can therefore be lower than with all reads. The filter applies to both panels equally.

- **Correction of the scoring code, 24 December 2026.** `realistic.read_haploid` kept one truth record where a haplotype has two at the same position with the same REF (a changed base with an insertion right behind it). It now keeps both. Counted in the saved truth files, no in-SD record of the 11 people was lost this way (0 of 24,871), so the numbers below stand and nothing was rescored.

### Runs
- **Toy index check (ho-pangenie step, run 46489485750):** with a second chromosome copying 600 bp of reference around one toy bubble, PanGenie-index drops that bubble's unique k-mers from 32 to 16 (the other bubble stays at 32). PanGenie does flag k-mers found on other reference chromosomes, so the index reference matters.
- **Runs 46489485750 (reads `all`) and 46489489930 (`recruit`), smoke tests on HG00350 with the panels of run 46403695658:** full GRCh38 does not fit: PanGenie-index stops after about 40 s with a jellyfish allocation error (the hash for about 2.5 billion distinct 31-mers needs about 17 GB; the runner has 16 GB). The fallback index (chr22 + 60 genomicSuperDups partner intervals, 605,573 bp) built in under 30 s, peak 3.3 GB. Both runs then failed writing `index_<panel>.json` (a quote in the error text); fixed, cancelled, the empty smoke summary it committed is overwritten by the next smoke.
- **Runs 46490508124 (`all`) and 46490522449 (`recruit`), smoke tests on HG00350 again:** both indexes built on the fallback reference. The `recruit` job lost its runner after about an hour of streaming (no log kept). The script wrote BBDuk's `out=` (reads that do *not* match) instead of `outm=`, so it was writing nearly every read to disk; fixed in the sharded version below. The `all` smoke hit the 6-hour job limit while still streaming (cancelled at 01:00 UTC; it logged no progress).
- **Run 46495187304 (full, `all`):** PGGB build of the 20-sample panel succeeded (its `ho-panels` are reused below); `index pathwalk` failed on a truncated genomicSuperDups download (now retried and checked with `gzip -t`). Its empty summary `frontier_realistic_rep1.json` is overwritten by the next full run.
- **Run 46520148945 (full, `all`, panels from run 46495187304):** cancelled before the 6-hour limit after the smoke above timed out.
- **Sharded runs:** see below.
- **Run 46552654794 (sharded smoke, HG00350):** the k-mer job kept 13.5 million candidate k-mer positions minus 1.5 million (198,422 distinct k-mers seen more than 10 times elsewhere). Shards streamed 123-143 million reads each in 5-8 minutes. Two of eight shards failed when S3 broke a remote CRAM read mid-stream.
- **Runs 46555781943, 46558364853:** S3 stream failures again (one shard failed twice at the same place), and once UCSC returned an HTML page instead of genomicSuperDups. Fixes: each shard is cut into batches (one per contig of 10 Mb or more, `*` alone, the small contigs together), each batch is written to a local BAM and retried on its own; the 60 partner intervals are now vendored in `tier4/r22_sd_partners.bed`.
- **Run 46562853280 (sharded smoke, HG00350, end to end):** passed. Shards took 9-24 minutes, merge and scoring 8 minutes. A summary key collision dropped the per-person read counts from `frontier_realistic_repsmoke-shard.json` (fixed). For this one person both panels score far below the region-only runs: outside SDs, truvari recall is 0.67 (the region-only runs gave 0.93-0.94 for other people) and genotype concordance is 0.78. In-SD vcfeval F1 is 0.624 (deconstruct) and 0.661 (path-walk). This looks like the threat the review predicted: reads from elsewhere in the genome inflate counts of k-mers that the chr22 + partners index treats as unique. It is reported, not corrected; the design is unchanged.
- **Run 46567820616 (full, sharded, all 11 people, panels from run 46495187304), 2026-12-01:** 4 people scored (HG002, HG00350, HG01109, HG03654). For each of the other 7, one shard failed every retry while streaming its CRAM from S3 (`samtools view: retrieval of region #0 failed`), so their genotyping jobs did not run. Summary `frontier_runs/frontier_realistic_rep1.json`.
- **Run 48653057192 (the 7 missing people, same panels), 2026-12-10:** streamed again with the local-CRAM-copy fallback added after the first run (commit cc15215). The recruiting k-mers (13,542,972 candidates, 1,497,057 dropped) and both panels (31,434 and 29,723 records) are identical to run 46567820616. On the first attempt one runner could not install samtools (apt reached only packages.microsoft.com), which failed the path-walk index and one NA18906 shard; the failed jobs were re-run on the same commit and passed. The workflow now retries apt installs (`pipeline/benchmark/apt_install.sh`). Summary `frontier_runs/frontier_realistic_rep2.json`.
- **Combined:** `realistic.py combine frontier_runs/frontier_realistic_combined.json frontier_realistic_rep1.json frontier_realistic_rep2.json --previous frontier_heldout_reploo3c.json` (each person comes from exactly one run).

## Results (2026-12-11, all 11 people)

**Verdict: the claim is dropped.** Two of the three pre-registered kill criteria fire. Path-walk panels do not genotype segmental duplications better than the standard panel when PanGenie gets whole-genome reads.

| Criterion | Value | Kills the claim? |
|---|---|---|
| 1. Median paired in-SD gain < 0.01 | +0.037 | no |
| 2. 95% bootstrap interval of the mean gain includes 0 | mean +0.014, interval −0.022 to +0.047 | yes |
| 3. HG002 gain against GIAB Q100 ≤ 0.005 | −0.091 | yes |

In-SD genotype-match F1 (rtg vcfeval) per person:

| Person | Standard panel (deconstruct) | Path-walk panel | Gain | Outside-SD F1, standard / path-walk |
|---|---|---|---|---|
| HG002 | 0.665 | 0.574 | −0.091 | 0.528 / 0.484 |
| HG00320 | 0.554 | 0.480 | −0.073 | 0.461 / 0.421 |
| HG00350 | 0.624 | 0.661 | +0.037 | 0.561 / 0.541 |
| HG00738 | 0.501 | 0.558 | +0.057 | 0.462 / 0.477 |
| HG01109 | 0.738 | 0.812 | +0.074 | 0.900 / 0.890 |
| HG02135 | 0.531 | 0.472 | −0.059 | 0.493 / 0.456 |
| HG02178 | 0.721 | 0.763 | +0.042 | 0.921 / 0.901 |
| HG02984 | 0.440 | 0.494 | +0.054 | 0.493 / 0.502 |
| HG03654 | 0.613 | 0.636 | +0.023 | 0.552 / 0.557 |
| NA18906 | 0.373 | 0.379 | +0.006 | 0.442 / 0.468 |
| NA20870 | 0.781 | 0.865 | +0.084 | 0.908 / 0.894 |

Path-walk gains in 8 of 11 people, but the three losses are large (HG002, HG00320, HG02135) and the interval crosses zero. Without HG002 (sensitivity check only, not the verdict) the median gain is +0.039 and the interval is −0.008 to +0.053, which still includes zero.

**Transfer check fails.** HG002's in-SD truvari recall falls from 0.950 to 0.845 with the standard panel and from 0.957 to 0.747 with path-walk when region reads are replaced by whole-genome reads. Every region-only number in `FRONTIER_HELDOUT.md` (HG00733 0.947 vs 0.914, HG00673 0.942 vs 0.909, HG002 0.966 vs 0.949) is therefore labelled "region reads only" wherever it is quoted.

**Eight of eleven people genotype poorly in this setup, mostly on zygosity.** vcfeval genotype-match F1 is 0.37-0.87 inside SDs and 0.42-0.92 outside. The region-only runs were scored with truvari only, so the comparison has to use truvari: here in-SD truvari F1 is 0.75-0.95 (region-only 0.91-0.97). Outside SDs, where the panel should hardly matter, the people split into two groups:

- HG01109, HG02178 and NA20870: truvari recall 0.91-0.93 and genotype concordance 0.97-0.98, the same as the region-only runs.
- The other eight, HG002 among them: recall 0.62-0.76 and genotype concordance 0.58-0.79.

The split does not follow the CRAM batch (2504 vs 698-related) or the share of reads recruited (0.78-0.87% for everyone), and panel ceilings outside SDs show no split. It points to something per person (PanGenie's coverage or zygosity fit on recruited reads, the reads themselves, or the truth) rather than to the panels. The two largest path-walk gains (NA20870, HG01109) are in the high group. HG002 is a weak check on truth here: its GIAB BAM has about 55.6 million unplaced reads, which the shards include and which cut its recall in the held-out runs (`FRONTIER_HELDOUT.md`). For HG002, path-walk loses twice as much in-SD truvari recall as the standard panel (0.21 vs 0.10). That fits the review's prediction that reads from SD copies outside the index inflate k-mer counts the index treats as unique, but it is one person. Inside SDs the path-walk panel does contain more of each person's truth alleles (86-96% vs 77-93%, `score.panel_ceiling`).

**Post hoc index arm (not a verdict; 7 people only, because the first run's reads had expired):** flagging every candidate panel k-mer seen anywhere else in GRCh38 (481,878 k-mers) gives a median gain of +0.038 and an interval of −0.042 to +0.054 (the same 7 people gave +0.042 without it). It does not rescue the claim. It cannot flag paralog sequence that GRCh38 lacks, so it is not a test of an index that includes such sequence.

**Diagnosis (2026-12-11, `FRONTIER_GENOTYPING_NEXT.md`):** PanGenie estimated a k-mer coverage of 1 on the recruited reads for every low-group person whose log could be checked (5 of 5), against 25-26 for the high group; on region reads all 11 people genotype well outside SDs, and the truth agrees with NYGC's 30x calls. The low group's failure was PanGenie's coverage estimate, not the panels or the truth. The verdict above stands.

### What still holds

- The assembly-level results do not depend on short reads: released HPRC release 2 calls omit about half of the alignment-detectable variants in the 22q11.2 and SMN1/SMN2 SDs (`FRONTIER_E2.md`), path-walk re-calling recovers them (`FRONTIER_E1.md`, `FRONTIER_VALIDATION.md`), and on 500 planted paralog-specific variants path-walk places 490 in the right copy against 428 for vg deconstruct.
- What is dropped is the step from a better panel to better short-read genotypes. A genome-wide PanGenie index (full GRCh38 needs about 17 GB, more than a standard runner has) is the obvious next test, but it is a new experiment with its own pre-registration, not a rerun of this one.
