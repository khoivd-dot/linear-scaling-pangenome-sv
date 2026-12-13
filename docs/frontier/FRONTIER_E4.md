# Frontier E4, E2b and E2c: where can a PGGB VCF not be trusted, and why? (pre-registration)

> **Status: FROZEN 2026-12-13 (Khoa approved "Freeze and run" at 16:24 UTC), after two advisor reviews.** Plan
> step 3 of [FRONTIER_PLAN.md](FRONTIER_PLAN.md). Nothing in sections 2-3 had been run when this commit froze the
> E4 rules in section 2.5, **before the map and before any per-window error label was computed**; E2c (section 4,
> descriptive) was attempted in the pilot and did not run; the only label-side data seen before the freeze is the
> callable-BED dry run (section 2.4, check 1), which contains no error information. The E3 graphs that supply the
> labels were built on 2026-12-12 and are kept until 2027-03-13 (artifacts `keep-49022966323` for `-p 95 -k 79`,
> `keep-49022976420` for `-p 98 -k 311`, `keep-49022986734` for the `-p 95 -k 79` 17q21.31 spot build, uploaded by
> keep-artifacts runs 49064325416, 49064327107 and 49064328535).

## 1. Why these three

E1 showed the released HPRC graph can be called well in segmental duplications (SDs) if each haplotype is walked on
its own path. E3 showed a positional alignment filter does not fix collapse at 17q21.31. What is still missing is a
way for a user of a PGGB VCF to know *where* not to trust it, and evidence about *how* HPRC's own partitioning places
paralogs. E4 builds a map from released alignments and tests it against measured errors. E2b and E2c are
descriptive audits of the released release 2 products.

## 2. E4: excess-copy map (the only experiment here with a kill rule)

### 2.1 Map

Source: HPRC release 2's wfmash alignments of every assembly to GRCh38,
`pangenomes/freeze/release2/impg/pafs/hprc465vsgrch38.aln.paf.gz` (6,342,372,371 bytes, BGZF, streamed once, never
stored whole). Each query segment maps once (one-to-one chaining), but a GRCh38 interval can receive several segments
of one haplotype when that haplotype carries more copies than GRCh38 has there.

For each haplotype *h* and each 10 kb GRCh38 window *w* (fixed grid from position 0) on chr17 and chr22:

- keep records of *h* whose target interval overlaps *w*;
- merge records that follow each other along the same query contig, strand and target chromosome when the query
  gap is under 10 kb **and** they are collinear on GRCh38: the next record starts at most 1 kb before the previous
  one ends and at most 10 kb after it (running backwards on `-`). A split chain stays one copy; a tandem
  duplication, whose next record steps back on GRCh38, stays two. The flanks of an insertion or deletion that are not
  merged still give target depth 1, so they are never counted as an extra copy;
- *c_h(w)* = the median, over the bases of *w* that *h* covers, of the number of merged intervals whose target
  interval covers that base (target depth). *h* covers *w* if at least 1 kb of *w* has depth ≥ 1.

**A(w)**, the *excess-copy share*, is the share of haplotypes with *c_h(w)* ≥ 2 among the haplotypes that cover *w*.
Windows covered by fewer than 50 haplotypes get no score (fewer than half the panel for the 20-haplotype small
panel).

Panel: every haplotype in the PAF except GRCh38, CHM13 and the 20 people whose graphs supply the labels
(`tier4/haps_e3.tsv`), so the map never sees the haplotypes it is scored on.

**Deviations from the plan, fixed now.** GRCh38 instead of CHM13 windows (the labels are in GRCh38), and a direct
count from the one-to-one PAF instead of `impg query -x`. This changes the quantity. The plan's share counted every
homologous copy that a transitive search returns, paralogs included. Ours counts only copies **beyond GRCh38's own**
at that place, so copy-neutral paralogy is invisible to it. No `impg` cross-check is run: on this star-shaped PAF a
transitive query can only hop through GRCh38, which makes the check nearly tautological.

**Map QC (a bug check, not a test of the hypothesis), over every scored window of chr17 and chr22.** Negative
control: among windows with GIAB v3.3 segdup fraction 0, at least 95 % must have *A(w)* ≤ 0.05. Positive control:
among windows with segdup fraction ≥ 0.5, at least 5 % must have *A(w)* > 0.05 (this catches a map that cannot see
extra copies at all, for example a PAF filtered one-to-one on the GRCh38 side). The job also stops unless the PAF
holds at least 460 haplotypes and the panel at least 400, so a cut-off download cannot pass. If a control fails, the map is reported as broken and is not scored until the cause is found and
recorded under Deviations.

### 2.2 Labels

E3's monolithic graphs (40 haplotypes from 20 people, PGGB `-s 10000` with HPRC's `-p 98 -k 311` and `-p 95 -k 79`)
at 22q11.2 (chr22:18.6-21.5 Mb, 290 windows) and 17q21.31 (chr17:45.4-46.6 Mb, 120 windows), called with
`vg deconstruct` + `vcfbub -l 0 -a 10000` (the repository's scoring setting) and scored with the Tier 4 truth
(`score_vs_truth.py`: truvari, each haplotype's callable BED). Counts come from the `truvari_all_*` outputs only
(the `sv` run benches the same SVs again). An FN is placed by the truth record's POS, an FP and a TP-comp by the
call's POS, a TP-base by the truth record's POS.

For each window *w* and each haplotype *h* whose callable BED covers at least half of *w*, count FN, FP and TP-base.
A window is **scorable** if at least 20 of the 40 haplotypes count, and it has at least 50 summed truth records
(TP-base + FN); at 5 kb and 20 kb windows the record minimum scales to 25 and 100. The window error rate is *e(w)* = Σ_h (FN + FP) / Σ_h (TP-base + FN + FP) over the counted
haplotypes. **Primary label:** *e(w)* in the top quartile of scorable windows **within its locus** (ties broken
toward non-error). The quartile is set on all scorable windows; the tests then use those that also have a map score. Secondary label, reported only: *e(w)* ≥ 0.15.

The claim is about the **`vg deconstruct` VCF** of a PGGB graph, the product users of released HPRC calls have. E1
and the E3c addendum showed path-walk beats `vg deconstruct` by 0.06-0.10 in-SD F1 on the same graphs, so the
path-walk label (section 2.3) is the one that tells caller error from graph error.

### 2.3 Tests

- **Primary:** stratified ROC AUC of *A(w)* for error windows at `-p 98 -k 311`: the share of (error, non-error)
  window pairs **from the same locus** in which the error window has the higher *A*, ties counted as 1/2, pooled
  over the two loci by pair count. Per-locus AUCs are always reported next to it.
- **Across PGGB settings:** the same at `-p 95 -k 79` (same truth, haplotypes, windows and map, so this is
  consistency across settings, not a replicate).
- **Added value over the SD annotation:** stratified AUC of *A(w)* minus stratified AUC of the window's GIAB v3.3
  segdup fraction (the BED the scorer uses), paired over the same resamples.
- **Inside SDs only:** the primary AUC among windows with segdup fraction ≥ 0.5, reported only if at least 3
  duplication blocks hold both labels. A *duplication block* is a maximal run of windows with segdup fraction ≥ 0.5,
  bridging gaps of at most 2 windows; from the dry run's segdup fractions that gives 7 blocks at 22q11.2 and 3 at
  17q21.31, listed in the run JSON.
- **Path-walk label:** the primary test with `pathwalk_call.py --refill-ends` calls instead of `vg deconstruct`.
- **Small panel:** *A(w)* from 20 haplotypes (10 people) outside the label set: people of the map panel with both
  haplotypes, grouped by 1000 Genomes superpopulation (population from the 1000 Genomes pedigree file), each group
  sorted by name and shuffled with `random.Random(1)` in the order AFR, AMR, EAS, EUR, SAS, first 2 of each.
- **Baselines** (descriptive): mean wfmash MAPQ (PAF column 12) of panel records overlapping *w*; GRCh38 path revisit
  share per window in the label graph; truth-record density per window (a confound check, not a predictor).
- **Sensitivity:** unscored windows (fewer than 50 covering haplotypes) set to *A* = 1 and to *A* = 0; 5 kb and
  20 kb windows; precision-recall AUC next to the ROC AUC.
- **Label noise ceiling:** 17q21.31 labels from the `-p 95 -k 79` spot build versus rep 1, Cohen's kappa.

Inference, all with seed 1 and 2,000 draws:

- **Circular-shift null** within each locus: shift *A* along the locus by a uniform random offset of at least 500 kb
  (wrapping at the locus ends), keep labels fixed, recompute the stratified AUC. One-sided p = (1 + shifts with AUC ≥ observed) / (1 + shifts). At 17q21.31 (1.2 Mb) offsets run from 500 to 700 kb.
- **Interval:** circular moving-block bootstrap within each locus (blocks of 50 consecutive windows, start drawn
  uniformly, wrapping at the locus end, ceil(n/50) blocks per resample), percentile 95 %. 17q21.31 has only three
  fixed 500 kb blocks, so fixed blocks would give about ten distinct resamples. The 100 kb version is a sensitivity
  analysis only.

The effective sample size is the number of duplication blocks (LCR22A-D and the 17q21.31 complex), not the number of
windows; the write-up lists the blocks.

### 2.4 Checks on the labels (reported whatever they show)

1. **Dry run before the freeze** (callable BEDs only, `docs/results/frontier_runs/frontier_e4_dryrun.json`, run
   49066870726 on the `-p 98 -k 311` truth): 22q11.2 has 256 scorable windows of 290 (65 of 94 with segdup
   fraction ≥ 0.5), 17q21.31 102 of 120 (45 of 63). Scorable windows per fixed 500 kb block: 21, 50, 50, 50, 50, 35
   at 22q11.2 and 49, 42, 11 at 17q21.31. The top quartile therefore gives about 64 and 25 error windows.
2. After the run: Spearman(*A*, share of label haplotypes callable), and the AUC of *A* for unscorable versus
   scorable. If more than 25 % of windows with *A* ≥ 0.2 are unscorable, the write-up says the test is restricted to
   windows where most label people carry a single copy.
3. Windows with *A* ≥ 0.9 (likely GRCh38 collapses) are a separate stratum, and the primary AUC is repeated without
   them.

### 2.5 Rules (frozen with this document)

Applied in the order below. Rules 4 and 5 are evaluated only if rule 3 passes (fixed-sequence gatekeeping, so no
multiplicity correction).

1. **Map QC** (section 2.1) must pass, or nothing below is evaluated.
2. **Uninformative:** at either locus, fewer than 15 windows in either class, or either class present in fewer than
   3 of the 6 fixed 500 kb blocks at 22q11.2 or fewer than 2 of the 3 at 17q21.31 (thresholds set from the dry
   run: one less than the blocks with at least 10 scorable windows). Reported with counts and no verdict.
3. **Kill:** primary AUC < 0.70. **Pass:** primary AUC ≥ 0.70, bootstrap lower bound > 0.5, circular-shift
   p < 0.05, and each per-locus AUC > 0.5. **Inconclusive:** AUC ≥ 0.70 but any other pass condition fails; neither a
   pass nor a kill.
4. **Consistent across settings:** the `-p 95 -k 79` AUC is also ≥ 0.70. Otherwise "setting-dependent"; "not run"
   if its labels are missing.
5. **Adds beyond the SD annotation:** claimed only if the interval of the AUC difference lies entirely above 0. If it
   lies entirely below 0, the write-up says the map is worse than the SD annotation; otherwise, that the map does
   not separate from it.
6. Inside-SD, path-walk, small-panel, baseline and sensitivity results are reported whatever they show and never
   become the claim.

**Wording rule.** A pass means *A(w)* predicts where `vg deconstruct` calls disagree with the alignment-based truth.
On its own it does not say which of the two is wrong: the truth is a single winnowmap alignment, weakest where *A* is
high.

## 3. E2b: do released graph nodes join different GRCh38 loci?

Descriptive, no kill rule. Released `p98-k311` by-chromosome GFAs (chr22 3.5 GB compressed; chr17 checked for size
first, run only if under 6 GB), cut to 22q11.2 and 17q21.31 by `e2b.py` (tests in `tests/test_e2b.py`), which, unlike E1b's `extract_locus.py`,
keeps **every** haplotype path's steps on nodes of the GRCh38 locus subpath, with no stretch or paralogous-copy
filter, and records each step's contig offset.

The projection index holds every PAF record (with its `cg:Z` CIGAR) of every query contig that has at least one step
on a locus node: pass 1 over the GFA finds the contigs, pass 2 over the PAF keeps their records. Each traversal's
contig offset is projected to GRCh38 by a CIGAR walk; traversals that cannot be projected are counted and reported.

**Locus consistency L(n):** sort a node's projected positions, start a new cluster at any gap over 10 kb, and count
clusters that hold traversals from at least 2 haplotypes (so one misassembly cannot raise L). Report per 10 kb GRCh38
window the bp-weighted share of nodes with L ≥ 2, inside and outside SDs, and its Spearman correlation with *A(w)*.
(The plan also asked for a correlation with E2a's per-window misses; E2a kept only locus totals, and its working
files have expired, so that comparison is not made.) The correlation with *A* is partly mechanical (both come from the same PAF's
placement of extra copies) and is not independent support.

Dropped from the plan: comparing traversal copy number with assembly k-mer copy number. A haplotype path spells its
assembly, so the two agree by construction; whether the copies come from different GRCh38 loci is what L(n) asks.

## 4. E2c: does HPRC's partitioning put paralog copies together?

Descriptive, no kill rule. Inputs: the 466 release 2 tracepoint alignment files (`impg/tpas/*.tpa`, one per
assembly, whole genome each, 25.1 GB in total) and impg 0.4.1 from the pinned image, the version the HPRC release 2
paper names. Flags from the HPRCv2 README (commit recorded in the write-up): `-w 1000000 -m 5 --min-missing-size 10000
-d 1000000 --min-transitive-len 1000 --selection-mode total`, seeded from CHM13's chromosomes in order (chr1-22, X,
Y, M). `impg partition` keeps going until every sequence is covered (a test on one tracepoint file covered 100 % of
its 127 Gb), so this is one genome-wide run, as HPRC's was.

Two departures, both forced: (1) impg needs every assembly's sequence to turn tracepoints into exact alignments, so
the run uses `--approximate` (bed output, coordinates at tracepoint resolution), which is fine for membership in
1 Mb partitions; (2) the greedy, order-dependent partition is reproduced with HPRC's flags and seed order but cannot
be checked against HPRC's own lists, which release 2 does not publish (bucket listing of
`pangenomes/freeze/release2/`, 2026-12-13). So the result is called a *reconstruction* of HPRC's partitioning.

Run rule: one job. It frees runner disk, and stops unless at least 60 GB of disk (root plus `/mnt`) and 14 GB of
memory are available. It downloads the TPAs once, builds the index and runs the partition with a 5.3 h limit. If the
partition does not finish, it falls back to `impg query -x -m 5 --min-transitive-len 1000 -d 1000000 --approximate`
from the five GRCh38 locus intervals (GRCh38 is one of the aligned assemblies), and the write-up says so. If a gate
fails, E2c is reported as not run, with the measured numbers.

**Pilot result (run 49066043419, 2026-12-13): not run.** The job passed its disk and memory gates, downloaded the
466 TPA files in about 17 minutes (04:19-04:36 UTC), then spent the rest of the 355-minute job limit inside
`impg index` and was cancelled at 10:15 UTC without reaching the partition or the fallback query, which needs the
same index. A single TPA file indexes in about a second on the cloud machine, so the stall is in the combined
466-file index, not in one file; its log stayed on the runner (only a 10 kB artifact survived). E2c is reported as
not run under the rule above. Making it run would need a separate index investigation (per-file index mode, a timed
index of 50 files, or a larger machine), which is not part of this pre-registration.

Report, for each locus: the partition(s) holding its GRCh38 intervals; every GRCh38 interval of at least 10 kb in
those partitions, flagged as SD or not; and per haplotype, how many copies of each SD block fall in one partition. A
pair of paralog copies in one partition means the per-partition PGGB build *could* merge them. The E3c addendum found
that chunking changes path-walk in-SD F1 by at most 0.0023, so co-partitioning is a possible merge route, not a
demonstrated cause of error.

## 5. Run plan

Workflow stage `frontier-e4`, from a pushed commit:

- **Pilot, before the freeze** (`rep=pilot`): the callable-BED dry run (section 2.4, check 1) and the whole of E2c,
  which is descriptive and has no rule to freeze. It computes no map and no error label.
- **Full run, after the freeze** (`rep=1`): `e4-map` (one PAF stream: *A(w)* for both panels and three window
  sizes, MAPQ baseline), `e4-labels` (per setting and locus: download `keep-<run>`, call and score the monolithic
  graph, per-window counts, revisit baseline), `e2b-locus` (per locus: two GFA passes, one PAF pass), `e4-summary`
  (`e4_analyse.py`; commits `docs/results/frontier_runs/frontier_e4_rep1.json`).

Runner budget: E4 about 3 h, E2b about 3 h, E2c at most 6 h.

## 6. What would make this obsolete

A published excess-copy, orthology-ambiguity or "distrust" track for HPRC release 2; an impg release that changes
partition semantics; a release 3 or new alignment set that changes the GRCh38 PAF. None was found when this was
written.

## 7. Results (run 49134138011, 2026-12-13; `docs/results/frontier_runs/frontier_e4_rep1.json`)

**Short answer.** By its frozen rules the map passes: stratified AUC 0.710 against a bar of 0.70. It marks where
`vg deconstruct` calls disagree with the alignment-based truth (this test cannot say which of the two is wrong). But it
does not separate from the SD annotation the scorer already uses (SD fraction alone: AUC 0.741; difference −0.030,
interval −0.106 to 0.034). In a reported-only comparison it shows no sign of predicting where path-walk calls
disagree with the truth (AUC 0.547). E2b, descriptive with no rule: in the released HPRC graph, SD windows have on
average 0.69 (22q11.2) and 0.64 (17q21.31) of their node bp on nodes whose traversals the release's own alignments
place at two or more GRCh38 loci, against 0.007 and 0.0005 outside SDs.

### E4, the frozen rules in order

| Rule | Result | Outcome |
|---|---|---|
| 1. Map QC | Negative control: 96.8 % of 10,187 non-SD windows on chr17 and chr22 have *A* ≤ 0.05 (needs 95 %). Positive control: 38.9 % of 1,333 SD windows have *A* > 0.05 (needs 5 %). PAF: 465 haplotypes, panel 424 | pass |
| 2. Uninformative? | 22q11.2: 64 error / 192 non-error windows, both classes in 6 of 6 blocks; 17q21.31: 25 / 77, 3 of 3 blocks | informative |
| 3. Primary (`-p 98 -k 311`) | Stratified AUC **0.710**; per locus 0.714 (22q11.2) and 0.686 (17q21.31); moving-block 95 % interval 0.511-0.823 (100 kb blocks: 0.573-0.812); circular-shift p = 0.0005; PR AUC 0.601 and 0.435 (base rate 0.25) | **pass** (see note) |
| 4. Across settings (`-p 95 -k 79`) | AUC 0.708 (0.706 and 0.720 per locus), interval 0.531-0.816, shift p = 0.0005 | consistent |
| 5. Beyond the SD annotation | SD fraction alone: AUC 0.741. Difference −0.030, interval −0.106 to 0.034 | does not separate from it |

Note on rule 3: the pass is narrow. The AUC is 0.010 above the bar, the interval's lower bound is 0.511 against 0.5
and it includes values below 0.70, and 17q21.31 alone is 0.686. The 0.70 bar applies to the primary test only.

### Reported, never the claim (rule 6)

| Analysis | AUC | Note |
|---|---|---|
| Path-walk label | 0.547 (interval 0.432-0.611); per locus 0.574 / 0.377 | No evidence the map predicts path-walk error windows. This fits caller error rather than graph or truth error, but it is a different label set. E1 measured F1, not where errors fall |
| Inside SDs only | 0.727 (interval 0.411-0.891) | 0.863 at 22q11.2 but 0.444 at 17q21.31 |
| Small panel (20 haplotypes, 2 people per superpopulation) | 0.698 (interval 0.511-0.806) | A 20-haplotype panel does almost as well as 424 |
| Secondary label *e(w)* ≥ 0.15 | 0.747 (interval 0.479-0.846) | Interval includes 0.5 |
| 5 kb / 20 kb windows | 0.735 / 0.724 | |
| Without the 3 windows with *A* ≥ 0.9 | 0.698 (interval 0.510-0.814) | All 3 were 22q11.2 error windows (64 → 61 errors) |
| Baselines: graph revisits / −MAPQ / truth density | 0.694 / 0.543 / 0.624 (truth density interval 0.497-0.692) | −MAPQ: 0.845 at 17q21.31 (25 error windows, 3 blocks) but 0.495 at 22q11.2 |
| Unscored windows set to *A* = 1 or 0 | 0.710 | No scorable window lacked a map score |
| Label noise, 17q21.31 spot build vs rep 1 | Cohen's κ = 0.947 | Applies to the 17q21.31 `-p 95 -k 79` labels only |

**Duplication blocks (section 2.3).** SD runs of the 10 kb windows: 22q11.2 chr22:18.60-18.66, 18.71-19.04,
20.14-20.17, 20.26-20.38, 20.68-20.74, 21.01-21.05 and 21.11-21.50 Mb; 17q21.31 chr17:45.41-45.63, 46.09-46.11 and
46.20-46.60 Mb. Six hold both classes (22q11.2: 18.71-19.04, 20.14-20.17, 20.26-20.38, 21.11-21.50; 17q21.31:
45.41-45.63, 46.20-46.60).

**Label checks (section 2.4).** *A* is strongly tied to callability: Spearman(*A*, share of label haplotypes
callable) = −0.858, and *A* separates unscorable from scorable windows with AUC 0.934. Half of the windows with
*A* ≥ 0.2 (the copy-gain windows) are unscorable. So, as pre-registered, the test is restricted to windows where most
label people carry a single copy: the truth drops out largely where the map says copies are gained, and the test
cannot say how the VCF fares there.

**Reading.** By its frozen rules E4 passes, and the map is consistent across PGGB settings. But the pass is narrow,
drops below 0.70 without three windows, and the map does not separate from knowing which windows are in annotated
SDs. Its one possible use is that it comes from released alignments alone and so could flag SDs the GIAB annotation
misses; this test does not show that.

### E2b: released-graph locus consistency (descriptive, no rule)

| Locus | Nodes | Haplotypes | Traversals projected (same chromosome / other) | Unprojected | Mean per-window share of node bp with L ≥ 2, SD windows / outside | Spearman with *A* |
|---|---|---|---|---|---|---|
| 22q11.2 | 107,905 | 464 | 103.2 M / 16.1 M | 6.8 M | 0.686 / 0.007 | 0.818 |
| 17q21.31 | 40,014 | 464 | 31.4 M / none recorded | 0.4 M | 0.638 / 0.0005 | 0.803 |

In the released `p98-k311` graph, SD windows (segdup fraction ≥ 0.5) have on average about two thirds of their node
bp on nodes whose traversals the release's own wfmash alignments place at two or more GRCh38 loci (more than 10 kb
apart or on another chromosome), each in at least two haplotypes; outside SDs almost none is. Each traversal is placed
through its contig's one-to-one PAF record, so L ≥ 2 shows that the graph and the alignments disagree, not which is
wrong: paralog copies merged on the same nodes and alignments that put some haplotypes' copies on a paralog would both
produce it, and E2b cannot tell them apart. It is consistent with the collapse E1 worked around by walking haplotype
paths, but does not show it. At 22q11.2, 16.1 M traversals project to other chromosomes (the run did not record
which). At 17q21.31 the other-chromosome counter was zero, so the JSON has no key for it. The correlation with *A* is
partly mechanical (both come from the same PAF) and is not independent support. Traversal counts include every step
through a locus node, so one haplotype contributes many. E2b used 287 and 121 windows against the loci's 290 and 120,
so one window just outside 17q21.31 is in its mean.

### E2c

Not run (section 4, pilot result).

## Deviations

1. **First full dispatch (run 49133899997) failed** in `e4-map` because a doubled backslash in the workflow's line
   continuation reached `e4.py` as an argument. It was cancelled after 4 minutes, before any label or map was written;
   the fix (commit 355e8e1) touches only that shell line. Run 49134138011 is the run reported.
2. **E2c not run** (section 4): `impg index` over the 466 tracepoint files did not finish within one runner job.
