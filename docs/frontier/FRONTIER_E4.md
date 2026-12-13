# Frontier E4, E2b and E2c: where can a PGGB graph not be trusted, and why? (DRAFT pre-registration)

> **Status: DRAFT, 2026-12-13.** Plan step 3 of [FRONTIER_PLAN.md](FRONTIER_PLAN.md). Nothing in sections 2-4 has
> been run. The E4 rules in section 2.4 are frozen by the commit that removes this DRAFT line, before the map is
> computed. The E3 graphs that supply the E4 labels were built on 2026-12-12 and are kept until 2027-03-13
> (`keep-49022966323`, `keep-49022976420`, workflow stage `keep-artifacts`).

## 1. Why these three

E1 showed the released HPRC graph can be called well in segmental duplications (SDs) if each haplotype is walked on
its own path. E3 showed a positional alignment filter does not fix collapse at 17q21.31. What is still missing is a
way for a user of a PGGB graph or VCF to know *where* not to trust it, and evidence about *how* HPRC's own
partitioning places paralogs. E4 builds that map and tests it against measured errors. E2b and E2c are descriptive
audits of the released release 2 products that explain the map.

## 2. E4: alignment-ambiguity map (the only experiment here with a kill rule)

### 2.1 Map

Source: HPRC release 2's own wfmash alignments of every assembly to GRCh38,
`pangenomes/freeze/release2/impg/pafs/hprc465vsgrch38.aln.paf.gz` (6.3 GB, streamed, never stored whole). In this PAF
each query segment maps once (one-to-one chaining), but a GRCh38 interval can receive several segments of the same
haplotype when that haplotype carries more copies than GRCh38 has at that place.

For each haplotype *h* and each 10 kb GRCh38 window *w* on chr17 and chr22:

- collect records of *h* whose target interval overlaps *w* by at least 1 kb;
- merge their query intervals on the same contig when they are less than 10 kb apart;
- *c_h(w)* = number of merged query intervals (copies of *w* in *h*).

**A(w)** = share of haplotypes with *c_h(w)* ≥ 2 among haplotypes with *c_h(w)* ≥ 1. Windows covered by fewer than
50 haplotypes get no score.

Panel: every haplotype in the PAF except GRCh38, CHM13 and the 20 people whose graphs supply the labels
(`tier4/haps_e3.tsv`), so the map never sees the haplotypes it is scored on.

Deviations from the plan, fixed now: GRCh38 instead of CHM13 windows (the labels are in GRCh38, so no liftover), and
direct counting from the PAF instead of `impg query -x` (no transitive hops; the count is the quantity the plan
describes, and it is simpler to test). As a cross-check, `impg query -x` (impg 0.4.1 from the pinned image) is run
on 20 windows and its copy counts are reported next to ours; this check does not decide anything.

### 2.2 Labels

E3's monolithic graphs (40 haplotypes from 20 people, PGGB `-s 10000` with HPRC's `-p 98 -k 311` and `-p 95 -k 79`)
at 22q11.2 (chr22:18.6-21.5 Mb) and 17q21.31 (chr17:45.4-46.6 Mb), called with `vg deconstruct` + `vcfbub -l 0 -a
10000` (the repository's scoring setting; `-a 100000` drops nested sites in collapsed duplications) and scored with the Tier 4 truth (`score_vs_truth.py`, truvari, each haplotype's callable BED). Each
false-negative and false-positive record is assigned to the 10 kb window that holds its position.

A window is **scorable** if at least 20 of the 40 haplotypes have at least half of it inside their callable BED. A
scorable window is an **error window** if at least 4 haplotypes (10 %) have at least one FN or FP in it.

### 2.3 Tests

- **Primary:** ROC AUC of *A(w)* for error windows, `-p 98 -k 311`, both loci pooled.
- **Replication:** the same at `-p 95 -k 79`.
- **Added value over the SD annotation:** AUC of *A(w)* minus AUC of the window's GIAB v3.3 segdup fraction (the
  BED the scorer already uses), paired.
- **Inside SDs only:** AUC of *A(w)* among windows with segdup fraction ≥ 0.5.
- **Secondary label:** the same primary test with path-walk calls (`pathwalk_call.py --refill-ends`) instead of
  `vg deconstruct`.
- **Small-panel sensitivity:** *A(w)* from 20 haplotypes (10 people) not in the label set, chosen as the first 10
  people in alphabetical order with both haplotypes in the PAF.

Intervals: block bootstrap over 100 kb blocks of windows, 2,000 resamples, seed 1, percentile 95 % intervals.

### 2.4 Rules (frozen with this document)

1. **Kill:** primary AUC < 0.70. Then E4 is reported as a failed map and E2b/E2c stay descriptive.
2. **Pass:** primary AUC ≥ 0.70 and its interval lower bound > 0.5.
3. **Replicates:** the replication AUC is also ≥ 0.70. Otherwise the result is reported as setting-dependent.
4. **Adds beyond SD annotation:** claimed only if the paired AUC difference has an interval that excludes 0. If it
   does not, the write-up says the map recovers the SD annotation and nothing more.
5. **Uninformative, not a kill:** fewer than 20 error windows or fewer than 20 non-error windows. Then the write-up
   reports the counts and no verdict.
6. Inside-SD, path-walk and small-panel results are reported whatever they show and never become the claim.

Expected sizes: 290 + 120 = 410 windows before the scorable filter.

## 3. E2b: do released graph nodes join different GRCh38 loci?

Descriptive, no kill rule. Released `p98-k311` by-chromosome GFAs (chr22 3.5 GB compressed; chr17 checked for size
first, run only if under 6 GB), cut to 22q11.2 and 17q21.31 with `extract_locus.py` (E1b).

For each node in the locus subgraph and each traversal of it by a haplotype path, project the traversal's offset in
that haplotype to GRCh38 through the same `hprc465vsgrch38` PAF (CIGAR walk). **Locus consistency L(n)** = number of
distinct GRCh38 positions among the node's traversals, where positions within 10 kb count as one. Report per 10 kb
GRCh38 window: the bp-weighted share of nodes with L ≥ 2, inside and outside SDs, and its Spearman correlation with
E4's *A(w)* and with E2a's per-window misses.

Dropped from the plan: comparing traversal copy number with assembly k-mer copy number. A haplotype path spells its
assembly, so the two agree by construction; the question that matters is whether the copies come from different
GRCh38 loci, which L(n) answers.

## 4. E2c: does HPRC's partitioning put paralog copies together?

Descriptive, no kill rule. Inputs: the 466 release 2 tracepoint alignment files
(`impg/tpas/*.tpa`, 25 GB in total; these alignments are sparse, each target file holds about 40 other haplotypes),
impg 0.4.1 from the pinned image (the version HPRC release 2 names).

Command, with HPRC's flags from the HPRCv2 README: `impg partition -w 1000000 -m 5 --min-missing-size 10000
-d 1000000 --min-transitive-len 1000 --selection-mode total`, starting from CHM13's chromosome for each locus (chr22,
chr17, chr16, chr7, chr5), one job per chromosome. If a job cannot finish in 5.5 h on a GitHub runner, the fallback
is `impg query -x -m 5 --min-transitive-len 1000 -d 1000000` from the CHM13 1 Mb windows that contain the locus,
and the write-up says so.

Report, for each locus: the partition(s) holding its GRCh38 intervals; every GRCh38 interval of at least 10 kb in
those partitions, flagged as SD or not; and per haplotype, how many copies of each SD block fall in one partition. A
pair of paralog copies in one partition means the per-partition PGGB build could merge them, as our `sdgroup` arm did
in Tier 3.

## 5. Run plan

One workflow stage, `frontier-e4`, from a pushed commit:

- `e4-map`: stream the GRCh38 PAF once, write *A(w)* for chr17 and chr22 (both panels) and the E2b projection index.
- `e4-labels`: per setting, download `keep-<run>`, call and score the two monolithic graphs, write per-window
  FN/FP counts per haplotype.
- `e2b-locus`: per locus, cut the released graph and compute L(n).
- `e2c-partition`: per chromosome, download the TPAs and run the partition.
- `e4-summary`: compute the tests and commit `docs/results/frontier_runs/frontier_e4_rep1.json`.

Budget: about 10 runner-hours, as the plan said.

## 6. What would make this obsolete

A published orthology-ambiguity or "distrust" track for HPRC release 2, or an impg release that changes partition
semantics. Neither was found when this was written.
