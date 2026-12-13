# Frontier E6: cost at 100 haplotypes and the reproducibility floor

Status: analysis plan written 2026-12-13, before any E6 build ran; results in section 6 (run 2026-12-13). E6 is descriptive: it has no pass or fail rule,
but the comparisons and the way they are read are fixed here so the results cannot choose them.

Plan source: [FRONTIER_PLAN.md](FRONTIER_PLAN.md), E6 ("two small additions"). Khoa started it on 2026-12-13.

## 1. Questions

1. **Cost at 100 haplotypes.** What do a monolithic PGGB build, the same build with wfmash mapping sparsification
   (`pggb -x auto`), and the chunked build (`windows0`, three chunks, stitched) cost at 17q21.31 with 100
   haplotypes, and how much memory does the stitch take? Tier 4 reported stitch time only.
2. **Does sparsification cost accuracy?** In-SD F1 of the same 40 haplotypes with and without `-x auto`.
3. **Reproducibility floor.** How far apart are two builds of the same input with the same settings, measured as
   graph edit distance? And is the distance between layouts (monolithic vs chunked, with vs without `-x auto`)
   larger than that floor?

## 2. Design

- **Panel:** `pipeline/benchmark/tier4/haps_e6.tsv`, made by `pipeline/benchmark/frontier/select_e6.py`: E3's 40
  haplotypes at 17q21.31 (20 people with assembly truth) first, then 30 more people from the same seeded draw as
  E3 (seed 1; HG00733 and HG002 left out), keeping a person when both haplotypes have one minigraph-cactus GRCh38
  chain covering chr17:45.35-46.65 Mb. HG00558, CHM13, HG04184 and NA21106 were skipped (no covering chain).
  100 haplotypes plus GRCh38.
- **Settings:** `-p 98 -k 311 -s 10000` (HPRC release 2's `-p` and `-k`, the E4 primary setting), pinned PGGB image
  (pggb 4225c6c), 4 threads, standard 16 GB GitHub runner. Workflow stage `tier4-e6` (set `e6` in
  `pipeline/benchmark/tier4/sets.py`).
- **Layouts:** `mono` (one build of chr17:45.4-46.6 Mb), `monox` (the same with `-x auto`), `windows0` (the three
  chunks of `manifests/r17.windows0.tsv`, stitched by `graph_eval.py`). The build step checks the `sparse-map` value
  in pggb's own params file (`auto` for monox, `false` otherwise) and fails if it differs.
- **`-x auto` in the pinned script** (pggb lines 421-427): keeps a fraction min(1, 10 ln n / n) of mappings, with n =
  the `-n` value, which `run_pggb.py` sets to the number of input sequences. Here n = 101, so 0.457 of mappings are
  kept. For E3's 40-haplotype builds it would have been 0.906.
- **Replicates:** `tier4-e6` is dispatched twice (rep 1 and rep 2) from the same commit.
- **Scoring:** E3's 40 haplotypes inside each 100-haplotype graph, with the same scorer as E3
  (`tier3/score_vs_truth.py`, truvari): `vg deconstruct` with `vcfbub -l 0 -a 10000`, and path-walk calls with
  `--refill-ends`. In-SD F1 is reported pooled and as the median over haplotypes.
- **Edit distance:** `rs-pancat-compare` (Dubois et al., Bioinformatics 2025), vetted and pinned at commit f1630cd.
  It threads each haplotype through both graphs and counts splits and merges; D = splits + merges summed over the
  shared paths. `pipeline/benchmark/frontier/e6.py rename` gives every path the name SAMPLE#HAP#CONTIG in both graphs
  (the tool matches paths by name only), and `e6.py parse` fails on the tool's silent failures (paths of different
  length, too few shared paths, no shared breakpoint). D is reported per Mb of compared path sequence. A graph
  compared with itself must give D = 0 (smoke check in the job). Khoa allowed building and running it in a read-only
  GitHub Actions job on 2026-12-13 (stage `frontier-e6-compare`, given both `tier4-e6` run IDs).

## 3. Comparisons and how they are read

| | Pairs | Read as |
|---|---|---|
| Cost | mono, monox, windows0 at 100 haplotypes, both reps; E3's 40-haplotype `-p 98 -k 311` rep 1 builds for scale | CPU, wall and peak RSS per build; for windows0 the sum and the largest chunk, plus the stitch's peak RSS (process peak up to the end of the stitch, chunk parsing included). A ratio between layouts is quoted only when both reps agree on its direction. |
| `-x auto` accuracy | monox vs mono, in each rep | The noise band is the mono rep 1 vs rep 2 difference in median per-haplotype in-SD F1. A monox vs mono difference counts only if it has the same sign in both reps and is larger than twice the noise band in both; otherwise it is "within replicate noise". Same rule for windows0 vs mono. |
| Panel size | the same 40 haplotypes in E6 mono rep 1 (100 haplotypes) and E3 mono `-p 98 -k 311` rep 1 (40 haplotypes) | Descriptive only (one build each side). |
| Floor | mono, monox and windows0, rep 1 vs rep 2; E3 40-haplotype `-p 95 -k 79` mono rep 1 vs its spot-check replicate | D per Mb is the reproducibility floor of that layout. |
| Layout | mono vs monox, mono vs windows0, monox vs windows0, within rep 1 and within rep 2 | "Above the floor" only if D per Mb in both reps exceeds the larger floor of the two layouts compared. |
| Panel size (graph) | E3 40-haplotype mono `-p 98 -k 311` rep 1 vs E6 mono rep 1, on the 40 shared haplotypes and GRCh38 | Descriptive only. |

## 4. Caveats fixed in advance

- **Mapping mode changes at 50 sequences.** The pinned pggb maps all against all in one wfmash call below 50 input
  sequences, and one call per sample prefix (`-T prefix#`, lower triangular) from 50 up (pggb lines 603-655). E3's
  40-haplotype builds (41 sequences) used the first mode, E6's 100-haplotype builds (101) use the second. Any
  40-vs-100 difference mixes panel size with mapping mode.
- **Runner hardware varies** between jobs; two reps show how much. Cost across runs (E3 vs E6) is indicative only.
- **One locus, one setting.** 17q21.31 at `-p 98 -k 311` only; the plan's ~10 runner-hours budget.
- **Truth covers 40 of the 100 haplotypes.** Accuracy says nothing about the other 60.

## 5. Deviations from the plan

1. **New replicate builds instead of "no new runs".** The plan measured the floor on existing Tier 1, 3 and 4
   replicate pairs. Their graphs are gone (GitHub artifacts expire after 5-30 days; Tier 1 and 3 graphs were local).
   The only surviving replicate pair is E3's `-p 95 -k 79` 17q21.31 mono rep 1 and spot-check build, kept to March
   2027. E6 builds its own replicate pairs instead.

## 6. Results (runs 49151946815 and 49151953647, edit distance run 49164149181; `docs/results/frontier_runs/frontier_e6.json`)

**Short answer.** At 100 haplotypes, `-x auto` cut CPU time to 0.48-0.70 of the monolithic build and did not lower
peak memory (7.6 GB against 7.7 GB). Its in-SD F1 change on E3's 40 truth haplotypes stayed within replicate noise
under both callers. The chunked build used 0.39 of the monolithic peak memory, and its longest chunk took 0.36-0.39 of
the monolithic wall time. The stitch took about 3 s and its process peaked at 650 MB, chunk parsing included. Two
builds of the same input are far from identical: graph edit distance between replicates is 880 per Mb for the
monolithic build and 300 per Mb for the chunked one. The monolithic and chunked layouts differ by 6,400 per Mb,
about seven times the monolithic floor.

### Cost (17q21.31, 100 haplotypes plus GRCh38, `-p 98 -k 311`, 4 threads)

| Layout | Rep | CPU (s) | Wall, sum / longest job (s) | Peak RSS (MB) | Nodes | Graph bp |
|---|---|---|---|---|---|---|
| mono | 1 | 15,869 | 4,267 | 7,737 | 34,576 | 1,751,530 |
| mono | 2 | 13,675 | 3,721 | 7,653 | 34,781 | 1,748,290 |
| monox (`-x auto`) | 1 | 7,644 | 2,108 | 7,583 | 34,910 | 1,863,329 |
| monox (`-x auto`) | 2 | 9,516 | 2,660 | 7,626 | 34,885 | 1,864,677 |
| windows0 (3 chunks) | 1 | 11,193 | 3,068 / 1,673 | 3,003 | 37,747 | 2,635,130 |
| windows0 (3 chunks) | 2 | 10,199 | 2,827 / 1,336 | 2,968 | 37,674 | 2,636,825 |
| E3 mono, 40 haplotypes | 1 | 1,988 | 607 | 2,971 | 24,319 | 1,838,969 |
| E3 windows0, 40 haplotypes | 1 | 3,424 | 989 / 441 | 1,151 | 25,701 | 2,630,660 |

- **Ratios to mono, both reps in the same direction:** monox CPU 0.48 and 0.70, wall 0.49 and 0.71, peak RSS 0.98
  and 1.00. windows0 CPU 0.71 and 0.75, longest chunk's wall 0.39 and 0.36, peak RSS 0.39 and 0.39.
- **Stitch:** 2.9 and 2.8 s. The process that parses three chunk graphs and stitches them peaked at 650 and 649 MB,
  against 219 MB for the process that only parses a monolithic graph.
- **40 to 100 haplotypes (2.5 times as many):** monolithic wall time grew 6.1-7.0 times and peak memory 2.6 times;
  windows0's longest chunk grew 3.0-3.8 times in wall time and 2.6 times in memory. These ratios also include the
  change of mapping mode at 50 sequences (section 4) and different runner jobs.
- All 101 paths of monox and windows0 spell the same sequences as the monolithic graph of their run.

### `-x auto` and chunking: in-SD F1 on E3's 40 haplotypes (median per haplotype)

| Caller | Layout | Rep 1 | Rep 2 | Difference from mono (rep 1, rep 2) | Reading |
|---|---|---|---|---|---|
| `vg deconstruct`, `vcfbub -l 0 -a 10000` | mono | 0.815 | 0.793 | noise band 0.022 | |
| | monox | 0.818 | 0.820 | +0.003, +0.027 | within replicate noise (needs > 0.045 in both) |
| | windows0 | 0.910 | 0.924 | +0.095, +0.132 | chunked higher |
| path-walk `--refill-ends` | mono | 0.957 | 0.951 | noise band 0.005 | |
| | monox | 0.954 | 0.960 | −0.002, +0.009 | within replicate noise (signs differ) |
| | windows0 | 0.966 | 0.965 | +0.010, +0.014 | within replicate noise (needs > 0.011 in both; rep 1 is 0.010) |

The noise band comes from a single replicate pair, so it is itself rough. Panel size, descriptive only: the same 40
haplotypes scored 0.852 (`vg deconstruct`) and 0.965 (path-walk) in E3's 40-haplotype mono build, against
0.793-0.815 and 0.951-0.957 at 100 haplotypes. E3's windows0 path-walk score in its rep 1 summary is invalid (no calls
scored, the bug fixed in FRONTIER_E3.md Deviation 1) and is not used.

### Reproducibility floor and layout distances (graph edit distance per Mb of compared path sequence)

| Pair | Shared paths | D per Mb, rep 1 | D per Mb, rep 2 | Reading |
|---|---|---|---|---|
| mono rep 1 vs rep 2 (floor) | 101 | 880 | | |
| monox rep 1 vs rep 2 (floor) | 101 | 913 | | |
| windows0 rep 1 vs rep 2 (floor) | 101 | 300 | | |
| E3 mono `-p 95 -k 79` rep 1 vs spot check, 40 haplotypes (floor) | 41 | 2,823 | | |
| mono vs monox | 101 | 2,265 | 2,205 | above the floor (2.4-2.5 times the larger floor, 913) |
| mono vs windows0 | 101 | 6,368 | 6,412 | above the floor (7.2-7.3 times 880) |
| monox vs windows0 | 101 | 6,090 | 6,069 | above the floor (6.6-6.7 times 913) |
| E3 mono 40 haplotypes vs E6 mono 100 haplotypes, rep 1 | 41 | 6,967 | | descriptive |

D counts splits and merges needed to turn one graph's node boundaries along each haplotype into the other's
(143.5 Mb of path sequence for the 101-path pairs). Every comparison passed the checks in section 2 (no length
mismatch, all expected paths shared, shared breakpoints present), and a graph compared with itself gave 0. Each
comparison took under 3 s and 13 MB.

**Reading.**
- **Replicate builds differ at 100 haplotypes.** The monolithic replicates differ by 205 nodes and 3.2 kb of graph
  sequence, far more than the "up to 9 nodes and 47 bp" seen in earlier, smaller replicate pairs (AGENTS.md rule 4).
  The chunked replicates are about three times closer to each other than the monolithic ones.
- **Layout changes the graph more than chance does.** Chunked and monolithic graphs differ about seven times as much
  as two monolithic builds. With `-x auto` the graph moves 2.4-2.5 times the floor, while F1 stays within noise.
- **For cost,** `-x auto` saves time but not memory here, so it does not help a build that runs out of memory. Peak
  memory did not move when about half the mappings were dropped; the run records one peak per build, not per stage,
  so which stage sets it is not known. Chunking cut peak memory to about 0.39 and the stitch added little.
- E6 covers one locus at one setting, and the 40 vs 100 comparisons mix panel size with mapping mode.
