# Frontier E6: cost at 100 haplotypes and the reproducibility floor

Status: analysis plan written 2026-12-13, before any E6 build ran. E6 is descriptive: it has no pass or fail rule,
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

## 6. Results

Not yet run.
