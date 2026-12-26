# Reproduce the experiments

Which script, workflow stage and result file belongs to which experiment, and how to run them. The short version is the [top-level README](../README.md), which also explains the [words used here](../README.md#words-used-here).

- [Experiment map](#experiment-map)
- [Where each experiment lives](#where-each-experiment-lives)
- [Running the long experiments on GitHub](#running-the-long-experiments-on-github)
- [Real HPRC data on DNAnexus](#real-hprc-data-on-dnanexus)
- [haploblocks.org data and the AWS kit](#haploblocksorg-data-and-the-aws-kit)
- [Configuration](#configuration)
- [Pilot benchmark on DNAnexus (28 August 2026)](#pilot-benchmark-on-dnanexus-28-august-2026)

## Experiment map

```mermaid
flowchart LR
    P["Pilot<br/>1 Mb, hotspots vs windows"] --> T1["Tier 1<br/>overlap vs placement"]
    T1 --> T2["Tier 2<br/>N up to 40, SD regions"]
    T2 --> T3["Tier 3<br/>truth calls, SD groups, 10 Mb"]
    T3 --> T4["Tier 4<br/>31 Mb arm, GIAB Q100"]
    T4 --> T5["Tier 5<br/>paralog-split cuts"]
    T4 --> F["Frontier<br/>E1, E2, validation,<br/>realistic tests, E3"]
    F --> F2["Frontier<br/>E4, E2b, E6"]
    F --> GB["Gene benchmark<br/>SMN1/SMN2, CYP2D6<br/>in development"]
    T5 --> PA["Paper draft<br/>docs/paper/"]
    F2 --> PA
```

## Where each experiment lives

| Step | Write-up | Scripts and workflow stage | Raw results |
|------|----------|---------|-------------|
| Pilot | [RECOMBINATION_CHUNKS.md](tiers/RECOMBINATION_CHUNKS.md) | `pipeline/parallel/hotspot_chunks.py`, `pipeline/prepare/project_chunks.py`, `pipeline/benchmark/compare_chunking.py` | [docs/results/recombination_chunks_comparison.json](results/recombination_chunks_comparison.json) |
| Tier 1 | [TIER1_CONTROLS.md](tiers/TIER1_CONTROLS.md) | `pipeline/benchmark/run_tier1_controls.sh`, `pipeline/benchmark/seam_metrics.py` | [docs/results/tier1_controls.json](results/tier1_controls.json) |
| Tier 2 | [TIER2.md](tiers/TIER2.md) | [pipeline/benchmark/tier2/](../pipeline/benchmark/tier2/) | [docs/results/tier2.json](results/tier2.json) |
| Tier 3 | [TIER3.md](tiers/TIER3.md) | [pipeline/benchmark/tier3/](../pipeline/benchmark/tier3/) | [docs/results/tier3.json](results/tier3.json), `docs/results/tier3_path_revisits_*.tsv` |
| Tier 4 | [TIER4.md](tiers/TIER4.md) | [pipeline/benchmark/tier4/](../pipeline/benchmark/tier4/); stages `tier4-arm`, `tier4-hard` | [docs/results/tier4_runs/](results/tier4_runs/) |
| Tier 5 | [TIER5.md](tiers/TIER5.md) | [pipeline/benchmark/tier5/paralog_cuts.py](../pipeline/benchmark/tier5/paralog_cuts.py); manifests `r17/r22.{sdsplit,ctrl}.tsv` in `pipeline/benchmark/tier4/manifests/`; stage `tier4-cuts` | `docs/results/tier4_runs/tier4_cuts_*.json`, [docs/results/tier5/](results/tier5/) (paralog pairs) |
| Frontier validation | [FRONTIER_PLAN.md](frontier/FRONTIER_PLAN.md), [FRONTIER_E2.md](frontier/FRONTIER_E2.md), [FRONTIER_E1.md](frontier/FRONTIER_E1.md), [FRONTIER_VALIDATION.md](frontier/FRONTIER_VALIDATION.md), [FRONTIER_HELDOUT.md](frontier/FRONTIER_HELDOUT.md), [gate review](frontier/FRONTIER_GATE1_REVIEW.md) | `pipeline/benchmark/frontier/`; stages `frontier-e2`, `frontier-e1b`, `frontier-plant`, `frontier-heldout`, `tier4-hard` with `pathwalk` | `docs/results/frontier_runs/`, `docs/results/tier4_runs/tier4_hard_n6_*_repe1.json` |
| Realistic test 1 | [FRONTIER_REALISTIC.md](frontier/FRONTIER_REALISTIC.md); diagnosis [FRONTIER_GENOTYPING_NEXT.md](frontier/FRONTIER_GENOTYPING_NEXT.md) | `pipeline/benchmark/frontier/realistic.py`, `realistic_shard.sh`; stages `frontier-realistic`, `frontier-diagnose` | `docs/results/frontier_runs/frontier_realistic_{rep1,rep2,combined}.json` |
| Realistic test 2 | [FRONTIER_REALISTIC2.md](frontier/FRONTIER_REALISTIC2.md) | `pipeline/benchmark/frontier/masked_ref.sh`, `select_realistic2.py`, `tier4/haps_realistic2.tsv`; stage `frontier-realistic` with `masked_index=true` | `docs/results/frontier_runs/frontier_realistic_rept2.json` |
| E3 | [FRONTIER_E3.md](frontier/FRONTIER_E3.md) | `pipeline/benchmark/frontier/select_e3.py`, `e3_offdiag.py`, `e3_paf.sh`, `e3_paf_filter.py`, `e3_labels.py`, `e3_mcproj.py`, `e3_analyse.py`, `e3c_compare.py`, `tier4/haps_e3.tsv`, `tier4/haps_e3_labels.tsv`; stages `frontier-e3-gonogo`, `tier4-e3`, `tier4-e3c` | `docs/results/frontier_runs/frontier_e3_gonogo_rep1.json`, `frontier_e3_p95k79_rep1.json`, `frontier_e3_p98k311_rep1.json`, `frontier_e3_p95k79_repspot1.json`, `frontier_e3_plant_rep1.json`, `frontier_e3c_pathwalk_*.json`; `docs/results/tier4_runs/tier4_e3_n40_*.json` |
| E4, E2b, E2c | [FRONTIER_E4.md](frontier/FRONTIER_E4.md) (pre-registered, frozen 2026-12-13) | `pipeline/benchmark/frontier/e4.py`, `e4_analyse.py`, `e2b.py`, `e2c.sh`; stages `keep-artifacts`, `frontier-e4` | `docs/results/frontier_runs/frontier_e4_rep1.json` (result), `frontier_e4_dryrun.json` (pre-freeze dry run) |
| E6 | [FRONTIER_E6.md](frontier/FRONTIER_E6.md) (analysis plan fixed before the runs, run 2026-12-13) | `pipeline/benchmark/frontier/select_e6.py`, `e6.py`, `tier4/haps_e6.tsv`; stages `tier4-e6`, `frontier-e6-compare` | `docs/results/frontier_runs/frontier_e6.json` (result), `docs/results/tier4_runs/tier4_e6_n100_p98k311_rep1.json`, `_rep2.json` |
| Gene benchmark (SMN1/SMN2, CYP2D6) | [FRONTIER_GENE_BENCHMARK.md](frontier/FRONTIER_GENE_BENCHMARK.md) (protocol 0.1, in development; the pilot ran at CYP2D6, short reads cannot tell SMN1 from SMN2, and long reads can without a graph, [result in 32 people](frontier/FRONTIER_SMN_LONG_READS.md#result-in-32-new-people)) | [pipeline/benchmark/frontier/gene_benchmark/](../pipeline/benchmark/frontier/gene_benchmark/); runs on Kaggle or Google Cloud | [docs/results/gene_benchmark/](results/gene_benchmark/) (baseline replay, counts, calibration, export checks, pilot gate, long-read counts, costs, and the SMN main result `smn_long_reads_main.json`) |
| README figures and table | [docs/figures/README.md](figures/README.md) | `scripts/make_readme_figures.py`, `scripts/readme_glance.py` | [docs/figures/source-data/](figures/source-data/) |
| Paper figures | [docs/paper/manuscript.md](paper/manuscript.md) | `scripts/make_paper_figures.py` | [docs/paper/figures/](paper/figures/) |

Each write-up lists the commands it was run with.

## Running the long experiments on GitHub

Long runs go on GitHub Actions from a pushed branch. `.github/workflows/experiment.yml` runs them: open the Actions tab, pick **Experiment**, choose a stage and a branch.

```mermaid
flowchart LR
    D["workflow_dispatch<br/>stage, branch, inputs"] --> F["Fan-out jobs<br/>one per sample, chunk and graph"]
    F --> G["Build and score<br/>pinned PGGB image"]
    G --> S["Summary job"]
    S -->|"claude/ branch"| C["Commit summary JSON<br/>docs/results/tier4_runs/, docs/results/frontier_runs/"]
    S --> A["Artifacts<br/>JSON, TSV, logs"]
```

- **Tier 3** stages (`tier3-e1e2`, `tier3-e4`, `tier3-scaling`) take hours; their JSON, TSV and log outputs come back as an artifact.
- **Tier 4** fans out: stage `tier4-arm` (input `n` = 6, 20 or 40) or `tier4-hard`, with `pggb` = `p90` or `p98` and a replicate label, runs one job per sample, one per chunk and one per graph, and commits a summary JSON to `docs/results/tier4_runs/` when the branch is a `claude/` branch.
- **Tier 5:** stage `tier4-cuts` builds mono, windows0, sdsplit and ctrl for 17q21.31 and 22q11.2 at 6 haplotypes, with the same `pggb` and replicate inputs.
- **Frontier** stages are listed in the table above.

## Real HPRC data on DNAnexus

Real HPRC runs use two applets, `pggb_chunk` and `pggb_baseline`, on instance type `mem3_ssd1_v2_x16`. Operations details are in [docs/methods/DNANEXUS.md](methods/DNANEXUS.md).

```bash
# Inside DNAnexus Cloud Workstation:
cd ~/pangenome-parallel
git pull origin main
bash dnanexus/setup_workstation.sh   # One-time setup
bash dnanexus/run_pipeline.sh --upload  # Full pipeline
```

## haploblocks.org data and the AWS kit

[data.haploblocks.org](https://data.haploblocks.org) splits each 1000 Genomes chromosome (2,548 samples, 5,096 haplotypes) into blocks between recombination hotspots. The sequences are VCF-derived consensus, so they carry few SVs, but many haplotypes in a block are identical. `pipeline/haploblocks/prepare_block.py --dedupe` keeps one copy of each, which on a 4.6 kb chr22 block cut 5,096 haplotypes to 318 sequences and gave the same graph 3.5-5x faster. Blocks this short need `-s 1000` (`config/haploblocks.yaml`); the default `-s 5000` fails below 5 kb. `aws/` holds an AWS Batch (Spot) stack that runs one block per array task; see [aws/README.md](../aws/README.md) for the steps and cost controls.

## Configuration

| Parameter | File | Default | Description |
|-----------|------|---------|-------------|
| target.chromosome | config/pipeline.yaml | chr21 | Target chromosome |
| target.start/end | config/pipeline.yaml | 20000000-21000000 | Smoke interval (0-based half-open) |
| mapping.min_query_coverage | config/pipeline.yaml | 0.90 | Minimum query coverage |
| mapping.min_mapq | config/pipeline.yaml | 20 | Minimum MAPQ |
| parallel.chunk_size_bp | config/pipeline.yaml | 400000 | Chunk size in bp |
| parallel.overlap_bp | config/pipeline.yaml | 50000 | Pairwise overlap between chunks |
| pggb.threads | config/pipeline.yaml | 8 | PGGB thread count |
| pggb.params.transclose_batch | config/pipeline.yaml | 100000000 | seqwish `-B`; must exceed the total input bp (see docs/tiers/TIER2.md) |
| pggb.params.segment_length | config/haploblocks.yaml | 1000 | `-s` for haploblocks.org blocks, which can be under 5 kb |

## Pilot benchmark on DNAnexus (28 August 2026)

| Metric | Value |
|--------|-------|
| Region | GRCh38 chr21:20,000,000–21,000,000 (1,000,000 bp) |
| Haplotypes | 5 (GRCh38 + HG00673/733 paternal+maternal) |
| Baseline nodes | 10,389 |
| Baseline edges | 14,185 |
| Baseline wall time | 327s (5.5 min) on `mem3_ssd1_v2_x16` |
| Parallel wall time | 272s (4.5 min), 1.20× speedup |
| PGGB | commit 4225c6c (ghcr.io build of 2026-07-24; not the v0.6.0 release), pinned `sha256:44f3563c`, -K 19, -k 29 |
| Chunk status | ✅ Rebuilt Nov 2026 with zero-overlap chunks projected onto every haplotype ([Tier 1](tiers/TIER1_CONTROLS.md)) |
| Stitch / Truvari | ✅ Every haplotype path identical to the monolithic build; truvari F1 ≈ 0.998 vs monolithic ([Tier 1](tiers/TIER1_CONTROLS.md), [Tier 2](tiers/TIER2.md)) |

The pilot's own charts are superseded by the [results figures](RESULTS.md) and kept for the record: [results_1.png](pilot/results_1.png) and [results_2.png](pilot/results_2.png), plus four HTML charts.

- [Speed comparison](pilot/speed_comparison.html): monolithic vs. chunked, sequential vs. parallel
- [Speed vs. accuracy](pilot/speed_vs_accuracy.html): F1 against wall time
- [Scaling by sample count](pilot/scaling_by_sample_count.html): projected, O(N²) model
- [Scaling by genome length](pilot/scaling_by_genome_length.html): projected, linear fit to real data
