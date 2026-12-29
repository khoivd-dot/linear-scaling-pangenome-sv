# Repository guide

Where files are, what works, and how the website is built. The short version is the [top-level README](../README.md), which also explains the [words used here](../README.md#words-used-here).

- [Folders](#folders)
- [Tests](#tests)
- [State of each component](#state-of-each-component)
- [Website](#website)

## Folders

```mermaid
flowchart LR
    root(("repo")) --> cfg["config/<br/>pipeline YAML"]
    root --> pipe["pipeline/<br/>the method"]
    root --> scr["scripts/<br/>runners, figures, site data"]
    root --> docs["docs/"]
    root --> tests["tests/<br/>pytest suite"]
    root --> web["web/<br/>Next.js site"]
    root --> ops["dnanexus/, aws/,<br/>.github/workflows/"]
    pipe --> p1["prepare/ parallel/ baseline/<br/>merge/ linear/ export/"]
    pipe --> p2["benchmark/<br/>tier2-5, frontier"]
    docs --> d1["tiers/<br/>pilot and Tier 1-5 write-ups"]
    docs --> d2["frontier/<br/>SD calling and genotyping write-ups"]
    docs --> d3["results/<br/>result JSON and TSV, one JSON per GitHub run"]
    docs --> d4["figures/, paper/<br/>generated figures, manuscript"]
    docs --> d5["methods/, history/,<br/>pilot/, upstream/"]
```

| Path | What it holds |
|------|---------------|
| `config/` | Pipeline configuration (`pipeline.yaml`, `haploblocks.yaml`) |
| `pipeline/prepare/` | `map_chromosome.py` (minimap2 interval mapping), `faidx_utils.py` (samtools interval extraction), `prepare_sequences.py` (multi-FASTA builder), `project_chunks.py` (projects reference cuts onto each haplotype) |
| `pipeline/parallel/` | `make_chunks.py` (overlapping chunks), `build_all_chunks.py` (chunk FASTA builder), `hotspot_chunks.py` (zero-overlap chunks cut at recombination hotspots) |
| `pipeline/baseline/build_baseline.sh` | Monolithic PGGB via Docker |
| `pipeline/merge/` | `gfa.py` (GFA data model, core library), `merge_graphs.py` (merge strategies) |
| `pipeline/linear/` | dipcall and SVIM-asm linear-reference SV calls |
| `pipeline/benchmark/` | Stats, path comparison and reports; `compare_chunking.py` (topology, paths, variants), `seam_metrics.py` (extra sequence and errors by distance to a cut) |
| `pipeline/benchmark/tier2/` … `tier5/` | Per-tier kits: scaling and hard regions (tier2); truth set, scoring, SD groups, 10 Mb and replicates (tier3); chr21 arm and HG002/GIAB kit with manifests, projection, fan-out build and scoring (tier4); paralog-split cuts (tier5) |
| `pipeline/benchmark/frontier/` | Path-walk caller, planted variants, held-out and realistic PanGenie tests, E3 filters and analysis, E4 map and analysis, E2b locus consistency, E2c partition script |
| `pipeline/benchmark/frontier/gene_benchmark/` | SMN1/SMN2 and CYP2D6 benchmark: shared names and row contracts (`schema.py`), cost ceiling (`budget.py`), eligibility and reference rules (`eligibility.py`, `anchors.py`, `reference.py`, `release3_people.py`), arms, copy readout and pilot (`arms.py`, `copy_evidence.py`, `locus_pilot.sh`), the long-read count at SMN (`molecule_reach.py`) and SMN from long reads alone (`smn_long_reads.py`, `smn_long_reads_result.py`), the same question at other genes with near-identical copies (`gene_pairs.py`, `gene_pairs_reads.py`, and `gene_pairs_new_people.py` for a test in new people), specialist callers (`smn.py`, `cyp2d6.py`), scoring (`bundle.py`, `match.py`, `score.py`, `check_results.py`, `calibrate.py`) |
| `pipeline/benchmark/frontier/region_screen/`, `region_score.py`, `region_calls.py`, `region_genes.py`, `region_new_test_size.py`, `region_new_test_draw.py` | Study of duplicated regions with short reads: the reference-only screen (`region_screen.py`, `unique_words.c`), the check on the panel people's assemblies (`region_people.py`), the four panels (`region_panels.sh`, `region_panels.py`), genotyping of the development people and the cost forecast (`region_genotypes.sh`, `region_genotypes.py`), the trial of one standard `vg` command (`region_cluster.py`), the trial of smaller sites (`region_cut.py`, `region_cut_score.py` for its answer, and `region_joined.py`, which joins its two files), the trial without the limit on missing genotypes (`region_missing.py`), Locityper with this project's panel (`region_locityper.sh`, `region_locityper.py`), Parascopy (`region_parascopy.sh`, `region_parascopy.py`, and `quick_logsumexp.py`, a faster sum for it) and ctyper (`region_ctyper.py`), stretches that Flagger marks as doubtful (`region_flagged.py`), how much a score depends on the truth (`region_truths.py`), genotypes turned back into sequence and scored (`region_calls.py`), the table by gene (`region_genes.py`), scoring and study size (`region_score.py`), the size, the regions, the panels and the scores of the new test (`region_new_test_size.py`, `region_new_test_draw.py`, `region_new_test.py`, `region_new_test_score.py`), whether two agreeing methods are more reliable (`region_agree.py`), which changes no panel haplotype holds (`region_words.py`), and what a larger panel would add (`region_larger.py`) |
| `pipeline/export/` | `build_web_dataset.py` (GFA → bounded web JSON) and web-data helpers |
| `pipeline/haploblocks/prepare_block.py` | haploblocks.org block → PanSN FASTA, optional dedupe |
| `scripts/` | `run_pggb.py` (canonical PGGB runner, reads config), `fetch_hprc_index.py` (official HPRC release 2 index), `download_hprc.py` (download with gzip validation), `prepare_reference.sh` (GRCh38 chr21 from DNAnexus/NCBI), `setup_demo.py` (synthetic end-to-end demo), `check_environment.sh` (tiered environment checker), `build_site_results.py`, `make_readme_figures.py` (figures of the README and `docs/RESULTS.md`), `readme_glance.py` (their results tables), `make_paper_figures.py` |
| `.github/workflows/experiment.yml` | Long benchmark runs on GitHub runners (manual dispatch) |
| `dnanexus/` | Applets `pggb_chunk` and `pggb_baseline`; `run_pipeline.sh` (master orchestrator), `run_parallel_chunks.sh`, `stage_inputs.sh`, `setup_workstation.sh` |
| `aws/` | AWS Batch kit for haploblocks.org blocks |
| `web/` | Next.js + React + TypeScript site |
| `docs/RESULTS.md`, `HOW_IT_WORKS.md`, `REPRODUCE.md`, `REPOSITORY.md`, `CHANGES.md` | The long parts of the README: findings, method, experiments, this guide, all changes |
| `docs/README.md` | Index of every write-up, with its question and result files |
| `docs/tiers/` | Pilot and Tier 1-5 write-ups (`RECOMBINATION_CHUNKS.md`, `TIER1_CONTROLS.md`, `TIER2.md` … `TIER5.md`) |
| `docs/frontier/` | Frontier write-ups, pre-registrations and advisor reviews (`FRONTIER_*.md`) |
| `docs/results/` | Result data: `tier1_controls.json`, `tier2.json`, `tier3.json`, `tier3_path_revisits_*.tsv`, `recombination_chunks_comparison.json`, `tier4_runs/` and `frontier_runs/` (one JSON per GitHub run, committed by the workflow), `tier5/` (paralog pairs), `gene_benchmark/` (baseline replay, archive digests, eligibility and variant counts, scoring calibration, export checks, the CYP2D6 pilot gate, the long-read counts for SMN, the measured cost of reading SMN and of ctyper, and what long reads found at SMN in development people, in the check and in the 32 people of the main run, and at eight other genes before and after a repair), `region_screen.json`, `region_people.json`, `region_people_all.json`, `region_main_regions.json`, `region_truths_compared.json`, `region_panels_development.json`, `region_panels_main.json`, `region_genotypes_development.json`, `region_genotypes_main.json`, `region_scores_development.json`, `region_scores_main.json`, `region_cluster_development.json`, `region_panels_dropped_sites.json`, `region_cut_regions.json`, `region_cut_development.json`, `region_further_regions.json`, `region_people_further.json`, `region_missing_regions.json`, `region_missing_development.json`, `region_joined_development.json`, `region_new_test_size.json`, `region_new_test_regions.json`, `region_new_test_panels.json`, `region_words_development.json`, `region_larger_development.json`, `region_tool_locityper.json`, `region_tool_parascopy.json`, `region_tool_ctyper.json`, `region_tools_genes_main.json`, `region_tools_genes_ctyper.json` and `region_study_size.json` (duplicated regions that short reads can test, which of them assemblies cross, the final list, how far two ways of making the truth agree, how faithful and costly the panels are, what genotyping ten people cost, whether the genotypes of the main test are complete, how the panels score on them and in the main test, how one standard `vg` command does, which sites are dropped for missing genotypes, the regions of two trials, the results of three, the size and the regions of a proposed new test, what no panel haplotype holds, further regions that a new test could use and which of them assemblies cross, what Locityper, Parascopy and ctyper need, how Locityper does on the genes of the main test, and how many regions a study needs) |
| `docs/figures/` | README figures, legends and source data (generated) |
| `docs/paper/` | Manuscript source and generated draft, evidence ledger scripts, verified references, figures |
| `docs/methods/` | Methods, architecture, static-results architecture, demo walkthrough, guide to running path-walk on your own graph, DNAnexus operations |
| `docs/history/` | Hackathon plan, task breakdown, audits, zero-edge root cause, merge notes |
| `docs/pilot/` | Pilot slides, decks and charts (August 2026) |
| `docs/upstream/` | Draft bug reports for pggb and vcfbub (not posted) |
| `tests/` | 992 pytest tests |

## Tests

`python3 -m pytest -q` reports 975 passed, 17 skipped (2026-12-29, cloud container with pysam and mappy installed; two skips need samtools, six need minimap2, five need both, two need igzip, one needs rtg and one needs scipy). Without pysam and mappy, 825 pass and 58 skip.

## State of each component

| Component | Status | Notes |
|-----------|--------|-------|
| GFA data model | ✅ | Header, Segment, Link, Path, Walk (official W-line, no step_count) |
| GFA parser | ✅ | Parse, dump, roundtrip, file I/O |
| Chunking | ✅ | Overlapping chunks, configurable pairwise overlap; zero-overlap hotspot chunks (`hotspot_chunks.py`) |
| Per-haplotype cut projection | ✅ | `project_chunks.py`: chained minimap2 alignment, same cut on every haplotype |
| Merge (disjoint union) | ✅ | Namespace-safe concatenation, diagnostic only |
| Overlap-aware stitch | ✅ | `overlap_aware_stitch()`; `make demo` EQUIVALENT, 5 components |
| Synthetic demo | ✅ | `make demo` generates full vertical slice |
| Tests | ✅ | GFA, chunking, merge (`tests/test_merge.py`), PGGB config, web dataset export, interval mapping, W-line, provenance, graph stats, hotspot chunks, cut projection, touching-chunk stitch, haploblocks, Tier 4 manifests and projection, site results, path-walk calling, planted variants, held-out and realistic tests, E3 filters, E4 map and tests, E2b locus consistency, E6 edit-distance parsing, gene benchmark contracts, scoring, arms, long-read reach and cost ceiling, SMN from long reads, region screen, panels, genotypes, Locityper, gene table and scoring, the local build, workflow and cloud scripts, README table and links |
| Web explorer | ✅ Interactive | Cytoscape.js graph, sample/haplotype selector, inspector, 4 tabs, real JSON loading |
| Web dataset export | ✅ | `pipeline/export/build_web_dataset.py`: GFA → bounded compact JSON (no sequences) |
| Web JSON guard | ✅ | `guard_no_genomic()` blocks GFA/FASTA/VCF/BAM/CRAM; `WEB_MAX_FILE_MB` size guard |
| DNAnexus applets | ✅ Built | `pggb_chunk` + `pggb_baseline`, instance `mem3_ssd1_v2_x16` |
| DNAnexus dry-run | ✅ | 3 chunks validated, FATAL checks verified |
| Graph statistics | ✅ | Full topology, comparison, TSV export |
| Environment checker | ✅ | Pipeline-tiered: REQUIRED / CONTAINER / WEB_OPTIONAL |
| Stitch boundary validation | ✅ | `results/merge/boundary_report.tsv`; per-haplotype PASS/FAIL |
| Equivalence validation | ✅ | `make demo` EQUIVALENT; 1 Mb HPRC windowed stitch EQUIVALENT; independent zero-overlap chunk builds on HPRC chr21:20-21 Mb keep every haplotype path identical to monolithic ([Tier 1](tiers/TIER1_CONTROLS.md)) |
| Variant comparison | ✅ | `vg deconstruct` + truvari; F1 ≈ 0.998 vs monolithic ([Tier 1](tiers/TIER1_CONTROLS.md), [Tier 2](tiers/TIER2.md)); truth-set scoring in [Tier 3](tiers/TIER3.md) and [Tier 4](tiers/TIER4.md) |
| Results figures | ✅ | `scripts/make_readme_figures.py` → `docs/figures/` (plain pictures, Figures 1-18, legends, source data); `scripts/readme_glance.py` → results tables |
| E3 | ✅ Done (negative) | Claim dropped; results and two deviations in [FRONTIER_E3.md](frontier/FRONTIER_E3.md) |
| E4, E2b, E2c | ✅ Done | E4 passes narrowly (AUC 0.710) but does not separate from the SD annotation; E2b finds two thirds of SD node sequence placed at two or more GRCh38 loci; E2c not run ([FRONTIER_E4.md](frontier/FRONTIER_E4.md)) |
| E6 | ✅ Done | 100 haplotypes at 17q21.31: `-x auto` halves CPU time at no F1 cost beyond noise but saves no memory; chunking cuts peak memory to 0.39; replicate builds differ by 880 (mono) and 300 (chunked) node-boundary edits per Mb, layouts by about 6,400 ([FRONTIER_E6.md](frontier/FRONTIER_E6.md)) |
| Gene benchmark | 🟡 In development | CYP2D6 pilot scored on four people; path-walk at SMN closed, since long reads need no graph there; SMN with long reads has its main result in 32 new people; the same method at eight other genes was compared twice in people already used, before and after a repair, and rules for a test in new people are written; the main test of duplicated regions is scored, and whether path-walk is no worse than HPRC's route is not settled; nothing registered ([FRONTIER_GENE_BENCHMARK.md](frontier/FRONTIER_GENE_BENCHMARK.md)) |
| Paper | 🟡 Draft, not ready | Target: one Research article for Genome Biology, bioRxiv preprint first. Draft revised and reviewed once ([manuscript.md](paper/manuscript.md)). Still owed: final figures, Additional file 1, path-walk method details, archived release DOI, venue formatting, and the authors' declarations (affiliations, funding, competing interests, contributions, AI-use wording); 12 `[MISSING]` items in all ([verification-report.md](paper/verification-report.md)) |

## Website

The [live site](https://khoivd-dot.github.io/linear-scaling-pangenome-sv/) shows the 1 Mb region in four tabs, below the results charts:

| Tab | Content |
|-----|---------|
| Explore | Interactive Cytoscape graph with color-coded shared/unique DNA |
| Compare | How much of the graph two people's paths share, counted over the whole paths |
| Chunks | 3 chunks of 333 kb without overlap |
| Graph numbers | Built in one go: 10,400 nodes, 14,201 edges. Stitched from the 3 chunks: 10,393 nodes, 14,190 edges |

The site is a Next.js 16 + React 19 + TypeScript app and needs Node.js 20.9 or newer. Since November 2026 it presents the Tier 1-4 results first: a genome-browser hero of the 31 Mb chr21 arm (29 chunks, peak memory chunked vs monolithic), Tier 4 cost and accuracy charts, the hard-region results at `-p 98`, the cut-placement controls, then the Cytoscape.js graph explorer. Design notes: `web/DESIGN.md`.

```bash
cd web
npm ci          # install dependencies
npm run dev     # start dev server at http://localhost:3000
npm run build   # production build
```

### Data architecture

The site reads two kinds of static JSON. Neither holds sequences, and both are built offline.

```mermaid
flowchart TD
    subgraph results["Results pages"]
        R1["docs/results/tier*.json<br/>docs/results/recombination_chunks_comparison.json<br/>docs/results/tier4_runs/*.json"] --> R2["scripts/build_site_results.py"]
        R2 --> R3["web/public/data/results.json"]
        R3 -.->|"stale file fails"| R4["tests/test_site_results.py"]
    end
    subgraph explorer["Graph explorer"]
        G1["DNAnexus or local GFA results<br/>(offline, never sent to the browser)"] --> G2["pipeline/export/build_web_dataset.py<br/>bounded compact JSON, no GFA/FASTA/VCF"]
        G2 --> G3["results/web/<br/>manifest.json, overview.json, graphs/"]
        G3 --> G4["scripts/sync_web_results.py<br/>genomic-content and size guards"]
        G4 --> G5["web/public/data/"]
    end
    R3 --> N["Next.js + Cytoscape.js site"]
    G5 --> N
```

- Every number on the results pages comes from `web/public/data/results.json`. Rerun `python3 scripts/build_site_results.py` after adding results; `tests/test_site_results.py` fails if the file is stale.
- `manifest.json`: sample/haplotype discovery, pipeline status, graph metrics.
- `overview.json`: chunk coordinate windows.
- `graphs/<graph>/<sample>_<hap>.json`: bounded per-haplotype subgraph (selected path + one-hop branches). It holds node ids, lengths, degree, and path/reference membership only, with no nucleotide sequences.

### Sample selection

Select a sample (GRCh38, HG00673, HG00733) and haplotype (reference / paternal / maternal). Each selection lazy-loads only its compact JSON. The explorer supports graph selection (Baseline vs Merged), zoom/pan, fit/reset, node search, a node/edge inspector, and reference/branch highlighting.

### Deploy

A push to main that changes the website publishes it on [GitHub Pages](https://khoivd-dot.github.io/linear-scaling-pangenome-sv/). For a copy on Vercel:

```bash
cd web
npx vercel --prod
```

Only static compact JSON is served; no DNAnexus credentials or raw genomics files reach the browser.
