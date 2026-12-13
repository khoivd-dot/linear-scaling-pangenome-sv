# Documentation index

Write-ups in reading order. Each experiment write-up names its commands, workflow stage and result files. The project overview and headline findings are in the [top-level README](../README.md).

## Method and architecture

| Document | What it covers |
|---|---|
| [METHODS.md](METHODS.md) | Pipeline methods |
| [ARCHITECTURE.md](ARCHITECTURE.md) | Code architecture |
| [STATIC_RESULTS_ARCHITECTURE.md](STATIC_RESULTS_ARCHITECTURE.md) | How results become static site data |
| [DEMO.md](DEMO.md) | Synthetic demo walkthrough |
| [DNANEXUS.md](DNANEXUS.md) | DNAnexus applets and operations |

## Chunking experiments (Tiers)

| Document | Question | Result files |
|---|---|---|
| [RECOMBINATION_CHUNKS.md](RECOMBINATION_CHUNKS.md) | Pilot: hotspot cuts vs fixed 400 kb windows | `recombination_chunks_comparison.json` |
| [TIER1_CONTROLS.md](TIER1_CONTROLS.md) | Overlap or placement? Controls and replicates | `tier1_controls.json` |
| [TIER2.md](TIER2.md) | More haplotypes, harder regions, other recombination maps | `tier2.json` |
| [TIER3.md](TIER3.md) | Truth-set accuracy, duplication-aware chunks, 10 Mb | `tier3.json`, `tier3_path_revisits_*.tsv` |
| [TIER4.md](TIER4.md) | A 31 Mb chromosome arm, 40 haplotypes, GIAB Q100 | `tier4_runs/tier4_{arm,hard}_*.json` |
| [TIER5.md](TIER5.md) | An extra cut between paralogous copies | `tier4_runs/tier4_cuts_*.json`, `tier5/` |

## Frontier: segmental duplications

| Document | Question | Result files |
|---|---|---|
| [FRONTIER_PLAN.md](FRONTIER_PLAN.md) | Research plan | |
| [FRONTIER_E2.md](FRONTIER_E2.md) | Are HPRC release 2's released calls accurate in SDs? | `frontier_runs/` |
| [FRONTIER_E1.md](FRONTIER_E1.md) | Path-walk calling on our graphs and HPRC's graph | `tier4_runs/tier4_hard_n6_*_repe1.json`, `frontier_runs/` |
| [FRONTIER_GATE1_REVIEW.md](FRONTIER_GATE1_REVIEW.md) | Advisor review of E1 and E2 | |
| [FRONTIER_VALIDATION.md](FRONTIER_VALIDATION.md) | SMN copy assignment and planted variants | `frontier_runs/` |
| [FRONTIER_HELDOUT.md](FRONTIER_HELDOUT.md) | PanGenie panels on held-out samples (region reads) | `frontier_runs/` |
| [FRONTIER_HELDOUT_REVIEW.md](FRONTIER_HELDOUT_REVIEW.md) | Advisor review of the held-out test | |
| [FRONTIER_REALISTIC.md](FRONTIER_REALISTIC.md) | Realistic test 1, pre-registered (claim dropped) | `frontier_runs/frontier_realistic_{rep1,rep2,combined}.json` |
| [FRONTIER_GENOTYPING_NEXT.md](FRONTIER_GENOTYPING_NEXT.md) | Why whole-genome genotyping failed, and the fix | `frontier_runs/` |
| [FRONTIER_REALISTIC2.md](FRONTIER_REALISTIC2.md) | Realistic test 2, pre-registered (claim survives) | `frontier_runs/frontier_realistic_rept2.json` |
| [FRONTIER_E3.md](FRONTIER_E3.md) | Orthology filter on alignments, pre-registered; claim dropped | `frontier_runs/frontier_e3_*.json` |
| [upstream/](upstream/) | Draft bug reports for pggb and vcfbub (not posted) | |

## Figures and paper

| Path | Contents |
|---|---|
| [figures/](figures/README.md) | README Figures 1-2 with legends and source data (`scripts/make_readme_figures.py`) |
| [paper/manuscript.md](paper/manuscript.md) | Paper draft, Tiers 1-4 |
| [paper/figures/](paper/figures/) | Paper Figures 1-5 (`scripts/make_paper_figures.py`) |

## Project history and audits

| Document | What it covers |
|---|---|
| [HACKATHON_PLAN.md](HACKATHON_PLAN.md) | Original hackathon task plan |
| [TASK_BREAKDOWN.md](TASK_BREAKDOWN.md) | Team task breakdown |
| [FINAL_INTEGRATION_AUDIT.md](FINAL_INTEGRATION_AUDIT.md) | Integration audit before the demo |
| [FINAL_LOGIC_AUDIT.md](FINAL_LOGIC_AUDIT.md) | Logic audit of static results and the 1 Mb validation |
| [ZERO_EDGE_ROOT_CAUSE.md](ZERO_EDGE_ROOT_CAUSE.md) | Root cause of zero-edge chunk graphs |
