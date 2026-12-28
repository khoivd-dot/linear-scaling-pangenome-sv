# AGENTS.md

Instructions for coding agents (Claude Code, Codex, Cursor and similar) working in this repository. People should start with [README.md](README.md); the team's git conventions are in [CONTRIBUTING.md](CONTRIBUTING.md).

## What this repository is

A research codebase. It builds PGGB pangenome graphs in parallel chunks, stitches them, and measures the result against monolithic builds and truth sets. The code is the method; the write-ups in `docs/tiers/` and `docs/frontier/` and the data in `docs/results/` are the evidence. Most changes touch one of three layers:

| Layer | Where | Changes usually need |
|---|---|---|
| Method | `pipeline/`, `scripts/run_pggb.py`, `config/` | tests in `tests/`, a note in the matching write-up |
| Experiments | `pipeline/benchmark/<tier or frontier>/`, `.github/workflows/experiment.yml` | a write-up in `docs/tiers/` or `docs/frontier/`, a result JSON in `docs/results/` committed by the workflow |
| Presentation | `README.md`, `docs/RESULTS.md`, `docs/figures/`, `docs/paper/`, `web/` | regenerated outputs, never hand-edited numbers |

## Find things fast

- Which experiment answered which question, with its scripts and result files: the table in [docs/REPRODUCE.md](docs/REPRODUCE.md#where-each-experiment-lives).
- All findings with their figures: [docs/RESULTS.md](docs/RESULTS.md). Folders, component status and test counts: [docs/REPOSITORY.md](docs/REPOSITORY.md).
- All write-ups, grouped and in order: [docs/README.md](docs/README.md).
- Where files go: write-ups in `docs/tiers/` (chunking) or `docs/frontier/` (SD calling and genotyping); result data only in `docs/results/`; generated figures in `docs/figures/` and `docs/paper/figures/`; method notes in `docs/methods/`; superseded plans and audits in `docs/history/`. Keep prose out of `docs/results/` and data out of the write-up folders.
- Result files: `docs/results/tier1_controls.json`, `docs/results/tier2.json`, `docs/results/tier3.json`, `docs/results/tier4_runs/*.json` (Tier 4, Tier 5 and E1 runs), `docs/results/frontier_runs/*.json` (frontier runs). Each GitHub run writes one JSON named after its stage, settings and replicate.
- In a Tier 4 run JSON, `graphs["<region>.<layout>"]` holds `cost` (CPU, wall, peak RSS), `stats`, seam checks and truth scores. In-SD F1 is `truth_a10k.all.sd.f1`; path-walk scores are `truth_pathwalk` and `truth_pathwalk_refill` on the monolithic graph.

## Commands

```bash
pip install pyyaml pytest              # minimum for the test suite
python3 -m pytest -q                   # 983 tests, about a minute; pysam, mappy, samtools and minimap2 enable optional ones
make demo                              # synthetic end-to-end run, no external data
python3 scripts/build_site_results.py  # rebuild web/public/data/results.json after adding results
python3 scripts/make_readme_figures.py # rebuild docs/figures/
python3 scripts/readme_glance.py       # rewrite the results tables in README.md and docs/RESULTS.md
python3 scripts/make_paper_figures.py  # rebuild docs/paper/figures/
```

Anything over about 10 minutes (PGGB builds, truth scoring, PanGenie) runs on GitHub Actions, not locally: push a branch, then dispatch the **Experiment** workflow with a stage. Summaries are committed back to `docs/results/tier4_runs/` or `docs/results/frontier_runs/` when the branch name starts with `claude/`.

## Rules

1. **Numbers come from files.** Every figure, table and README number must trace to a committed result file. Compute numbers in code; do not retype them. If you add a result, regenerate the site data and figures and run the tests (`tests/test_site_results.py` fails on stale site data).
2. **Update the README and its detail pages in the same change.** The README is the short version in plain language. The details are in `docs/RESULTS.md` (findings), `HOW_IT_WORKS.md`, `REPRODUCE.md` (experiment table, configuration), `REPOSITORY.md` (folders, status, tests) and `CHANGES.md`. Pull requests of the gene benchmark are an exception: these pages are updated after they are merged, unless they change a result file that a table reads. `tests/test_readme.py` then fails until `python3 scripts/readme_glance.py` has been run. For everything else: the test count (badge in the README, `docs/REPOSITORY.md`), the findings, the experiment table, the folder list and the configuration must match the code.
3. **Pre-registered tests stay frozen.** `docs/frontier/FRONTIER_REALISTIC*.md` and `docs/frontier/FRONTIER_E3.md` fix their rules before the run. After the freeze, add a Deviations section; never edit rules or thresholds to fit a result.
4. **Replicate before claiming.** Two monolithic PGGB builds of the same input differed by up to 9 nodes and 47 bp in earlier, smaller builds and by 205 nodes and 3.2 kb at 100 haplotypes (E6), so a single-run difference of that size is noise.
5. **Check defaults in code.** Before writing "X's default", read the pinned tool's source or help. PGGB sets no default `vcfbub -a`. Score with `-a 10000`: Tier 3 found that `-a 100000` drops nested sites in collapsed duplications.
6. **Keep big and private data out.** No FASTA, GFA, VCF, BAM or CRAM files, credentials, or personal data in commits. The web data export guards against genomic content; do not bypass it.
7. **Figures follow the journal style** of `scripts/make_readme_figures.py`: Okabe-Ito entity colours shared with the paper figures, 5-7 pt text, units on every axis, no titles inside the art, a generated legend and a source-data CSV per panel, byte-stable output.

## Environment notes

- The pinned PGGB image is pggb commit 4225c6c (ghcr.io build of 2026-07-24). Its `-B 10M` reaches seqwish unparsed; `config/pipeline.yaml` sets `transclose_batch: 100000000` and every runner passes it.
- A standard GitHub runner has 16 GB of memory. Monolithic builds of the 31 Mb chr21 arm at 20 or more haplotypes do not fit.
- `vg deconstruct` on a monolithic graph with collapsed paralogs can nest hundreds of kb of variants under one bubble; filter with `vcfbub -l 0 -a 10000`, not `-a 100000` (see docs/tiers/TIER3.md).
