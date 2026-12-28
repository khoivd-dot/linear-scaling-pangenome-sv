# Documentation index

Write-ups in reading order. Each experiment write-up names its commands, workflow stage and result files. The project overview and headline findings are in the [top-level README](../README.md).

## Start here

| Page | What it holds |
|---|---|
| [RESULTS.md](RESULTS.md) | Every finding, figure and failed test, in one table and then part by part |
| [HOW_IT_WORKS.md](HOW_IT_WORKS.md) | The method, from assemblies to a scored graph |
| [REPRODUCE.md](REPRODUCE.md) | Which script and result file belongs to which experiment, how to run it, configuration |
| [REPOSITORY.md](REPOSITORY.md) | Folders, tests, state of each component, website |
| [CHANGES.md](CHANGES.md) | What each merged pull request brought |

## Folders

| Folder | Holds |
|---|---|
| [tiers/](tiers/) | Chunking experiments: the pilot and Tiers 1-5 |
| [frontier/](frontier/) | Calling and genotyping inside segmental duplications, with pre-registrations and advisor reviews |
| [results/](results/) | Result data only (JSON, TSV). Result paths in the tables below are relative to this folder |
| [figures/](figures/README.md), [paper/](paper/) | Generated figures and the manuscript |
| [methods/](methods/) | How the pipeline, site data and DNAnexus runs work |
| [history/](history/) | Hackathon plans, audits and merge notes |
| [pilot/](pilot/) | August 2026 pilot slides and charts |
| [upstream/](upstream/) | Draft bug reports for upstream tools |

A new write-up goes in `tiers/` or `frontier/`; result JSON goes in `results/` (the workflow commits run summaries to `results/tier4_runs/` and `results/frontier_runs/`).

## Methods (`methods/`)

| Document | What it covers |
|---|---|
| [METHODS.md](methods/METHODS.md) | Pipeline methods |
| [ARCHITECTURE.md](methods/ARCHITECTURE.md) | Code architecture |
| [STATIC_RESULTS_ARCHITECTURE.md](methods/STATIC_RESULTS_ARCHITECTURE.md) | How results become static site data |
| [PATHWALK_GUIDE.md](methods/PATHWALK_GUIDE.md) | How to run path-walk calling on your own graph, with a small example, and when not to |
| [DEMO.md](methods/DEMO.md) | Synthetic demo walkthrough |
| [DNANEXUS.md](methods/DNANEXUS.md) | DNAnexus applets and operations |

## Chunking experiments (`tiers/`)

| Document | Question | Result files |
|---|---|---|
| [RECOMBINATION_CHUNKS.md](tiers/RECOMBINATION_CHUNKS.md) | Pilot: hotspot cuts vs fixed 400 kb windows | `recombination_chunks_comparison.json` |
| [TIER1_CONTROLS.md](tiers/TIER1_CONTROLS.md) | Overlap or placement? Controls and replicates | `tier1_controls.json` |
| [TIER2.md](tiers/TIER2.md) | More haplotypes, harder regions, other recombination maps | `tier2.json` |
| [TIER3.md](tiers/TIER3.md) | Truth-set accuracy, duplication-aware chunks, 10 Mb | `tier3.json`, `tier3_path_revisits_*.tsv` |
| [TIER4.md](tiers/TIER4.md) | A 31 Mb chromosome arm, 40 haplotypes, GIAB Q100 | `tier4_runs/tier4_{arm,hard}_*.json` |
| [TIER5.md](tiers/TIER5.md) | An extra cut between paralogous copies | `tier4_runs/tier4_cuts_*.json`, `tier5/` |

## Frontier: segmental duplications (`frontier/`)

| Document | Question | Result files |
|---|---|---|
| [FRONTIER_PLAN.md](frontier/FRONTIER_PLAN.md) | Research plan | |
| [FRONTIER_E2.md](frontier/FRONTIER_E2.md) | Are HPRC release 2's released calls accurate in SDs? | `frontier_runs/` |
| [FRONTIER_E1.md](frontier/FRONTIER_E1.md) | Path-walk calling on our graphs and HPRC's graph | `tier4_runs/tier4_hard_n6_*_repe1.json`, `frontier_runs/` |
| [FRONTIER_GATE1_REVIEW.md](frontier/FRONTIER_GATE1_REVIEW.md) | Advisor review of E1 and E2 | |
| [FRONTIER_VALIDATION.md](frontier/FRONTIER_VALIDATION.md) | SMN copy assignment and planted variants | `frontier_runs/` |
| [FRONTIER_HELDOUT.md](frontier/FRONTIER_HELDOUT.md) | PanGenie panels on held-out samples (region reads) | `frontier_runs/` |
| [FRONTIER_HELDOUT_REVIEW.md](frontier/FRONTIER_HELDOUT_REVIEW.md) | Advisor review of the held-out test | |
| [FRONTIER_REALISTIC.md](frontier/FRONTIER_REALISTIC.md) | Realistic test 1, pre-registered (claim dropped) | `frontier_runs/frontier_realistic_{rep1,rep2,combined}.json` |
| [FRONTIER_GENOTYPING_NEXT.md](frontier/FRONTIER_GENOTYPING_NEXT.md) | Why whole-genome genotyping failed, and the fix | `frontier_runs/` |
| [FRONTIER_REALISTIC2.md](frontier/FRONTIER_REALISTIC2.md) | Realistic test 2, pre-registered (claim survives) | `frontier_runs/frontier_realistic_rept2.json` |
| [FRONTIER_E3.md](frontier/FRONTIER_E3.md) | Orthology filter on alignments, pre-registered; claim dropped. Addendum: path-walk on the chunked arm | `frontier_runs/frontier_e3_*.json`, `frontier_runs/frontier_e3c_pathwalk_*.json` |
| [FRONTIER_E4.md](frontier/FRONTIER_E4.md) | Excess-copy map (E4), released-graph locus consistency (E2b), HPRC partition reconstruction (E2c, not run); pre-registered, frozen and run 2026-12-13: E4 passes narrowly, no gain over the SD annotation | `frontier_runs/frontier_e4_*.json` |
| [FRONTIER_E6.md](frontier/FRONTIER_E6.md) | Cost of 100-haplotype builds at 17q21.31 (monolithic, `-x auto`, chunked), stitch memory, and the reproducibility floor as graph edit distance; analysis plan fixed 2026-12-13 before the runs; run the same day | `tier4_runs/tier4_e6_*.json`, `frontier_runs/frontier_e6.json` |
| [FRONTIER_GENE_BENCHMARK.md](frontier/FRONTIER_GENE_BENCHMARK.md) | Does a recovered variant belong to the reported copy of SMN1/SMN2 or CYP2D6? Protocol 0.1, baseline, job results and plan changes; no accuracy results. The SMN question is on hold | `gene_benchmark/baseline.json`, `audit_22q_*.json` |
| [FRONTIER_GENE_ARMS.md](frontier/FRONTIER_GENE_ARMS.md) | Gene benchmark: does each arm's export still spell the assemblies it came from? Development graphs at 22q11.2, SMN and CYP2D6, no accuracy result | `gene_benchmark/arms_22q.json`, `rebuild_22q.json`, `export_causes.json`, `marker_limits.json` |
| [FRONTIER_GENE_REFERENCE.md](frontier/FRONTIER_GENE_REFERENCE.md) | Gene benchmark: what counts as reference evidence for a gene copy (draft, no label opened) | `gene_benchmark/eligibility.json`, `smn_variant_count.json`, `cyp2d6_variant_count.json`, `person_reference.json`, `smn_gene_markers.json`, `reviewer_practice.json` |
| [FRONTIER_GENE_SCORING.md](frontier/FRONTIER_GENE_SCORING.md) | Gene benchmark: matching and scoring rules (draft, not frozen) | `gene_benchmark/constants_22q_run*.json`, `families_22q_run*.json`, `families_smn_counts_*.json`, `families_cyp2d6_counts_*.json` |
| [FRONTIER_GENE_REGISTRATION.md](frontier/FRONTIER_GENE_REGISTRATION.md) | Gene benchmark: draft registration for the SMN question, with what is still open. Not registered, on hold | none |
| [FRONTIER_GENE_PILOT_GATE.md](frontier/FRONTIER_GENE_PILOT_GATE.md) | Gene benchmark: how the pilot is judged, written before its first call, and its result at CYP2D6. Cutoffs not approved | `frontier/FRONTIER_GENE_DECISIONS.csv`, `gene_benchmark/readout_rule_cyp2d6.json`, `pilot_gate_cyp2d6.json` |
| [FRONTIER_GENE_LONG_READS_DATA.md](frontier/FRONTIER_GENE_LONG_READS_DATA.md) | Gene benchmark: which public long reads did not help build the reference assemblies, for how many people, and what that means for the reference (draft) | `gene_benchmark/long_read_sets.json` |
| [FRONTIER_GENE_LONG_READS_ARMS.md](frontier/FRONTIER_GENE_LONG_READS_ARMS.md) | Gene benchmark: how many SMN variants a long molecule can place on its gene, and what a graph still adds: almost nothing with the longest reads (design, no read opened) | `gene_benchmark/molecule_reach.json` |
| [FRONTIER_GENE_LONG_READS_SCORING.md](frontier/FRONTIER_GENE_LONG_READS_SCORING.md) | Gene benchmark: scoring, study size and pilot rules for SMN with long reads (rules written before any long read was opened; recommends against the path-walk comparison) | none |
| [FRONTIER_DUPLICATED_REGIONS.md](frontier/FRONTIER_DUPLICATED_REGIONS.md) | Which duplicated regions of the genome short reads can test at all, from the reference alone, the regions drawn for a study, and its sketch (draft) | `region_screen.json` |
| [FRONTIER_DUPLICATED_REGIONS_PEOPLE.md](frontier/FRONTIER_DUPLICATED_REGIONS_PEOPLE.md) | 137 new people who can be test people, and which other tools have already seen them (from names and ID lists; no assembly opened) | `gene_benchmark/release3_people.json` |
| [FRONTIER_DUPLICATED_REGIONS_PANELS.md](frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md) | Which of the drawn regions the panel people's assemblies can carry, how the four PanGenie panels are made, and how faithful and costly they were in three development regions and in all 62 of the main test | `region_people.json`, `region_people_all.json`, `region_panels_development.json`, `region_panels_main.json`, `region_main_regions.json` |
| [FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md](frontier/FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md) | PanGenie on ten people already used, in the three development regions: the rule that picks path-walk's version, written before any read was opened, and what a person costs; how the main run of 25 people went | `region_genotypes_development.json`, `region_genotypes_main.json`, `region_truths_compared.json` |
| [FRONTIER_DUPLICATED_REGIONS_SCORING.md](frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md) | How the duplicated-regions study is scored: path-walk against HPRC's route first, then against the standard export, in 60 random regions (written before any read of the test people was opened), with the trial scores of ten people | `region_study_size.json`, `region_scores_development.json` |
| [FRONTIER_DUPLICATED_REGIONS_RESULT.md](frontier/FRONTIER_DUPLICATED_REGIONS_RESULT.md) | **The result of the main test, 60 random regions and 25 new people:** not settled against HPRC's route, no gain shown over the standard export, and a lead why path-walk loses in a few regions | `region_scores_main.json` |
| [FRONTIER_DUPLICATED_REGIONS_TOOLS.md](frontier/FRONTIER_DUPLICATED_REGIONS_TOOLS.md) | What the other tools (Locityper, Parascopy, ctyper) cost on people already used, how each names the gene copy, and how each runs in the main test. No accuracy | `region_tool_locityper.json`, `region_tool_parascopy.json`, `region_tool_ctyper.json`, `gene_benchmark/tool_costs.json` |
| [FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md](frontier/FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md) | How Locityper and ctyper do on the genes, against path-walk, in the 25 people of the main test: more changes on the right copy when path-walk uses its quality limit, no clear difference when it doesn't, and more wrong findings, clearly so for Locityper. Parascopy is still to come | `region_tools_genes_main.json`, `region_tools_genes_ctyper.json` |
| [FRONTIER_DUPLICATED_REGIONS_SITES.md](frontier/FRONTIER_DUPLICATED_REGIONS_SITES.md) | Trial on ten people already used: does path-walk gain if rare long deletions no longer join the small sites under them? It gains 10.1 points of F1 on average in 21 regions picked for it, and HPRC's panel gains 3.6 from the same step. No claim about other regions or people | `region_cut_regions.json`, `region_cut_development.json` |
| [FRONTIER_DUPLICATED_REGIONS_JOINED.md](frontier/FRONTIER_DUPLICATED_REGIONS_JOINED.md) | The trial above again with its two files joined into one: not taken, because it repairs one region and costs another 6.9 points | `region_joined_development.json` |
| [FRONTIER_DUPLICATED_REGIONS_MISSING.md](frontier/FRONTIER_DUPLICATED_REGIONS_MISSING.md) | Trial on ten people already used: how much F1 does the limit of 20% missing genotypes cost the standard export? Open: 0.88 points on average, with an interval that reaches just below zero, and all of it in five of 19 regions | `region_missing_regions.json`, `region_missing_development.json` |
| [FRONTIER_DUPLICATED_REGIONS_NEW_TEST.md](frontier/FRONTIER_DUPLICATED_REGIONS_NEW_TEST.md) | Design of a test on 75 unused regions and 25 unused people: is path-walk as good as HPRC's route when both get the step for smaller sites? Approved on 28 December 2026, with rules fixed before the first panel | `region_new_test_size.json`, `region_new_test_regions.json` |
| [FRONTIER_DUPLICATED_REGIONS_HAPLOTYPES.md](frontier/FRONTIER_DUPLICATED_REGIONS_HAPLOTYPES.md) | Should each person get the panel haplotypes closest to theirs? Answered from saved genotypes: not worth a run, because 9% of the true single-base changes are in no haplotype of the panel at all | `region_words_development.json` |
| [FRONTIER_DUPLICATED_REGIONS_LARGER_PANEL.md](frontier/FRONTIER_DUPLICATED_REGIONS_LARGER_PANEL.md) | Would panels of 100 haplotypes hold more of a person's changes than 40? Yes by a count without reads: the share that none has falls from 5.26% to 2.84%. Nothing about genotypes | `region_larger_development.json` |
| [FRONTIER_DUPLICATED_REGIONS_AGREEMENT.md](frontier/FRONTIER_DUPLICATED_REGIONS_AGREEMENT.md) | Rules for a count in nine people used before: is a change that ctyper and path-walk both report more reliable? Nothing counted yet | none |
| [FRONTIER_DUPLICATED_REGIONS_CLUSTER.md](frontier/FRONTIER_DUPLICATED_REGIONS_CLUSTER.md) | Trial on three development regions and ten people already used: is one standard `vg` command as good as path-walk? The answer is open, with no recommendation for or against it | `region_cluster_development.json` |
| [FRONTIER_SMN_LONG_READS_ALONE.md](frontier/FRONTIER_SMN_LONG_READS_ALONE.md) | How many SMN variants long reads alone find on the right gene: question, scoring and stopping rules (draft, written before any long read was opened) | none |
| [FRONTIER_SMN_LONG_READS.md](frontier/FRONTIER_SMN_LONG_READS.md) | The same study: what published work already shows, how the development person was chosen, the steps from public files to variants per gene, the error rates on people already used, and **the result in 32 new people** | `gene_benchmark/smn_long_reads_cost.json`, `smn_long_reads_development.json`, `smn_long_reads_check.json`, `smn_long_reads_main.json` |
| [FRONTIER_GENE_PAIRS.md](frontier/FRONTIER_GENE_PAIRS.md) | Can the SMN method serve other genes with a near-identical copy? The candidates, one naming rule for all, the count on assemblies that picks eight genes, and two comparisons on twelve development people: four genes within the limits at once, four after a repair, and *GBA1* still doubtful | `gene_benchmark/gene_pairs_count.json`, `gene_pairs_reads_first.json`, `gene_pairs_reads_second.json` |
| [FRONTIER_GENE_PAIRS_NEW_PEOPLE.md](frontier/FRONTIER_GENE_PAIRS_NEW_PEOPLE.md) | Rules for one test of seven of these genes in the 32 people of the SMN study. Approved on 28 December 2026; the people are read once | none |
| [FRONTIER_LITERATURE.md](frontier/FRONTIER_LITERATURE.md) | Literature and data check of 24 December 2026: recent papers, competing tools with licences, and new public people outside Release 2 | none |
| [upstream/](upstream/) | Draft bug reports for pggb and vcfbub (not posted) | |

## Figures and paper

| Path | Contents |
|---|---|
| [figures/](figures/README.md) | The plain pictures of the README and all figures of RESULTS.md, with legends and source data (`scripts/make_readme_figures.py`) |
| [paper/manuscript.md](paper/manuscript.md) | Paper draft (all tiers and frontier experiments), with its [evidence ledger](paper/paper-ledger.md) and [verified references](paper/references-verified.md) |
| [history/manuscript-2026-11-28.md](history/manuscript-2026-11-28.md) | Earlier paper draft, Tiers 1-4 |
| [paper/figures/](paper/figures/) | Paper Figures 1-5 (`scripts/make_paper_figures.py`) |
| [pilot/](pilot/) | Pilot methods slides, decks and the August HTML charts |

## Project history and audits (`history/`)

| Document | What it covers |
|---|---|
| [HACKATHON_PLAN.md](history/HACKATHON_PLAN.md) | Original hackathon task plan |
| [TASK_BREAKDOWN.md](history/TASK_BREAKDOWN.md) | Team task breakdown |
| [FINAL_INTEGRATION_AUDIT.md](history/FINAL_INTEGRATION_AUDIT.md) | Integration audit before the demo |
| [FINAL_LOGIC_AUDIT.md](history/FINAL_LOGIC_AUDIT.md) | Logic audit of static results and the 1 Mb validation |
| [ZERO_EDGE_ROOT_CAUSE.md](history/ZERO_EDGE_ROOT_CAUSE.md) | Root cause of zero-edge chunk graphs |
| [MERGE_NOTES.md](history/MERGE_NOTES.md) | Notes for integrating the hackathon branches (`gfa.py` W-line parser) |

## Moved on 2026-12-13

Before this date every write-up and result file sat directly in `docs/`, and the pilot slides were in `slides/` at the top level. Old links map as follows:

| Old path | New path |
|---|---|
| `docs/TIER*.md`, `docs/RECOMBINATION_CHUNKS.md` | `docs/tiers/` |
| `docs/FRONTIER_*.md` | `docs/frontier/` |
| `docs/*.json`, `docs/*.tsv`, `docs/tier4_runs/`, `docs/frontier_runs/`, `docs/tier5/` | `docs/results/` |
| `docs/METHODS.md`, `ARCHITECTURE.md`, `STATIC_RESULTS_ARCHITECTURE.md`, `DEMO.md`, `DNANEXUS.md` | `docs/methods/` |
| `docs/HACKATHON_PLAN.md`, `TASK_BREAKDOWN.md`, `FINAL_*_AUDIT.md`, `ZERO_EDGE_ROOT_CAUSE.md`, `MERGE_NOTES.md` | `docs/history/` |
| `slides/`, `pilot_pipeline.pptx` | `docs/pilot/` (the three screenshots are now `methods-slide-1.png` to `-3.png`) |

Result JSON written before the move can still name old paths inside its fields; those are records of the run and were left as they are.
