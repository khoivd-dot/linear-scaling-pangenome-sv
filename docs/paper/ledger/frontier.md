# Evidence ledger: frontier E3, E4/E2b, E6

Source: git working tree only. Table below is the verbatim output of `python3 docs/paper/ledger/frontier.py` (run from the repo root; stdlib only); regenerate it, do not edit numbers by hand. Write-ups: `docs/frontier/FRONTIER_E3.md`, `FRONTIER_E4.md`, `FRONTIER_E6.md`; README rows 102-104, 125-135, 238-240, 440-442. No number here is user-reported; every data file was opened and hashed (section 1, end). Recomputed verdicts match the JSON verdict fields (E3 rules 1-6 and verdict, E4 rules 1-5, E6 per-caller readings).

## 1. Table

## Numbers

| N-id | value | unit | what it is | source file + key path or computation |
|---|---|---|---|---|
| N-F001 | 6.6 | % of aligned bp | E3 go/no-go: off-diagonal alignment share at D=100 kb, 17q21.31, wfmash-only, -p 95 -s 10000, 40 haplotypes + GRCh38, 1 run (rule: <1% means redesign) | docs/results/frontier_runs/frontier_e3_gonogo_rep1.json offdiag_bp_d100000 / aligned_bp (stored: ["go_no_go"]["share"]=D100) |
| N-F002 | 6.6 | % of aligned bp | E3 go/no-go: off-diagonal alignment share at D=25 kb, 17q21.31, wfmash-only, -p 95 -s 10000, 40 haplotypes + GRCh38, 1 run (rule: <1% means redesign) | docs/results/frontier_runs/frontier_e3_gonogo_rep1.json offdiag_bp_d25000 / aligned_bp (stored: ["go_no_go"]["share"]=D100) |
| N-F003 | 2.55 | % of aligned bp | E3 go/no-go: off-diagonal alignment share at D=400 kb, 17q21.31, wfmash-only, -p 95 -s 10000, 40 haplotypes + GRCh38, 1 run (rule: <1% means redesign) | docs/results/frontier_runs/frontier_e3_gonogo_rep1.json offdiag_bp_d400000 / aligned_bp (stored: ["go_no_go"]["share"]=D100) |
| N-F004 | 1576 | records | E3 go/no-go: alignment records off-diagonal at D=100 kb (696 at 400 kb) | docs/results/frontier_runs/frontier_e3_gonogo_rep1.json offdiag_records_d100000 |
| N-F005 | 10.5 | % of aligned bp | E3 go/no-go: aligned bp with no projection through minimap2 chains (kept by arm F) | docs/results/frontier_runs/frontier_e3_gonogo_rep1.json unprojected_bp / aligned_bp |
| N-F006 | 0.0043 | F1 (F minus M) | E3 rule 1: median paired in-SD F1 gain, orthology filter F minus monolithic M, path-walk --refill-ends, 17q21.31, -p 95 -k 79, 40 haplotypes, rep 1 (rule: >= 0.05) | tier4_e3_n40_p95k79_rep1.json ["graphs"]["r17.F"/"r17.mono"]["truth_pathwalk_refill"]["per_hap"][h]["all"]["f1_sd"]; median of F-M; stored: frontier_e3_p95k79_rep1.json ["arms"]["r17.F"]["pathwalk_refill.f1_sd"]["median"] |
| N-F007 | [+0.0016, +0.0054] | F1 | E3 rule 2: 95% people-bootstrap CI of that median (10,000 draws, seed 42; rule: lower bound > 0) | recomputed bootstrap; stored ["arms"]["r17.F"]["pathwalk_refill.f1_sd"]["ci95_median"] |
| N-F008 | 0.0033 | F1 | E3: mean paired in-SD F1 gain F minus M, same setting (write-up +0.0033) | mean of per-haplotype F-M |
| N-F009 | [+0.0017, +0.0049] | F1 | E3: 95% bootstrap CI of the mean gain (write-up [+0.0017, +0.0049]) | recomputed; stored ["ci95_mean"] |
| N-F010 | 0.0039 | F1 | E3: median paired in-SD gain F minus M, H1 haplotypes only (n=36), 17q21.31, -p 95 -k 79 | pipeline/benchmark/tier4/haps_e3_labels.tsv labels x per-haplotype F-M |
| N-F011 | 0.0046 | F1 | E3: median paired in-SD gain F minus M, H2 haplotypes only (n=4), 17q21.31, -p 95 -k 79 | pipeline/benchmark/tier4/haps_e3_labels.tsv labels x per-haplotype F-M |
| N-F012 | 0.0062 | F1 (F minus M) | E3 rule 3: spot-check median in-SD gain F minus M, second wfmash run, 17q21.31, -p 95 -k 79, 40 haplotypes (rule: >= 0.035) | tier4_e3_n40_p95k79_repspot1.json ["graphs"]["r17.F"/"r17.mono"]["truth_pathwalk_refill"]; stored frontier_e3_p95k79_rep1.json ["spot"]["median"] |
| N-F013 | 500 | variants | E3 rule 4: planted variants accepted, 17q21.31 -p 95 -k 79 (400 SNV, 80 indel, 20 SV; rule: >= 200) | docs/results/frontier_runs/frontier_e3_plant_rep1.json ["planted"], ["by_type"] |
| N-F014 | right 489, wrong 1, missed 10 | variants | E3 rule 4: planted variants by outcome, arm M, path-walk, 500 accepted, 1 build | docs/results/frontier_runs/frontier_e3_plant_rep1.json ["callers"]["M"]["all"] |
| N-F015 | right 489, wrong 1, missed 10 | variants | E3 rule 4: planted variants by outcome, arm F, path-walk, 500 accepted, 1 build | docs/results/frontier_runs/frontier_e3_plant_rep1.json ["callers"]["F"]["all"] |
| N-F016 | 0.0022 | F1 (F minus M) | E3 rule 5: median paired F1 gain outside SDs, 17q21.31, -p 95 -k 79 (rule: >= -0.015) | per_hap f1_other, r17.F minus r17.mono, path-walk |
| N-F017 | 0.0020 | F1 (F minus M) | E3 rule 5: median paired in-SD F1 gain, 22q11.2, -p 95 -k 79 (rule: >= -0.015) | per_hap f1_sd, r22.F minus r22.mono, path-walk |
| N-F018 | -0.032 | share (F minus M) | E3 rule 6: median paired change in haplotype self-revisit share, final graph, 17q21.31, -p 95 -k 79 | tier4_e3_n40_p95k79_rep1.json ["graphs"]["r17.F"/"r17.mono"]["path_revisit_share"] |
| N-F019 | 40 | of 40 haplotypes | E3 rule 6: haplotypes whose self-revisit share is lower in F | same |
| N-F020 | 99.6 | % | E3 QC gate: share of F's dropped bp, among those the minigraph-cactus chains project, also off-diagonal, 17q21.31 (rule: >= 90%) | docs/results/frontier_runs/frontier_e3_p95k79_rep1.json ["paf"]["r17"]["mc_F"] dropped_mc_offdiag_bp / dropped_mc_projected_bp |
| N-F021 | 58.5 of 146.9 | Mb | E3 QC gate: dropped bp the chains project, of all F-dropped bp, 17q21.31 | mc_F dropped_mc_projected_bp, dropped_bp |
| N-F022 | 13 | of 40 haplotypes | E3: haplotypes with in-SD F1 below 0.8 in arm M, 17q21.31, -p 95 -k 79, path-walk | per_hap f1_sd of r17.mono < 0.8 |
| N-F023 | 0.60-0.68 | F1 | E3: in-SD F1 range of those collapsed haplotypes in arm M (write-up 0.60-0.68) | same |
| N-F024 | 13 | of 13 | E3: collapsed haplotypes that are H1 (write-up: all) | pipeline/benchmark/tier4/haps_e3_labels.tsv |
| N-F025 | 12 | of 13 | E3 (post hoc): collapsed haplotypes with in-SD F1 >= 0.8 in arm M at -p 98 -k 311 | tier4_e3_n40_p98k311_rep1.json r17.mono per_hap f1_sd |
| N-F026 | HG00232#1 0.77 | F1 | E3: the collapsed haplotype that stays below 0.8 at -p 98 -k 311 (write-up HG00232#1, 0.76-0.77) | same |
| N-F027 | 0.0019 | F1 (F minus M) | E3: median gain of F on the 13 collapsed haplotypes (write-up +0.0019) | per-haplotype F-M restricted to the 13 |
| N-F028 | median 0.951, mean 0.845, below 0.8: 13 | F1 | E3: 17q21.31 in-SD F1 per-haplotype summary, arm M, -p 95 -k 79, path-walk, 40 haplotypes | tier4_e3_n40_p95k79_rep1.json ["graphs"]["r17.mono"]["truth_pathwalk_refill"]["per_hap"] |
| N-F029 | median 0.953, mean 0.849, below 0.8: 13 | F1 | E3: 17q21.31 in-SD F1 per-haplotype summary, arm F, -p 95 -k 79, path-walk, 40 haplotypes | tier4_e3_n40_p95k79_rep1.json ["graphs"]["r17.F"]["truth_pathwalk_refill"]["per_hap"] |
| N-F030 | median 0.961, mean 0.854, below 0.8: 13 | F1 | E3: 17q21.31 in-SD F1 per-haplotype summary, arm R, -p 95 -k 79, path-walk, 40 haplotypes | tier4_e3_n40_p95k79_rep1.json ["graphs"]["r17.R"]["truth_pathwalk_refill"]["per_hap"] |
| N-F031 | median 0.940, mean 0.871, below 0.8: 13 | F1 | E3: 17q21.31 in-SD F1 per-haplotype summary, arm M, -p 95 -k 311, path-walk, 40 haplotypes | tier4_e3_n40_p95k79_rep1.json ["graphs"]["r17.Mk311"]["truth_pathwalk_refill"]["per_hap"] |
| N-F032 | median 0.967, mean 0.952, below 0.8: 1 | F1 | E3: 17q21.31 in-SD F1 per-haplotype summary, arm M, -p 98 -k 79, path-walk, 40 haplotypes | tier4_e3_n40_p98k311_rep1.json ["graphs"]["r17.Mk79"]["truth_pathwalk_refill"]["per_hap"] |
| N-F033 | median 0.965, mean 0.950, below 0.8: 1 | F1 | E3: 17q21.31 in-SD F1 per-haplotype summary, arm M, -p 98 -k 311, path-walk, 40 haplotypes | tier4_e3_n40_p98k311_rep1.json ["graphs"]["r17.mono"]["truth_pathwalk_refill"]["per_hap"] |
| N-F034 | 0.0094 | F1 | E3: median paired in-SD F1 gap M(-p 98 -k 311) minus M(-p 95 -k 79), 17q21.31 (write-up 0.0094; mean 0.104) | both tier4_e3 summaries |
| N-F035 | 0.104 | F1 | E3: mean of the same gap | same |
| N-F036 | 0.777 | F1 | E3: pooled in-SD path-walk F1, arm M, 17q21.31, -p 95 -k 79 (write-up 0.777) | ["graphs"]["r17.mono"]["truth_pathwalk_refill"]["all"]["sd"]["f1"] |
| N-F037 | 0.709 | F1 | E3: pooled in-SD vg deconstruct F1, arm M, same (write-up 0.709) | ["truth_a10k"]["all"]["sd"]["f1"] |
| N-F038 | 0.022 | F1 (F minus M) | E3 secondary: median in-SD gain F minus M, vg deconstruct vcfbub -a 10000, 17q21.31, -p 95 -k 79 (write-up +0.022) | truth_a10k per_hap |
| N-F039 | [+0.015, +0.036] | F1 | E3 secondary: bootstrap CI of that median (write-up [0.015, 0.036]) | recomputed |
| N-F040 | 0.728 | F1 | E3 secondary: median in-SD F1 vg deconstruct, M (write-up 0.728) | truth_a10k per_hap |
| N-F041 | 0.823 | F1 | E3 secondary: median in-SD F1 vg deconstruct, chunked arm C (write-up 0.823) | truth_a10k per_hap |
| N-F042 | -0.0095 [-0.0138, -0.0001] | F1 (F minus M) | E3 secondary: median in-SD gain F minus M at -p 98 -k 311, 17q21.31 (write-up -0.0095 [-0.0138, -0.0001]) | tier4_e3_n40_p98k311_rep1.json |
| N-F043 | 6.6 | % of aligned bp | E3: off-diagonal share at D=100 kb, 17q21.31, -p 95 shared PAF (write-up 6.6 / 1.9) | docs/results/frontier_runs/frontier_e3_p95k79_rep1.json ["paf"]["r17"]["offdiag"]["all"] |
| N-F044 | 10.5 | % of aligned bp | E3: aligned bp with no projection, 17q21.31 (write-up 10.5 / 19.1) | same |
| N-F045 | 146.9 | Mb | E3: bp dropped by F, 17q21.31, -p 95 -k 79 (write-up 146.9 / 107.6) | ["paf"]["r17"]["F"]["dropped_bp"] |
| N-F046 | 289.3 | Mb | E3: bp dropped by R, 17q21.31, -p 95 -k 79 (write-up 289.3 / 504.0) | ["paf"]["r17"]["R"]["dropped_bp"] |
| N-F047 | 3.2 | % | E3: F's kept bp that the minigraph-cactus projection calls off-diagonal, 17q21.31 (write-up 3.2 / 1.4) | ["paf"]["r17"]["mc_F"]["kept_mc_offdiag_share"] |
| N-F048 | 1.9 | % of aligned bp | E3: off-diagonal share at D=100 kb, 22q11.2, -p 95 shared PAF (write-up 6.6 / 1.9) | docs/results/frontier_runs/frontier_e3_p95k79_rep1.json ["paf"]["r22"]["offdiag"]["all"] |
| N-F049 | 19.1 | % of aligned bp | E3: aligned bp with no projection, 22q11.2 (write-up 10.5 / 19.1) | same |
| N-F050 | 107.6 | Mb | E3: bp dropped by F, 22q11.2, -p 95 -k 79 (write-up 146.9 / 107.6) | ["paf"]["r22"]["F"]["dropped_bp"] |
| N-F051 | 504.0 | Mb | E3: bp dropped by R, 22q11.2, -p 95 -k 79 (write-up 289.3 / 504.0) | ["paf"]["r22"]["R"]["dropped_bp"] |
| N-F052 | 1.4 | % | E3: F's kept bp that the minigraph-cactus projection calls off-diagonal, 22q11.2 (write-up 3.2 / 1.4) | ["paf"]["r22"]["mc_F"]["kept_mc_offdiag_share"] |
| N-F053 | 4.8 | % of aligned bp | E3: off-diagonal share at D=100 kb, 17q21.31, -p 98 -k 311 (write-up 4.8 / 1.7) | docs/results/frontier_runs/frontier_e3_p98k311_rep1.json ["paf"]["r17"]["offdiag"] |
| N-F054 | 1.7 | % of aligned bp | E3: off-diagonal share at D=100 kb, 22q11.2, -p 98 -k 311 (write-up 4.8 / 1.7) | docs/results/frontier_runs/frontier_e3_p98k311_rep1.json ["paf"]["r22"]["offdiag"] |
| N-F055 | 1,382,720 / 0.161 | bp / share | E3: final graph length / GRCh38-path revisit share, arm mono, 17q21.31, -p 95 -k 79 | docs/results/frontier_runs/frontier_e3_p95k79_rep1.json ["graph"]["r17.mono"] |
| N-F056 | 1,470,200 / 0.129 | bp / share | E3: final graph length / GRCh38-path revisit share, arm F, 17q21.31, -p 95 -k 79 | docs/results/frontier_runs/frontier_e3_p95k79_rep1.json ["graph"]["r17.F"] |
| N-F057 | 1,629,895 / 0.126 | bp / share | E3: final graph length / GRCh38-path revisit share, arm R, 17q21.31, -p 95 -k 79 | docs/results/frontier_runs/frontier_e3_p95k79_rep1.json ["graph"]["r17.R"] |
| N-F058 | 2,291,080 / 0.077 | bp / share | E3: final graph length / GRCh38-path revisit share, arm windows0, 17q21.31, -p 95 -k 79 | docs/results/frontier_runs/frontier_e3_p95k79_rep1.json ["graph"]["r17.windows0"] |
| N-F059 | 0.166 to 0.134 | median haplotype self-revisit share, M to F | E3: final graph, 17q21.31, -p 95 -k 79 (write-up 0.166 to 0.134) | ["graph"]["r17.mono"/"r17.F"]["final_hap_revisit_median"] |
| N-F060 | 0.0079 | F1 (mean /difference/) | E3 build noise: spot-check M vs rep 1 M, per-haplotype in-SD path-walk F1, 17q21.31, -p 95 -k 79 (write-up 0.0079) | tier4_e3 repspot1 vs rep1, r17.mono |
| N-F061 | 0.0035 | F1 (mean /difference/) | E3 build noise: F vs F25k (same 1,576 dropped records), same setting (write-up 0.0035) | tier4_e3_n40_p95k79_rep1.json r17.F vs r17.F25k |
| N-F062 | 0.0004 | F1 (F400k minus M) | E3 sensitivity: median in-SD gain with D = 400 kb, 17q21.31, -p 95 -k 79 (write-up +0.0004) | r17.F400k minus r17.mono |
| N-F063 | 0.110 vs 0.170 | median self-revisit share | E3: the 13 collapsed haplotypes vs the other 27 in M, final graph (write-up 0.110 vs 0.170) | tier4_e3_n40_p95k79_rep1.json r17.mono path_revisit_share |
| N-F064 | 0.0066 | F1 (R minus M) | E3 secondary: arm R median in-SD gain over M, path-walk, r17, -p 95 -k 79 (write-up +0.0066 r17, -0.0012 r22) | tier4_e3_n40_p95k79_rep1.json r17.R minus r17.mono |
| N-F065 | -0.0012 | F1 (R minus M) | E3 secondary: arm R median in-SD gain over M, path-walk, r22, -p 95 -k 79 (write-up +0.0066 r17, -0.0012 r22) | tier4_e3_n40_p95k79_rep1.json r22.R minus r22.mono |
| N-F066 | -0.0043 | F1 (F minus M) | E3 secondary: median F1 gain outside SDs at 22q11.2, -p 95 -k 79 (write-up -0.0043) | f1_other, r22.F minus r22.mono |
| N-F067 | HG00232#1 0.78, NA20809#2 0.80 | haplotypes below 0.8 | E3 secondary: arm F haplotypes with in-SD F1 below 0.8 at -p 98 -k 311, 17q21.31 (write-up HG00232#1 and NA20809#2) | tier4_e3_n40_p98k311_rep1.json r17.F |
| N-F068 | +0.0023 [-0.0015, +0.0055] | F1 (C minus M) | E3c (post hoc): median paired in-SD F1, chunked windows0 minus monolithic, path-walk --refill-ends, 17q21.31, -p 95 -k 79, 40 haplotypes, 1 build | docs/results/frontier_runs/frontier_e3c_pathwalk_p95k79_rep1.json ["graphs"]["r17.windows0"]["truth_pathwalk_refill"]["haps"] minus tier4_e3 mono per_hap; bootstrap recomputed |
| N-F069 | 0.936 | F1 | E3c: median in-SD F1 of chunked arm C by path-walk, r17, -p 95 -k 79 | same |
| N-F070 | 13 | haplotypes | E3c: chunked haplotypes below 0.8 by path-walk, r17, -p 95 -k 79 | same |
| N-F071 | 0.015 | F1 | E3c: median in-SD F1, C by path-walk minus C by vg deconstruct, r17, -p 95 -k 79 | same plus tier4_e3 windows0 truth_a10k |
| N-F072 | 13 | of 13 | E3c: chunked haplotypes below 0.8 that are among the 13 collapsed in M | same |
| N-F073 | +0.0023 [+0.0001, +0.0035] | F1 (C minus M) | E3c (post hoc): median paired in-SD F1, chunked windows0 minus monolithic, path-walk --refill-ends, 22q11.2, -p 95 -k 79, 40 haplotypes, 1 build | docs/results/frontier_runs/frontier_e3c_pathwalk_p95k79_rep1.json ["graphs"]["r22.windows0"]["truth_pathwalk_refill"]["haps"] minus tier4_e3 mono per_hap; bootstrap recomputed |
| N-F074 | 0.925 | F1 | E3c: median in-SD F1 of chunked arm C by path-walk, r22, -p 95 -k 79 | same |
| N-F075 | 0 | haplotypes | E3c: chunked haplotypes below 0.8 by path-walk, r22, -p 95 -k 79 | same |
| N-F076 | 0.028 | F1 | E3c: median in-SD F1, C by path-walk minus C by vg deconstruct, r22, -p 95 -k 79 | same plus tier4_e3 windows0 truth_a10k |
| N-F077 | +0.0021 [-0.0009, +0.0055] | F1 (C minus M) | E3c (post hoc): median paired in-SD F1, chunked windows0 minus monolithic, path-walk --refill-ends, 17q21.31, -p 98 -k 311, 40 haplotypes, 1 build | docs/results/frontier_runs/frontier_e3c_pathwalk_p98k311_rep1.json ["graphs"]["r17.windows0"]["truth_pathwalk_refill"]["haps"] minus tier4_e3 mono per_hap; bootstrap recomputed |
| N-F078 | 0.969 | F1 | E3c: median in-SD F1 of chunked arm C by path-walk, r17, -p 98 -k 311 | same |
| N-F079 | 3 | haplotypes | E3c: chunked haplotypes below 0.8 by path-walk, r17, -p 98 -k 311 | same |
| N-F080 | 0.061 | F1 | E3c: median in-SD F1, C by path-walk minus C by vg deconstruct, r17, -p 98 -k 311 | same plus tier4_e3 windows0 truth_a10k |
| N-F081 | -0.0020 [-0.0036, +0.0008] | F1 (C minus M) | E3c (post hoc): median paired in-SD F1, chunked windows0 minus monolithic, path-walk --refill-ends, 22q11.2, -p 98 -k 311, 40 haplotypes, 1 build | docs/results/frontier_runs/frontier_e3c_pathwalk_p98k311_rep1.json ["graphs"]["r22.windows0"]["truth_pathwalk_refill"]["haps"] minus tier4_e3 mono per_hap; bootstrap recomputed |
| N-F082 | 0.921 | F1 | E3c: median in-SD F1 of chunked arm C by path-walk, r22, -p 98 -k 311 | same |
| N-F083 | 0 | haplotypes | E3c: chunked haplotypes below 0.8 by path-walk, r22, -p 98 -k 311 | same |
| N-F084 | 0.098 | F1 | E3c: median in-SD F1, C by path-walk minus C by vg deconstruct, r22, -p 98 -k 311 | same plus tier4_e3 windows0 truth_a10k |
| N-F085 | 0 | graphs | E3c: graphs in the spot-check re-call file (empty: the spot run built no windows0 graph) | frontier_e3c_pathwalk_p95k79_repspot1.json ["graphs"] |
| N-F086 | 0.710 | AUC | E4 primary: stratified ROC AUC, excess-copy map A(w) vs top-quartile vg deconstruct error windows, -p 98 -k 311, 40 haplotypes, 10 kb windows, 22q11.2 + 17q21.31, 1 run (per-window data not committed: read from JSON; pooled value recomputed from per-locus AUCs x pair counts) | docs/results/frontier_runs/frontier_e4_rep1.json ["primary"]["auc"] |
| N-F087 | 0.714 / 0.686 | AUC | E4 primary: per-locus AUC, 22q11.2 / 17q21.31 | docs/results/frontier_runs/frontier_e4_rep1.json ["primary"]["per_locus"] |
| N-F088 | 0.511-0.823 | AUC | E4 primary: 95% circular moving-block bootstrap interval (blocks of 50 windows, 2,000 draws, seed 1) | docs/results/frontier_runs/frontier_e4_rep1.json ["primary"]["ci95_block500k"] |
| N-F089 | 0.573-0.812 | AUC | E4 primary: sensitivity interval, 100 kb blocks | docs/results/frontier_runs/frontier_e4_rep1.json ["primary_block100k_ci95"] |
| N-F090 | 0.0005 | p (one-sided) | E4 primary: circular-shift null p, 2,000 shifts (floor = 1/2001 = 0.0005) | docs/results/frontier_runs/frontier_e4_rep1.json ["primary"]["shift_p"] |
| N-F091 | 64/192 and 25/77 | windows (error/non-error) | E4: scorable windows with a map score, 22q11.2 and 17q21.31 (dry run: 256 of 290 and 102 of 120) | docs/results/frontier_runs/frontier_e4_rep1.json ["primary"]["n"] |
| N-F092 | 0.601 / 0.435 | PR AUC | E4 primary: precision-recall AUC, 22q11.2 / 17q21.31 (base rate 0.25) | docs/results/frontier_runs/frontier_e4_rep1.json ["primary"]["auprc"] |
| N-F093 | 0.708 | AUC | E4 rule 4: stratified AUC at -p 95 -k 79 (same truth, windows, map; consistency, not a replicate) | docs/results/frontier_runs/frontier_e4_rep1.json ["across_settings_p95k79"]["auc"] |
| N-F094 | 0.706 / 0.720; CI 0.531-0.816; p 0.0005 | AUC | E4 rule 4: per-locus AUC, interval and shift p at -p 95 -k 79 | docs/results/frontier_runs/frontier_e4_rep1.json ["across_settings_p95k79"] |
| N-F095 | 0.741 | AUC | E4 rule 5: SD-fraction baseline (GIAB v3.3 segdup fraction), stratified AUC, same labels | docs/results/frontier_runs/frontier_e4_rep1.json ["primary"]["other_auc"] and ["secondary"]["baseline_segdup_fraction"]["auc"] |
| N-F096 | -0.030 | AUC difference | E4 rule 5: map minus SD-fraction AUC (recomputed; stored value in JSON -0.0304) | docs/results/frontier_runs/frontier_e4_rep1.json ["primary"]["auc"] - ["primary"]["other_auc"] |
| N-F097 | -0.106 to 0.034 | AUC difference | E4 rule 5: paired block-bootstrap interval of the difference | docs/results/frontier_runs/frontier_e4_rep1.json ["primary"]["diff_ci95_block500k"] |
| N-F098 | 0.547 | AUC | E4 path-walk label (reported only, never the claim): AUC of A(w) for path-walk error windows, -p 98 -k 311 | docs/results/frontier_runs/frontier_e4_rep1.json ["secondary"]["pathwalk_label"]["auc"] |
| N-F099 | 0.432-0.611; per locus 0.574 / 0.377 | AUC | E4 path-walk label: interval and per-locus AUC | docs/results/frontier_runs/frontier_e4_rep1.json ["secondary"]["pathwalk_label"] |
| N-F100 | 0.727 (CI 0.411-0.891; 0.863 / 0.444) | AUC | E4 reported-only: inside SDs only (segdup fraction >= 0.5), AUC (CI; 22q11.2 / 17q21.31) | docs/results/frontier_runs/frontier_e4_rep1.json ["secondary"]["inside_sd"] |
| N-F101 | 0.698 (CI 0.511-0.806; 0.702 / 0.679) | AUC | E4 reported-only: 20-haplotype small panel, AUC (CI; 22q11.2 / 17q21.31) | docs/results/frontier_runs/frontier_e4_rep1.json ["secondary"]["small_panel"] |
| N-F102 | 0.747 (CI 0.479-0.846; 0.772 / 0.647) | AUC | E4 reported-only: secondary label e(w) >= 0.15, AUC (CI; 22q11.2 / 17q21.31) | docs/results/frontier_runs/frontier_e4_rep1.json ["secondary"]["secondary_label_e_ge_0.15"] |
| N-F103 | 0.735 (CI 0.556-0.829; 0.746 / 0.666) | AUC | E4 reported-only: 5 kb windows, AUC (CI; 22q11.2 / 17q21.31) | docs/results/frontier_runs/frontier_e4_rep1.json ["secondary"]["window_5000"] |
| N-F104 | 0.724 (CI 0.518-0.835; 0.741 / 0.622) | AUC | E4 reported-only: 20 kb windows, AUC (CI; 22q11.2 / 17q21.31) | docs/results/frontier_runs/frontier_e4_rep1.json ["secondary"]["window_20000"] |
| N-F105 | 0.694 (CI 0.556-0.785; 0.686 / 0.744) | AUC | E4 reported-only: baseline: graph revisit share, AUC (CI; 22q11.2 / 17q21.31) | docs/results/frontier_runs/frontier_e4_rep1.json ["secondary"]["baseline_graph_revisits"] |
| N-F106 | 0.543 (CI 0.412-0.678; 0.495 / 0.845) | AUC | E4 reported-only: baseline: -MAPQ, AUC (CI; 22q11.2 / 17q21.31) | docs/results/frontier_runs/frontier_e4_rep1.json ["secondary"]["baseline_neg_mapq"] |
| N-F107 | 0.624 (CI 0.497-0.692; 0.655 / 0.429) | AUC | E4 reported-only: confound: truth-record density, AUC (CI; 22q11.2 / 17q21.31) | docs/results/frontier_runs/frontier_e4_rep1.json ["secondary"]["confound_truth_density"] |
| N-F108 | 0.710 (CI 0.511-0.823; 0.714 / 0.686) | AUC | E4 reported-only: unscored windows set to A=1, AUC (CI; 22q11.2 / 17q21.31) | docs/results/frontier_runs/frontier_e4_rep1.json ["secondary"]["unscored_A_1"] |
| N-F109 | 0.698 (CI 0.510-0.814); errors 61 | AUC | E4 reported-only: primary AUC without the 3 windows with A >= 0.9 (all 22q11.2 error windows) | docs/results/frontier_runs/frontier_e4_rep1.json ["label_checks"]["primary_without_A_ge_0.9"] |
| N-F110 | 0.947 | Cohen's kappa | E4: label noise ceiling, 17q21.31 -p 95 -k 79 spot build vs rep 1 | docs/results/frontier_runs/frontier_e4_rep1.json ["secondary"]["label_noise_kappa_r17_p95k79"] |
| N-F111 | -0.858 / 0.934 / 0.50 | Spearman / AUC / share | E4 label check: Spearman(A, callable share) / AUC of A for unscorable vs scorable / share of A >= 0.2 windows that are unscorable | docs/results/frontier_runs/frontier_e4_rep1.json ["label_checks"] |
| N-F112 | 96.8% of 10,187 (need 95%); 38.9% of 1,333 (need 5%) | windows | E4 rule 1 map QC: negative control (non-SD windows with A <= 0.05) and positive control (SD windows with A > 0.05), chr17 + chr22 | docs/results/frontier_runs/frontier_e4_rep1.json ["map_qc"] |
| N-F113 | 465 in PAF; panel 424 | haplotypes | E4 map: haplotypes in the release 2 PAF and in the panel (rule: >= 460 and >= 400) | docs/results/frontier_runs/frontier_e4_rep1.json ["map_info"] |
| N-F114 | 256 of 290; segdup >= 0.5: 65 of 94; per 500 kb block [21, 50, 50, 50, 50, 35] | windows | E4 dry run (pre-freeze, callable BEDs only): scorable windows, 22q11.2 (write-up 256/290, 65/94, blocks 21,50,50,50,50,35; 102/120, 45/63, blocks 49,42,11) | docs/results/frontier_runs/frontier_e4_dryrun.json ["dryrun"]["r22"]["windows"], recomputed |
| N-F115 | 102 of 120; segdup >= 0.5: 45 of 63; per 500 kb block [49, 42, 11] | windows | E4 dry run (pre-freeze, callable BEDs only): scorable windows, 17q21.31 (write-up 256/290, 65/94, blocks 21,50,50,50,50,35; 102/120, 45/63, blocks 49,42,11) | docs/results/frontier_runs/frontier_e4_dryrun.json ["dryrun"]["r17"]["windows"], recomputed |
| N-F116 | 0.69 / 0.0067 | mean per-window share of node bp with L >= 2 (SD / outside) | E2b: released HPRC p98-k311 graph, 22q11.2, 464 haplotypes, 287 windows; descriptive (write-up 0.69 / 0.007) | docs/results/frontier_runs/frontier_e4_rep1.json ["e2b"]["r22"]["mean_share_L2_in_sd"], ["mean_share_L2_outside_sd"] |
| N-F117 | 0.818 | Spearman | E2b: correlation of the L>=2 share with A(w), 22q11.2 (partly mechanical) | docs/results/frontier_runs/frontier_e4_rep1.json ["e2b"]["r22"]["spearman_with_A"] |
| N-F118 | 107,905 nodes; projected 103.2 M; unprojected 6.8 M; other chromosome 16.1 M | counts | E2b: node and traversal counts, 22q11.2 (write-up 107,905 / 103.2 M / 6.8 M / 16.1 M; 40,014 / 31.4 M / 0.4 M / none) | docs/results/frontier_runs/frontier_e4_rep1.json ["e2b"]["r22"]["run"] |
| N-F119 | 0.64 / 0.0005 | mean per-window share of node bp with L >= 2 (SD / outside) | E2b: released HPRC p98-k311 graph, 17q21.31, 464 haplotypes, 121 windows; descriptive (write-up 0.64 / 0.0005) | docs/results/frontier_runs/frontier_e4_rep1.json ["e2b"]["r17"]["mean_share_L2_in_sd"], ["mean_share_L2_outside_sd"] |
| N-F120 | 0.803 | Spearman | E2b: correlation of the L>=2 share with A(w), 17q21.31 (partly mechanical) | docs/results/frontier_runs/frontier_e4_rep1.json ["e2b"]["r17"]["spearman_with_A"] |
| N-F121 | 40,014 nodes; projected 31.4 M; unprojected 0.4 M; other chromosome key absent (counter zero) | counts | E2b: node and traversal counts, 17q21.31 (write-up 107,905 / 103.2 M / 6.8 M / 16.1 M; 40,014 / 31.4 M / 0.4 M / none) | docs/results/frontier_runs/frontier_e4_rep1.json ["e2b"]["r17"]["run"] |
| N-F122 | 0.48 and 0.70 | ratio to mono (rep 1, rep 2) | E6: CPU time of -x auto (monox) over monolithic, 17q21.31, 100 haplotypes + GRCh38, -p 98 -k 311, 4 threads | docs/results/frontier_runs/frontier_e6.json ["graphs"]["rep1"/"rep2"]["monox"/"mono"]["cpu_s"] |
| N-F123 | 0.49 and 0.71 | ratio | E6: wall time of monox over mono (write-up 0.49 and 0.71) | ["sum_wall_s"] |
| N-F124 | 0.98 and 1.00 | ratio | E6: peak RSS of monox over mono (write-up 0.98 and 1.00) | ["max_peak_rss_mb"] |
| N-F125 | 0.71 and 0.75 | ratio | E6: CPU time of chunked windows0 (3 chunks) over mono (write-up 0.71 and 0.75) | ["cpu_s"] |
| N-F126 | 0.39 and 0.36 | ratio | E6: wall time of windows0's longest chunk over mono (write-up 0.39 and 0.36) | ["max_wall_s"] |
| N-F127 | 0.39 and 0.39 | ratio | E6: peak RSS of windows0 over mono (write-up 0.39 and 0.39) | ["max_peak_rss_mb"] |
| N-F128 | 2.9 and 2.8 | s (rep 1, rep 2) | E6: stitch time (chunk parsing + GFA writing), windows0 | ["windows0"]["stitch_s"] |
| N-F129 | 650 and 649 | MB | E6: peak RSS of the stitch process, windows0 (write-up 650 and 649; mono 219 MB) | ["windows0"]["peak_rss_mb_after_stitch"] |
| N-F130 | 1.064 and 1.067 | ratio | E6: graph size, monox over mono (write-up +6.4%, i.e. 1.064 and 1.067) | ["total_bp"] |
| N-F131 | 1.50 and 1.51 | ratio | E6: graph size, windows0 over mono (write-up 1.50 and 1.51) | ["total_bp"] |
| N-F132 | 205 nodes, 3.2 kb | difference | E6: mono replicate pair, node and graph-length difference (write-up 205 nodes, 3.2 kb; AGENTS.md rule 4) | ["mono"]["nodes"], ["total_bp"], rep 1 vs rep 2 |
| N-F133 | 25 nodes, 1.3 kb | difference | E6: monox replicate pair, node and length difference (write-up 25 / 1.3 kb monox; 73 / 1.7 kb windows0) | same |
| N-F134 | 73 nodes, 1.7 kb | difference | E6: windows0 replicate pair, node and length difference (write-up 25 / 1.3 kb monox; 73 / 1.7 kb windows0) | same |
| N-F135 | mono wall 7.0 and 6.1; RSS 2.6 and 2.6; windows0 longest chunk wall 3.8 and 3.0, RSS 2.6 and 2.6 | ratio 100 vs 40 haplotypes | E6 descriptive: mono growth from E3's 40-haplotype build (write-up mono 6.1-7.0 wall, 2.6 RSS; windows0 chunk 3.0-3.8 wall, 2.6 RSS; mixes panel size, mapping mode, runner) | frontier_e6.json ["e3_40_haplotypes"] vs ["graphs"] |
| N-F136 | 0.4569 | fraction of mappings kept | E6: -x auto fraction min(1, 10 ln n / n), n = 101 (JSON stores x_auto_fraction) | computed; stored docs/results/frontier_runs/frontier_e6.json ["x_auto_fraction"] |
| N-F137 | 0.815 | F1 | E6: median per-haplotype in-SD F1, mono, vg deconstruct, 40 E3 haplotypes inside the 100-haplotype graph, rep 1 (write-up 0.815 / 0.793) | tier4_e6_n100_p98k311_rep1.json ["graphs"]["r17.mono"]["truth_a10k"]["per_hap"] |
| N-F138 | 0.793 | F1 | E6: median per-haplotype in-SD F1, mono, vg deconstruct, 40 E3 haplotypes inside the 100-haplotype graph, rep 2 (write-up 0.815 / 0.793) | tier4_e6_n100_p98k311_rep2.json ["graphs"]["r17.mono"]["truth_a10k"]["per_hap"] |
| N-F139 | 0.0223 | F1 | E6: noise band = /mono rep 1 - rep 2/ median in-SD F1, vg deconstruct (write-up 0.022) | computed |
| N-F140 | +0.0030, +0.0269 -> within replicate noise (needs > 0.0446 in both, same sign) | F1 (layout minus mono) | E6: difference in median in-SD F1, monox minus mono, vg deconstruct, rep 1 and 2 (write-up: monox +0.003, +0.027; windows0 +0.095, +0.132) | tier4_e6 per_hap f1_sd medians; rule of FRONTIER_E6 section 3 |
| N-F141 | +0.0952, +0.1316 -> beyond noise (needs > 0.0446 in both, same sign) | F1 (layout minus mono) | E6: difference in median in-SD F1, windows0 minus mono, vg deconstruct, rep 1 and 2 (write-up: monox +0.003, +0.027; windows0 +0.095, +0.132) | tier4_e6 per_hap f1_sd medians; rule of FRONTIER_E6 section 3 |
| N-F142 | 0.957 | F1 | E6: median per-haplotype in-SD F1, mono, path-walk, 40 E3 haplotypes inside the 100-haplotype graph, rep 1 (write-up 0.957 / 0.951) | tier4_e6_n100_p98k311_rep1.json ["graphs"]["r17.mono"]["truth_pathwalk_refill"]["per_hap"] |
| N-F143 | 0.951 | F1 | E6: median per-haplotype in-SD F1, mono, path-walk, 40 E3 haplotypes inside the 100-haplotype graph, rep 2 (write-up 0.957 / 0.951) | tier4_e6_n100_p98k311_rep2.json ["graphs"]["r17.mono"]["truth_pathwalk_refill"]["per_hap"] |
| N-F144 | 0.0054 | F1 | E6: noise band = /mono rep 1 - rep 2/ median in-SD F1, path-walk (write-up 0.005 table / 0.0054 text) | computed |
| N-F145 | -0.0021, +0.0093 -> within replicate noise (needs > 0.0108 in both, same sign) | F1 (layout minus mono) | E6: difference in median in-SD F1, monox minus mono, path-walk, rep 1 and 2 (write-up: monox -0.002, +0.009; windows0 +0.0095, +0.0135) | tier4_e6 per_hap f1_sd medians; rule of FRONTIER_E6 section 3 |
| N-F146 | +0.0095, +0.0135 -> within replicate noise (needs > 0.0108 in both, same sign) | F1 (layout minus mono) | E6: difference in median in-SD F1, windows0 minus mono, path-walk, rep 1 and 2 (write-up: monox -0.002, +0.009; windows0 +0.0095, +0.0135) | tier4_e6 per_hap f1_sd medians; rule of FRONTIER_E6 section 3 |
| N-F147 | 0.852 / 0.965 | F1 | E6 descriptive: same 40 haplotypes in E3's 40-haplotype mono build, median in-SD F1, vg deconstruct / path-walk (write-up 0.852 / 0.965) | frontier_e6.json ["e3_40_haplotypes"]["graphs"]["mono"] |
| N-F148 | 880 | splits+merges per Mb | E6: reproducibility floor, mono rep 1 vs rep 2, 101 shared paths, rs-pancat-compare (write-up 880) | docs/results/frontier_runs/frontier_e6.json ["edit_distance"]["mono_rep1_vs_rep2"]["D"] / ["compared_bp"] |
| N-F149 | 913 | splits+merges per Mb | E6: reproducibility floor, monox rep 1 vs rep 2, 101 shared paths, rs-pancat-compare (write-up 913) | docs/results/frontier_runs/frontier_e6.json ["edit_distance"]["monox_rep1_vs_rep2"]["D"] / ["compared_bp"] |
| N-F150 | 300 | splits+merges per Mb | E6: reproducibility floor, windows0 rep 1 vs rep 2, 101 shared paths, rs-pancat-compare (write-up 300) | docs/results/frontier_runs/frontier_e6.json ["edit_distance"]["windows0_rep1_vs_rep2"]["D"] / ["compared_bp"] |
| N-F151 | 2823 | per Mb | E6: E3 40-haplotype mono -p 95 -k 79 rep 1 vs spot-check (write-up 2,823; not comparable to E6 floors) | docs/results/frontier_runs/frontier_e6.json ["edit_distance"]["e3_p95k79_mono_rep1_vs_spot1"] |
| N-F152 | 2,265 and 2,205; 2.4-2.5 x larger floor (913) | per Mb (rep 1, rep 2) | E6: layout distance mono vs monox (write-up 2,265 / 2,205) | docs/results/frontier_runs/frontier_e6.json ["edit_distance"]["mono_vs_monox_rep1"/"_rep2"] |
| N-F153 | 6,368 and 6,412; 7.2-7.3 x larger floor (880) | per Mb (rep 1, rep 2) | E6: layout distance mono vs windows0 (write-up 6,368 / 6,412) | docs/results/frontier_runs/frontier_e6.json ["edit_distance"]["mono_vs_windows0_rep1"/"_rep2"] |
| N-F154 | 6,090 and 6,069; 6.6-6.7 x larger floor (913) | per Mb (rep 1, rep 2) | E6: layout distance monox vs windows0 (write-up 6,090 / 6,069) | docs/results/frontier_runs/frontier_e6.json ["edit_distance"]["monox_vs_windows0_rep1"/"_rep2"] |
| N-F155 | 6967 | per Mb | E6 descriptive: E3 mono 40 haplotypes vs E6 mono 100 haplotypes, rep 1, 41 shared paths (write-up 6,967) | docs/results/frontier_runs/frontier_e6.json ["edit_distance"]["mono_n40_vs_n100_rep1"] |
| N-F156 | 1.1 kb mono; 3.3 kb chunked | path bp per split or merge | E6: replicate floor expressed as one edit per X kb of path (write-up 1.1 kb and 3.3 kb) | computed from the floors |
| N-F157 | 0.048 vs 0.112 | median haplotype revisit share | E6 post hoc: windows0 vs mono, rep 1 (write-up 0.048 vs 0.112) | docs/results/frontier_runs/frontier_e6.json ["graphs"]["rep1"][...]["path_revisit_share"]["median_haplotype"] |
| N-F158 | 13-13 RC paths; ratio of medians 1.37-1.91 | RC path edits / forward path edits | E6: reverse-complemented paths' median edit count over forward paths', across the 9 101-path pairs (write-up: 13 RC paths, 1.4-1.9 x; cause untested) | docs/results/frontier_runs/frontier_e6.json ["edit_distance"][*]["per_path"] names ending _RC |
| N-F159 | 0.892 vs 0.789 | F1 | E3c context: median per-haplotype in-SD F1 by vg deconstruct (vcfbub -a 10000), chunked windows0 vs monolithic, 22q11.2, -p 95 -k 79, 40 haplotypes, 1 build | tier4_e3_n40_p95k79_rep1.json truth_a10k per_hap |
| N-F160 | 0.823 vs 0.728 | F1 | E3c context: median per-haplotype in-SD F1 by vg deconstruct (vcfbub -a 10000), chunked windows0 vs monolithic, 17q21.31, -p 95 -k 79, 40 haplotypes, 1 build | tier4_e3_n40_p95k79_rep1.json truth_a10k per_hap |
| N-F161 | 0.826 vs 0.749 | F1 | E3c context: median per-haplotype in-SD F1 by vg deconstruct (vcfbub -a 10000), chunked windows0 vs monolithic, 22q11.2, -p 98 -k 311, 40 haplotypes, 1 build | tier4_e3_n40_p98k311_rep1.json truth_a10k per_hap |
| N-F162 | 0.905 vs 0.852 | F1 | E3c context: median per-haplotype in-SD F1 by vg deconstruct (vcfbub -a 10000), chunked windows0 vs monolithic, 17q21.31, -p 98 -k 311, 40 haplotypes, 1 build | tier4_e3_n40_p98k311_rep1.json truth_a10k per_hap |
| N-F163 | 0.0028 | F1 (/median difference/) | E3 build noise: spot-check M vs rep 1 M, size of the median paired in-SD path-walk F1 difference, 17q21.31, -p 95 -k 79, 40 haplotypes | tier4_e3 repspot1 vs rep1, r17.mono |

## Recomputation checks (recomputed vs JSON-stored field or write-up literal)

| check | recomputed | stored / claimed | status |
|---|---|---|---|
| go/no-go share D=100kb | 0.0663 | 0.0663 | ok |
| go/no-go verdict | go | go | ok |
| E3 rule1 median | 0.0043 | 0.0043 | ok |
| E3 rule2 CI | [0.0016, 0.0054] | [0.0016, 0.0054] | ok |
| E3 mean CI | [0.0017, 0.0049] | [0.0017, 0.0049] | ok |
| E3 rule3 spot median | 0.0062 | 0.0062 | ok |
| E3 rule4 planted | True | True | ok |
| E3 rule5 | True | True | ok |
| E3 rule6 | True | True | ok |
| E3 QC share | 0.9960 | 0.9960 | ok |
| E3 verdict | claim dropped | claim dropped | ok |
| E3 arm table M, -p 95 -k 79: median / mean (FRONTIER_E3.md) | 0.951 / 0.845 | 0.951 / 0.845 | ok |
| E3 arm table F, -p 95 -k 79: median / mean (FRONTIER_E3.md) | 0.953 / 0.849 | 0.954 / 0.849 | MISMATCH (write-up differs) |
| E3 arm table R, -p 95 -k 79: median / mean (FRONTIER_E3.md) | 0.961 / 0.854 | 0.961 / 0.854 | ok |
| E3 arm table M, -p 95 -k 311: median / mean (FRONTIER_E3.md) | 0.940 / 0.871 | 0.940 / 0.871 | ok |
| E3 arm table M, -p 98 -k 79: median / mean (FRONTIER_E3.md) | 0.967 / 0.952 | 0.967 / 0.953 | MISMATCH (write-up differs) |
| E3 arm table M, -p 98 -k 311: median / mean (FRONTIER_E3.md) | 0.965 / 0.950 | 0.965 / 0.950 | ok |
| E3 gap median | 0.0094 | 0.0094 | ok |
| E3c |C-M| median <= 0.0023 (r17 p95k79) | 0.0023 | 0.0023 | ok |
| E3c |C-M| median <= 0.0023 (r22 p95k79) | 0.0023 | 0.0023 | ok |
| E3c |C-M| median <= 0.0023 (r17 p98k311) | 0.0021 | 0.0023 | ok |
| E3c |C-M| median <= 0.0023 (r22 p98k311) | 0.0020 | 0.0023 | ok |
| E4 pooled AUC from per-locus x pairs | 0.7104 | 0.7104 | ok |
| E4 diff | -0.0305 | -0.0304 | ok |
| E4 rule 3 verdict | pass | pass | ok |
| E4 rule 4 | consistent across settings | consistent across settings | ok |
| E4 rule 5 | does not separate from the SD annotation | does not separate from the SD annotation | ok |
| E4 map QC pass | True | True | ok |
| E6 cpu_s rep1 mono: frontier_e6 vs tier4_e6 | 15869.4000 | 15869.4000 | ok |
| E6 cpu_s rep1 monox: frontier_e6 vs tier4_e6 | 7643.9000 | 7643.9000 | ok |
| E6 cpu_s rep1 windows0: frontier_e6 vs tier4_e6 | 11193.0000 | 11193.0000 | ok |
| E6 cpu_s rep2 mono: frontier_e6 vs tier4_e6 | 13674.5000 | 13674.5000 | ok |
| E6 cpu_s rep2 monox: frontier_e6 vs tier4_e6 | 9515.9000 | 9515.9000 | ok |
| E6 cpu_s rep2 windows0: frontier_e6 vs tier4_e6 | 10198.9000 | 10198.9000 | ok |
| E6 x_auto_fraction | 0.4569 | 0.4569 | ok |
| E6 vg deconstruct monox diff vs frontier_e6.json | 0.0030 | 0.0030 | ok |
| E6 vg deconstruct monox diff rep2 vs frontier_e6.json | 0.0269 | 0.0269 | ok |
| E6 vg deconstruct monox reading | within replicate noise | within replicate noise | ok |
| E6 vg deconstruct windows0 diff vs frontier_e6.json | 0.0952 | 0.0952 | ok |
| E6 vg deconstruct windows0 diff rep2 vs frontier_e6.json | 0.1316 | 0.1316 | ok |
| E6 vg deconstruct windows0 reading | beyond noise | beyond noise | ok |
| E6 path-walk monox diff vs frontier_e6.json | -0.0021 | -0.0021 | ok |
| E6 path-walk monox diff rep2 vs frontier_e6.json | 0.0093 | 0.0093 | ok |
| E6 path-walk monox reading | within replicate noise | within replicate noise | ok |
| E6 path-walk windows0 diff vs frontier_e6.json | 0.0095 | 0.0095 | ok |
| E6 path-walk windows0 diff rep2 vs frontier_e6.json | 0.0135 | 0.0135 | ok |
| E6 path-walk windows0 reading | within replicate noise | within replicate noise | ok |
| E6 D per Mb e3_p95k79_mono_rep1_vs_spot1 | 2822.9046 | 2822.9050 | ok |
| E6 D per Mb mono_n40_vs_n100_rep1 | 6967.2102 | 6967.2100 | ok |
| E6 D per Mb mono_rep1_vs_rep2 | 880.2160 | 880.2160 | ok |
| E6 D per Mb mono_vs_monox_rep1 | 2265.1474 | 2265.1470 | ok |
| E6 D per Mb mono_vs_monox_rep2 | 2204.5796 | 2204.5800 | ok |
| E6 D per Mb mono_vs_windows0_rep1 | 6367.6059 | 6367.6060 | ok |
| E6 D per Mb mono_vs_windows0_rep2 | 6412.4410 | 6412.4410 | ok |
| E6 D per Mb monox_rep1_vs_rep2 | 913.4450 | 913.4450 | ok |
| E6 D per Mb monox_vs_windows0_rep1 | 6090.0076 | 6090.0080 | ok |
| E6 D per Mb monox_vs_windows0_rep2 | 6069.1027 | 6069.1030 | ok |
| E6 D per Mb windows0_rep1_vs_rep2 | 299.8973 | 299.8970 | ok |
| E6 mono vs monox above floor in both reps | True | True | ok |
| E6 mono vs windows0 above floor in both reps | True | True | ok |
| E6 monox vs windows0 above floor in both reps | True | True | ok |

158 N-ids; 61 checks; 2 mismatches.

## SHA-256 of files read

| file | sha256 |
|---|---|
| docs/results/frontier_runs/frontier_e3_gonogo_rep1.json | 1b3c102eda9f8d1e15bd91c0902cbae5a16c7c07a7dfd483ca7de8594ebff79f |
| docs/results/frontier_runs/frontier_e3_p95k79_rep1.json | 278971ee3360731174fb571532e36a70dca8a30766db4c60be4bd4855c9dae37 |
| docs/results/frontier_runs/frontier_e3_p95k79_repspot1.json | d1d6f8f5aaa485cae6e0c89d342dcd716ea695c9faf786d26903513303d3e6be |
| docs/results/frontier_runs/frontier_e3_p98k311_rep1.json | 7ee1197cbd0b9193139c44c483ed4a56049834443c08b02bd816d791b8bcaa48 |
| docs/results/frontier_runs/frontier_e3_plant_rep1.json | 328f3a3edc173601c380b6b2115f93fe2411cbcef3a4a9b54978be95df0d91f0 |
| docs/results/frontier_runs/frontier_e3c_pathwalk_p95k79_rep1.json | a105ab8251ffd6498fc37ba5f7543accdd5bf3c964e562aa0b71a545fb2e9202 |
| docs/results/frontier_runs/frontier_e3c_pathwalk_p95k79_repspot1.json | acc515f151a17b9b31564f8953dd0acf3fc63c452835c8feb3c8718a75a7623a |
| docs/results/frontier_runs/frontier_e3c_pathwalk_p98k311_rep1.json | a26c1d04f60e1f74362277d2d8eddf4b2add7d0a17aa27a6fdef8da4c2a99bc2 |
| docs/results/frontier_runs/frontier_e4_dryrun.json | 4521e37ffe841414626f433a1c5c92eadf45a36b2cd670deecfeccf192324eec |
| docs/results/frontier_runs/frontier_e4_rep1.json | bc1575ea9ac34f0c7e023d67373ca4eb1940bf80fa53b93d00821efb2ae65dc5 |
| docs/results/frontier_runs/frontier_e6.json | a78c4e8594b56aec64f6690c9fb7bbc6b306946d5f8bf1742f75f741e87cfea9 |
| docs/results/tier4_runs/tier4_e3_n40_p95k79_rep1.json | de6279eff26929f132b4ddd02354ceb87cc2a1ba8bd31325a72759e5f4363b76 |
| docs/results/tier4_runs/tier4_e3_n40_p95k79_repspot1.json | 7bc1dfacdb9f77f25812c290ef604eb67cb93205222fc969811276bce58669bf |
| docs/results/tier4_runs/tier4_e3_n40_p98k311_rep1.json | 370116f75f7af34c09b6fe92e5aae31a176acaaa706be7e713f35488f5974c4b |
| docs/results/tier4_runs/tier4_e6_n100_p98k311_rep1.json | 6f0c97b24323426e90c860ca9e9b67c029e430e22c18b06e27b6754e6cb44bff |
| docs/results/tier4_runs/tier4_e6_n100_p98k311_rep2.json | 33f6c11c6143303777972fbb3b39d96057a3a0e87d3e3aca0e80cf1ea62e5473 |
| pipeline/benchmark/tier4/haps_e3_labels.tsv | 9d0445a52f3e6031531d044574a7b6bf7eec8e7b6ef43713d53b9aa39ed7ad49 |
| docs/frontier/FRONTIER_E3.md (not parsed; hashed for the ledger) | c690107e91af4a764a9c1c6922cd1d1848d97554102675a8add07165167b12ae |
| docs/frontier/FRONTIER_E4.md (not parsed; hashed for the ledger) | d2b153fe29a740b6eaf1cb46ec664bf8cd7f8953df574f56ec508109b163c857 |
| docs/frontier/FRONTIER_E6.md (not parsed; hashed for the ledger) | 8c80c12f4619e0e3afb02f0cfd90d60cdcd146acb97540c38e6fceb7ad01303f |

## 2. Claims

Verb ceiling in brackets. Type is as the write-ups label it.

| C-id | claim (short) | N-ids | strongest honest verb | type |
|---|---|---|---|---|
| C-F01 | At 17q21.31, 6.6% of the 2.217 Gb of wfmash alignment (-p 95) joins sequence more than 100 kb apart on GRCh38, so E3 was worth running | N-F001, N-F002, N-F003, N-F004 | "counts" (candidate cross-copy alignments; does not show they cause merging) | pre-registered go/no-go on inputs |
| C-F02 | A positional orthology filter (F) does not measurably improve in-SD path-walk F1 at 17q21.31, -p 95 -k 79: median gain +0.0043 against a 0.05 rule; spot check +0.0062 against 0.035; claim dropped | N-F006, N-F007, N-F012, N-F016, N-F017, N-F018, N-F019, N-F020 | "did not improve" / "claim dropped" (rules 1 and 3 fail; rule 2 holds but is within-build-pair consistency, not evidence of an effect) | pre-registered |
| C-F03 | F removes cross-copy alignments (146.9 Mb at 17q21.31, 99.6% of the chain-projectable part confirmed off-diagonal) and lowers self-revisits in 40 of 40 haplotypes, but this does not show it removes the merging that costs calls | N-F020, N-F021, N-F045, N-F018, N-F019, N-F063 | "changes the graph" (not "reduces collapse") | pre-registered rule 6 plus descriptive |
| C-F04 | Planted variants: F and M place 489 of 500 on the right copy, 1 on the wrong copy, 10 missed | N-F013, N-F014, N-F015 | "did not differ" | pre-registered (rule 4), one build per arm |
| C-F05 | 13 of 40 haplotypes (all H1) have in-SD F1 0.60-0.68 in M at -p 95 -k 79; they stay below 0.8 in every monolithic -p 95 arm; 12 of 13 recover at -p 98 | N-F022, N-F023, N-F024, N-F025, N-F026, N-F028-N-F033 | "co-occur with -p 95" (mechanism not claimed) | post hoc (the section 5 diagnostic is "mixed") |
| C-F06 | The panel median moves little because of that collapse; F's median gain on the 13 is +0.0019 | N-F027, N-F034, N-F035, N-F036, N-F037 | "is small" | descriptive / post hoc |
| C-F07 | The gain (+0.004) is about the size of build noise (spot M vs rep 1 M 0.0079; F vs F25k 0.0035) | N-F060, N-F061, N-F062 | "is comparable to" | descriptive |
| C-F08 | With path-walk as caller, chunked (windows0) minus monolithic in-SD F1 is at most 0.0023 in absolute median at both loci and settings; the 13 collapsed haplotypes stay collapsed in C | N-F068-N-F084 | "was within build noise of" | post hoc (Deviation 1 addendum), single build |
| C-F09 | Path-walk beats vg deconstruct on chunked graphs too (+0.015 to +0.098 median in-SD F1), supporting that E1's chunk advantage came from the caller | N-F071, N-F076, N-F080, N-F084 | "is consistent with" | post hoc |
| C-F10 | E4 map QC passes and the excess-copy map A(w) separates top-quartile vg deconstruct error windows: stratified AUC 0.710 (bar 0.70), interval 0.511-0.823, circular-shift p 0.0005; consistent at -p 95 -k 79 (0.708) | N-F086-N-F094, N-F112, N-F113 | "ranks error windows above non-error windows, narrowly, by the frozen rule" (not "predicts"; the truth is itself an alignment, so it cannot say which of call and truth is wrong) | pre-registered (rules 1, 3, 4) |
| C-F11 | The map does not separate from the SD annotation: SD fraction alone AUC 0.741; difference -0.030 (-0.106 to 0.034) | N-F095, N-F096, N-F097 | "did not add beyond" | pre-registered (rule 5) |
| C-F12 | No sign that the map ranks path-walk error windows (AUC 0.547, interval 0.432-0.611) | N-F098, N-F099 | "showed no evidence of" | reported-only (rule 6), descriptive |
| C-F13 | The pass is narrow and fragile: 0.010 above the bar, drops to 0.698 without three A>=0.9 windows, 17q21.31 alone 0.686; A tracks callability (Spearman -0.858) and half of A>=0.2 windows are unscorable | N-F086, N-F087, N-F109, N-F111 | "is narrow" | descriptive checks, reported whatever they show |
| C-F14 | Scorable windows: 256 of 290 (22q11.2) and 102 of 120 (17q21.31), consistent between the pre-freeze dry run and the run | N-F091, N-F114, N-F115 | "were" | pre-freeze check, descriptive |
| C-F15 | E2b: in the released HPRC p98-k311 graph, SD windows have on average 0.69 (22q11.2) and 0.64 (17q21.31) of node bp on nodes whose traversals the release alignments place at 2 or more GRCh38 loci, against 0.007 and 0.0005 outside SDs | N-F116, N-F119, N-F118, N-F121, N-F117, N-F120 | "is consistent with collapse, cannot distinguish merged paralogs from misplaced alignments" | descriptive, no rule, one graph |
| C-F16 | E6: at 100 haplotypes -x auto cut CPU to 0.48 and 0.70 of mono, peak RSS stayed 0.98 and 1.00, graph +6.4%; in-SD F1 change within replicate noise under both callers | N-F122, N-F124, N-F130, N-F139-N-F146 | "saved time, not memory" | descriptive (analysis plan fixed before runs) |
| C-F17 | E6: chunking (windows0) cut peak RSS to 0.39 of mono (longest chunk wall 0.36-0.39), stitch 2.8-2.9 s at 650 MB; deconstruct in-SD F1 +0.095/+0.132 but not beyond noise under path-walk | N-F123-N-F129, N-F137, N-F141, N-F146 | "reduced memory"; "raised vg deconstruct F1" (path-walk: "no difference beyond noise") | descriptive |
| C-F18 | E6: replicate builds of the same input differ: floors 880 (mono), 913 (monox), 300 (chunked) edits per Mb; 205 nodes and 3.2 kb at the graph level; layouts differ about 7 times (mono vs chunked 6,368 / 6,412) | N-F132-N-F134, N-F148-N-F150, N-F152-N-F154 | "differed by" (floors from one pair per layout; edit distance is not accuracy) | descriptive |

## 3. OPEN ISSUES

### 3a. Mismatches (both values given)

1. FRONTIER_E3.md arm table, F at -p 95 -k 79 median in-SD F1: write-up 0.954; recomputed 0.95345 (0.953). Mean 0.849 agrees. (N-F029; "E3 arm table" check row.) Likely the write-up rounded 0.9535 up. Does not affect any rule.
2. FRONTIER_E3.md arm table, M at -p 98 -k 79 mean: write-up 0.953; recomputed 0.95246 (0.952). Median 0.967 agrees. (N-F032.)
3. FRONTIER_E6.md noise-band wording: table says "noise band 0.005" for path-walk, text says 0.0054; recomputed 0.0054 (N-F144). Deconstruct: "needs > 0.045" in the table against recomputed 2 x 0.0223 = 0.0446 (N-F139).
4. E4 difference AUC: stored JSON -0.0304; recomputed from the two stored AUCs -0.0305. Rounding only; write-up -0.030 agrees (N-F096).

(No other write-up literal differs from the recomputation: every other number quoted in the task brief was matched; see the "Recomputation checks" table, 2 flagged rows of 61.)

### 3b. Numbers that could not be fully traced

1. `docs/results/frontier_runs/frontier_e3c_pathwalk_compare.json` is cited in FRONTIER_E3.md (Deviation 1 addendum) as the output of `e3c_compare.py` but is not in the working tree (README says `frontier_e3c_pathwalk_*.json`, which matches only the three re-call files). I recomputed the E3c table from the raw re-call files and the tier4_e3 summaries (N-F068-N-F084); all 12 values and CIs match the write-up. The compare file itself is missing, so the committed derivation is absent.
2. E4 per-window maps and labels are not committed (only aggregates in `frontier_e4_rep1.json`). The AUCs, block-bootstrap intervals, shift p values, PR AUCs, kappa, Spearman and the 0.934 AUC are read from the JSON, not recomputed. Recomputed: pooling of per-locus AUCs by pair count (0.7104), the difference, the rule 1-5 verdict and the dry-run window counts. The shift p of 0.0005 equals the floor 1/2001, so it is a bound ("p < 0.0005 resolution"), not an estimate.
3. FRONTIER_E4.md "0.0005" and the intervals depend on seed 1 and 2,000 draws; not reproducible without the raw map/label files (kept as GitHub artifacts, which expire; E3 graphs kept until 2027-03-13).
4. E6 stitch and cost figures, node counts and edit distances come from CI-run JSONs; rs-pancat-compare was not rerun. D per Mb was recomputed from D and compared_bp; the self-comparison D = 0 check is stated in the write-up (run 49164149181) but is not in `frontier_e6.json`.
5. Write-up statements with no number in the ledger and no JSON key found: E6 "reverse-complemented paths are longer (about 1.8 Mb against 1.2-1.5 Mb)"; E6 "three chunks" stitched path lengths; E4 "A strongly tied to callability" beyond the one Spearman; E3 "Tier 5 / E1 / Tier 2 numbers" quoted in section 1 (0.868, 0.942, 0.789, 0.976, HPRC p95-k79 0.616/0.565 etc.), which come from other write-ups and files outside this ledger's scope.
6. E4 section 2.1/2.4 numbers for the map (356,759 records, 6.34 GB PAF) are in `map_info`/the write-up only; the raw PAF is not available here.

### 3c. Deviations from pre-registration the write-ups list

E3 (frozen 2026-12-12 20:33 UTC):
1. Path-walk on arm C scored no calls (stitched reference path has no start offset; `pathwalk_call.py` took offset 0). Arm C is a reference arm outside the rules; verdict unchanged. Fixed 2026-12-13 and re-called post hoc (`tier4-e3c`); the spot run had no windows0 graph, so `frontier_e3c_pathwalk_p95k79_repspot1.json` holds an empty `graphs` (N-F085).
2. The section 5 diagnostic's statistic was not specified; on medians it cannot separate the branches, on means and counts it points to `-p`. Reported as mixed, no mechanism claimed; the `-p` pattern is post hoc.
3. Other disclosed changes: Fable review requested, refused for missing credits, Opus ran the second advisor pass; the go/no-go ran before freeze. The rules' wording "median" is used for rules 1-2 while the script docstring says the bootstrap is of the mean; the code bootstraps the median for the rules and reports the mean separately (checked).
4. Unplanned finding framed in the write-up as post hoc: 13 of 40 collapsed haplotypes; rule-1 median had "little room" (design choice of a median rule at 17q21.31 where 36 haplotypes are H1).

E4 (frozen 2026-12-13 16:24 UTC):
1. First full dispatch (run 49133899997) failed (doubled backslash), cancelled before any output; fix touched only the shell line; run 49134138011 reported.
2. E2c not run (impg index over 466 tracepoint files did not finish in one runner job). No E2c numbers exist.
3. Disclosed design departures, fixed before the run: GRCh38 instead of CHM13 windows; direct count from the one-to-one PAF instead of `impg query -x`; no impg cross-check; E2a per-window misses comparison dropped (E2a kept only locus totals); copy-number comparison dropped.
4. Rule 3 passes "narrowly"; the 0.70 bar applies to the primary test only.

E6 (analysis plan written before runs; not a frozen kill-rule pre-registration):
1. New replicate builds instead of "no new runs" (earlier replicate graphs expired); only surviving older pair is E3's p95k79 17q21.31 pair.
2. Not in the plan, reported as post hoc or unplanned: replicate node and length differences (205 nodes / 3.2 kb), windows0 revisit share 0.048 vs 0.112, RC-path excess edit counts.

### 3d. Single-replicate and low-n results (do not state as replicated)

- E3: every arm at every locus/setting is one build; the only replicate is the spot check (M and F, 17q21.31, -p 95 -k 79). The 4 H2 haplotypes cannot support an H2 statement (H2 median +0.0046, n=4). E3c is one build per setting. Planted check is one build per arm (500 variants, one seed). Panel is 20 people / 40 haplotypes, 36 H1.
- E4: one run (rep 1); labels from one build per setting (the 17q21.31 spot build gives kappa 0.947 for that locus and setting only). 17q21.31 has 25 error windows in 3 blocks; the effective sample size is the number of duplication blocks (6 at 22q11.2 and 3 at 17q21.31 hold both classes), not windows. Intervals include 0.5 for several reported-only analyses.
- E2b: one released graph, one locus pair, descriptive; 17q21.31 other-chromosome counter absent (zero).
- E6: two builds per layout (one pair gives each floor), one locus, one setting; the noise band for the F1 reading is from a single replicate pair; 40-vs-100 comparisons mix panel size, mapping mode (switch at 50 sequences) and runner hardware; truth covers 40 of 100 haplotypes; the E3 40-haplotype floor (2,823) is a different setting and not comparable.

### 3e. Method notes for the next maintainer

- Per-haplotype in-SD F1 excludes haplotypes with no in-SD truth record (`n_sd = 0`), as `e3_analyse.per_hap` does; all 40 have truth here.
- The people bootstrap resamples people, not haplotypes, so H1/H2 pairs move together; this reproduces `e3_analyse.boot_mean` exactly (same seed and call order), which is why the intervals match to 4 decimals.
- Memory (user context) was not used; nothing in the ledger came from it.
