# Evidence ledger: chunking half

Generated from `docs/paper/ledger/chunking.py` (run from the repo root, stdlib only). Sources: committed files under `docs/results/` only (the e3/e6 Tier 4 files are excluded). Every value is computed in the script; the write-up cells in the check table are typed claims compared with the files.

## 1. Table of numbers (script output)

| N-id | value | unit | what it is | source file + key path / computation |
|---|---|---|---|---|
| N-C001 | 10,382 | nodes | Pilot monolithic graph, nodes, chr21:20-21 Mb, 4 haps + GRCh38 (5 paths), -p 90 -s 5000 -K 19 -k 29, 1 run | docs/results/recombination_chunks_comparison.json ["monolithic"]["nodes"] |
| N-C002 | 1,006,549 | bp | Pilot monolithic graph, node sequence | docs/results/recombination_chunks_comparison.json ["monolithic"]["total_bp"] |
| N-C003 | 10,396 | nodes | Pilot windows (400 kb, 50 kb overlap, 3 chunks), nodes | docs/results/recombination_chunks_comparison.json ["windows"]["nodes"] |
| N-C004 | 1,011,272 | bp | Pilot windows, node sequence | docs/results/recombination_chunks_comparison.json ["windows"]["total_bp"] |
| N-C005 | 10,387 | nodes | Pilot hotspots300k (3 chunks, no overlap), nodes | docs/results/recombination_chunks_comparison.json ["hotspots300k"]["nodes"] |
| N-C006 | 1,006,563 | bp | Pilot hotspots300k, node sequence | docs/results/recombination_chunks_comparison.json ["hotspots300k"]["total_bp"] |
| N-C007 | 10,406 | nodes | Pilot hotspots50 (10 chunks), nodes | docs/results/recombination_chunks_comparison.json ["hotspots"]["nodes"] |
| N-C008 | 1,006,553 | bp | Pilot hotspots50, node sequence | docs/results/recombination_chunks_comparison.json ["hotspots"]["total_bp"] |
| N-C009 | 14 | nodes | Pilot extra nodes, windows minus monolithic (write-up: 14) | computed: windows nodes - mono nodes; from docs/results/recombination_chunks_comparison.json ["windows"]["nodes"]; docs/results/recombination_chunks_comparison.json ["monolithic"]["nodes"] |
| N-C010 | 5 | nodes | Pilot extra nodes, hotspots300k minus monolithic (write-up: 5) | computed: hotspots300k nodes - mono nodes; from docs/results/recombination_chunks_comparison.json ["hotspots300k"]["nodes"]; docs/results/recombination_chunks_comparison.json ["monolithic"]["nodes"] |
| N-C011 | 4,723 | bp | Pilot extra node sequence, windows minus monolithic (write-up: 4,723) | computed: windows total_bp - mono total_bp; from docs/results/recombination_chunks_comparison.json ["windows"]["total_bp"]; docs/results/recombination_chunks_comparison.json ["monolithic"]["total_bp"] |
| N-C012 | 14 | bp | Pilot extra node sequence, hotspots300k minus monolithic (write-up: 14) | computed: hotspots300k total_bp - mono total_bp; from docs/results/recombination_chunks_comparison.json ["hotspots300k"]["total_bp"]; docs/results/recombination_chunks_comparison.json ["monolithic"]["total_bp"] |
| N-C013 | 4 | bp | Pilot extra node sequence, hotspots50 minus monolithic | computed: hotspots50 total_bp - mono total_bp; from docs/results/recombination_chunks_comparison.json ["hotspots"]["total_bp"]; docs/results/recombination_chunks_comparison.json ["monolithic"]["total_bp"] |
| N-C014 | 0.9975 | F1 | Pilot exact-match variant F1 vs monolithic (3,754 calls), windows | docs/results/recombination_chunks_comparison.json ["windows"]["variants_vs_monolithic"]["f1"] |
| N-C015 | 24/24 | matched/total | Pilot SVs (50 bp+) matched exactly, windows | computed: tp/truth; from docs/results/recombination_chunks_comparison.json ["windows"]["variants_by_class"]["sv_50bp+"] |
| N-C016 | 276.9 | s | Pilot PGGB wall, all chunks summed, windows | docs/results/recombination_chunks_comparison.json ["windows"]["sum_wall_s"] |
| N-C017 | 100.0 | s | Pilot PGGB wall, longest chunk, windows | docs/results/recombination_chunks_comparison.json ["windows"]["max_chunk_wall_s"] |
| N-C018 | 2/2; 5/5 | count | Pilot boundaries PASS / haplotypes identical, windows | computed: fields; from docs/results/recombination_chunks_comparison.json ["windows"]["boundaries_pass"]; docs/results/recombination_chunks_comparison.json ["windows"]["haplotypes_identical_to_monolithic"] |
| N-C019 | 0.9979 | F1 | Pilot exact-match variant F1 vs monolithic (3,754 calls), hotspots300k | docs/results/recombination_chunks_comparison.json ["hotspots300k"]["variants_vs_monolithic"]["f1"] |
| N-C020 | 24/24 | matched/total | Pilot SVs (50 bp+) matched exactly, hotspots300k | computed: tp/truth; from docs/results/recombination_chunks_comparison.json ["hotspots300k"]["variants_by_class"]["sv_50bp+"] |
| N-C021 | 274.6 | s | Pilot PGGB wall, all chunks summed, hotspots300k | docs/results/recombination_chunks_comparison.json ["hotspots300k"]["sum_wall_s"] |
| N-C022 | 94.9 | s | Pilot PGGB wall, longest chunk, hotspots300k | docs/results/recombination_chunks_comparison.json ["hotspots300k"]["max_chunk_wall_s"] |
| N-C023 | 2/2; 5/5 | count | Pilot boundaries PASS / haplotypes identical, hotspots300k | computed: fields; from docs/results/recombination_chunks_comparison.json ["hotspots300k"]["boundaries_pass"]; docs/results/recombination_chunks_comparison.json ["hotspots300k"]["haplotypes_identical_to_monolithic"] |
| N-C024 | 0.9981 | F1 | Pilot exact-match variant F1 vs monolithic (3,754 calls), hotspots50 | docs/results/recombination_chunks_comparison.json ["hotspots"]["variants_vs_monolithic"]["f1"] |
| N-C025 | 21/24 | matched/total | Pilot SVs (50 bp+) matched exactly, hotspots50 | computed: tp/truth; from docs/results/recombination_chunks_comparison.json ["hotspots"]["variants_by_class"]["sv_50bp+"] |
| N-C026 | 712.8 | s | Pilot PGGB wall, all chunks summed, hotspots50 | docs/results/recombination_chunks_comparison.json ["hotspots"]["sum_wall_s"] |
| N-C027 | 87.3 | s | Pilot PGGB wall, longest chunk, hotspots50 | docs/results/recombination_chunks_comparison.json ["hotspots"]["max_chunk_wall_s"] |
| N-C028 | 9/9; 5/5 | count | Pilot boundaries PASS / haplotypes identical, hotspots50 | computed: fields; from docs/results/recombination_chunks_comparison.json ["hotspots"]["boundaries_pass"]; docs/results/recombination_chunks_comparison.json ["hotspots"]["haplotypes_identical_to_monolithic"] |
| N-C029 | 141.6 | s | Pilot monolithic wall | docs/results/recombination_chunks_comparison.json ["monolithic"]["wall_s"] |
| N-C030 | 2.6 | ratio | Pilot total compute, 10 chunks / 3 hotspot chunks (write-up: 2.6x) | computed: hotspots50 sum_wall / hotspots300k sum_wall; from docs/results/recombination_chunks_comparison.json ["hotspots"]["sum_wall_s"]; docs/results/recombination_chunks_comparison.json ["hotspots300k"]["sum_wall_s"] |
| N-C031 | 5.0 | ratio | Pilot total compute, 10 chunks / monolithic wall (write-up: 5x) | computed: hotspots50 sum_wall / mono wall; from docs/results/recombination_chunks_comparison.json ["hotspots"]["sum_wall_s"]; docs/results/recombination_chunks_comparison.json ["monolithic"]["wall_s"] |
| N-C032 | 4,744 / 4,697 / 4,697 | bp | Tier 1 extra node sequence, windows (50 kb overlap), vs own-replicate monolithic, reps 1/2/3 (N=4 haps+GRCh38) | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows"]["excess_bp"] |
| N-C033 | 4,723 / 4,723 / 4,723 | bp | Tier 1 extra node sequence within 10 kb of a cut (seam extra bp), windows (50 kb overlap), reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows"]["excess_bp_within_10kb_of_cut"] |
| N-C034 | 0.9980 / 0.9975 / 0.9975 | F1 | Tier 1 truvari F1 vs monolithic, windows (50 kb overlap), reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows"]["truvari_f1"] |
| N-C035 | 7 / 7 / 7 | count | Tier 1 truvari FN within 10 kb of a cut, windows (50 kb overlap), reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows"]["truvari_fn_within_10kb"] |
| N-C036 | 393 / 326 / 317 | s | Tier 1 CPU, all chunks, windows (50 kb overlap), reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows"]["cpu_sum_s"] |
| N-C037 | 99 / 87 / 79 | s | Tier 1 longest chunk wall, windows (50 kb overlap), reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows"]["max_chunk_wall_s"] |
| N-C038 | 2/2, 5/5 | s | Tier 1 seams PASS / haplotypes identical, windows (50 kb overlap), rep1 | computed: fields; from docs/results/tier1_controls.json ["replicates"]["rep1"]["windows"]["boundaries_pass"] |
| N-C039 | 0 / 0 / 0 | count | Tier 1 SVs (50 bp+) missed by truvari, windows (50 kb overlap), reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows"]["truvari_sv_fn"] |
| N-C040 | -22 / -48 / -69 | bp | Tier 1 extra node sequence, windows0, vs own-replicate monolithic, reps 1/2/3 (N=4 haps+GRCh38) | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows0"]["excess_bp"] |
| N-C041 | 0 / 0 / 0 | bp | Tier 1 extra node sequence within 10 kb of a cut (seam extra bp), windows0, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows0"]["excess_bp_within_10kb_of_cut"] |
| N-C042 | 0.9993 / 0.9987 / 0.9988 | F1 | Tier 1 truvari F1 vs monolithic, windows0, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows0"]["truvari_f1"] |
| N-C043 | 0 / 0 / 0 | count | Tier 1 truvari FN within 10 kb of a cut, windows0, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows0"]["truvari_fn_within_10kb"] |
| N-C044 | 359 / 308 / 314 | s | Tier 1 CPU, all chunks, windows0, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows0"]["cpu_sum_s"] |
| N-C045 | 91 / 78 / 77 | s | Tier 1 longest chunk wall, windows0, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows0"]["max_chunk_wall_s"] |
| N-C046 | 2/2, 5/5 | s | Tier 1 seams PASS / haplotypes identical, windows0, rep1 | computed: fields; from docs/results/tier1_controls.json ["replicates"]["rep1"]["windows0"]["boundaries_pass"] |
| N-C047 | 0 / 0 / 0 | count | Tier 1 SVs (50 bp+) missed by truvari, windows0, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows0"]["truvari_sv_fn"] |
| N-C048 | 8 / -39 / -12 | bp | Tier 1 extra node sequence, hotspots300, vs own-replicate monolithic, reps 1/2/3 (N=4 haps+GRCh38) | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots300"]["excess_bp"] |
| N-C049 | 0 / 0 / 0 | bp | Tier 1 extra node sequence within 10 kb of a cut (seam extra bp), hotspots300, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots300"]["excess_bp_within_10kb_of_cut"] |
| N-C050 | 0.9985 / 0.9980 / 0.9976 | F1 | Tier 1 truvari F1 vs monolithic, hotspots300, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots300"]["truvari_f1"] |
| N-C051 | 0 / 0 / 0 | count | Tier 1 truvari FN within 10 kb of a cut, hotspots300, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots300"]["truvari_fn_within_10kb"] |
| N-C052 | 361 / 309 / 312 | s | Tier 1 CPU, all chunks, hotspots300, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots300"]["cpu_sum_s"] |
| N-C053 | 90 / 78 / 78 | s | Tier 1 longest chunk wall, hotspots300, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots300"]["max_chunk_wall_s"] |
| N-C054 | 2/2, 5/5 | s | Tier 1 seams PASS / haplotypes identical, hotspots300, rep1 | computed: fields; from docs/results/tier1_controls.json ["replicates"]["rep1"]["hotspots300"]["boundaries_pass"] |
| N-C055 | 0 / 0 / 0 | count | Tier 1 SVs (50 bp+) missed by truvari, hotspots300, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots300"]["truvari_sv_fn"] |
| N-C056 | 5 / 5 / -48 | bp | Tier 1 extra node sequence, hotspots50, vs own-replicate monolithic, reps 1/2/3 (N=4 haps+GRCh38) | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots50"]["excess_bp"] |
| N-C057 | 0 / 0 / 0 | bp | Tier 1 extra node sequence within 10 kb of a cut (seam extra bp), hotspots50, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots50"]["excess_bp_within_10kb_of_cut"] |
| N-C058 | 0.9992 / 0.9992 / 0.9989 | F1 | Tier 1 truvari F1 vs monolithic, hotspots50, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots50"]["truvari_f1"] |
| N-C059 | 0 / 0 / 0 | count | Tier 1 truvari FN within 10 kb of a cut, hotspots50, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots50"]["truvari_fn_within_10kb"] |
| N-C060 | 651 / 586 / 584 | s | Tier 1 CPU, all chunks, hotspots50, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots50"]["cpu_sum_s"] |
| N-C061 | 84 / 71 / 73 | s | Tier 1 longest chunk wall, hotspots50, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots50"]["max_chunk_wall_s"] |
| N-C062 | 9/9, 5/5 | s | Tier 1 seams PASS / haplotypes identical, hotspots50, rep1 | computed: fields; from docs/results/tier1_controls.json ["replicates"]["rep1"]["hotspots50"]["boundaries_pass"] |
| N-C063 | 0 / 0 / 0 | count | Tier 1 SVs (50 bp+) missed by truvari, hotspots50, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots50"]["truvari_sv_fn"] |
| N-C064 | 10,386 / 10,395 / 10,395 | nodes | Tier 1 monolithic nodes, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["monolithic"]["nodes"] |
| N-C065 | 1,006,528 / 1,006,575 / 1,006,575 | bp | Tier 1 monolithic node sequence, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["monolithic"]["node_bp"] |
| N-C066 | 135 / 122 / 112 | s | Tier 1 monolithic wall, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["monolithic"]["wall_s"] |
| N-C067 | 266 / 229 / 221 | s | Tier 1 monolithic CPU, reps 1/2/3 | docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["monolithic"]["cpu_s"] |
| N-C068 | 9 | nodes | Replicate noise: spread of node count across 3 monolithic builds of the same input (write-up: 9) | computed: max-min nodes over rep1-3; from docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["monolithic"]["nodes"] |
| N-C069 | 47 | bp | Replicate noise: spread of node sequence across 3 monolithic builds (write-up: 47) | computed: max-min node_bp over rep1-3; from docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["monolithic"]["node_bp"] |
| N-C070 | 0.9995 / 0.9995 / 1.0000 | F1 | Tier 1 truvari F1 between monolithic builds: rep1v2 / rep1v3 / rep2v3 | docs/results/tier1_controls.json ["monolithic_vs_monolithic_truvari_f1"]["rep1_vs_rep2/rep1_vs_rep3/rep2_vs_rep3"] |
| N-C071 | 1.35 / 1.34 / 1.42 | ratio | Tier 1 CPU ratio chunked/monolithic (same replicate), windows0, reps 1/2/3 (write-up: 3 chunks 1.3-1.4x, 10 chunks 2.4-2.6x) | computed: cpu_sum_s / monolithic cpu_s per rep; from docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows0"]["cpu_sum_s"]; docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["monolithic"]["cpu_s"] |
| N-C072 | 1.36 / 1.35 / 1.41 | ratio | Tier 1 CPU ratio chunked/monolithic (same replicate), hotspots300, reps 1/2/3 (write-up: 3 chunks 1.3-1.4x, 10 chunks 2.4-2.6x) | computed: cpu_sum_s / monolithic cpu_s per rep; from docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots300"]["cpu_sum_s"]; docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["monolithic"]["cpu_s"] |
| N-C073 | 2.45 / 2.56 / 2.64 | ratio | Tier 1 CPU ratio chunked/monolithic (same replicate), hotspots50, reps 1/2/3 (write-up: 3 chunks 1.3-1.4x, 10 chunks 2.4-2.6x) | computed: cpu_sum_s / monolithic cpu_s per rep; from docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots50"]["cpu_sum_s"]; docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["monolithic"]["cpu_s"] |
| N-C074 | -93 to 163 | bp | Random cut sets (n=20, seed 1): range of extra node sequence, recorded | computed: stored range; from docs/results/tier1_controls.json ["random_cuts"]["excess_bp_range"] |
| N-C075 | -93 / 163 | bp | Random cut sets rep1: min / max extra node sequence (recomputed; write-up -93 to +163) | computed: min,max of random_01..20 excess_bp; from docs/results/tier1_controls.json ["replicates"]["rep1"]["random_01"]["excess_bp"] |
| N-C076 | 26 | bp | Random cut sets rep1: median absolute extra node sequence (recomputed; write-up 26) | computed: median /excess_bp/; from docs/results/tier1_controls.json ["replicates"]["rep1"]["random_01"]["excess_bp"] |
| N-C077 | 0.9960 / 0.9999 | F1 | Random cut sets rep1: min / max truvari F1 (recomputed; write-up 0.9960 to 0.9999) | computed: min,max truvari_f1; from docs/results/tier1_controls.json ["replicates"]["rep1"]["random_01"]["truvari_f1"] |
| N-C078 | 0.9984 | F1 | Random cut sets rep1: median truvari F1 (recomputed; write-up 0.9984) | computed: median truvari_f1; from docs/results/tier1_controls.json ["replicates"]["rep1"]["random_01"]["truvari_f1"] |
| N-C079 | 18 | sets | Random cut sets rep1 with near-cut excess = 0 (write-up: 18 of 20) | computed: count excess_bp_within_10kb_of_cut == 0; from docs/results/tier1_controls.json ["replicates"]["rep1"]["random_01"]["excess_bp_within_10kb_of_cut"] |
| N-C080 | 21 / -22 | bp | Random cut sets rep1: near-cut excess of the nonzero sets | computed: nonzero near-cut values; from docs/results/tier1_controls.json ["replicates"]["rep1"]["random_01"]["excess_bp_within_10kb_of_cut"] |
| N-C081 | 14 | sets | Hotspots300 rep1 beats random sets on /extra node sequence/ (write-up: 14 of 20; rule: >=19 of 20) | computed: count /random excess/ > /hotspots300 excess/; from docs/results/tier1_controls.json ["replicates"]["rep1"]["hotspots300"]["excess_bp"] |
| N-C082 | 0.9985 | F1 | Hotspots300 rep1 truvari F1 (write-up 0.9985) vs random median | docs/results/tier1_controls.json ["replicates"]["rep1"]["hotspots300"]["truvari_f1"] |
| N-C083 | 3 | reps | windows0 F1 > hotspots300 F1 in how many of 3 replicates (write-up: all 3) | computed: count rep: windows0 f1 > hotspots300 f1; from docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows0"]["truvari_f1"]; docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["hotspots300"]["truvari_f1"] |
| N-C084 | 2 ; 0.9965 | bp ; F1 | Tier 1 shift50 (1 run): extra node sequence / truvari F1 | computed: fields; from docs/results/tier1_controls.json ["replicates"]["rep1"]["shift50"]["excess_bp"]; docs/results/tier1_controls.json ["replicates"]["rep1"]["shift50"]["truvari_f1"] |
| N-C085 | -22 | bp | Tier 1 shift50 (1 run): near-cut extra bp | docs/results/tier1_controls.json ["replicates"]["rep1"]["shift50"]["excess_bp_within_10kb_of_cut"] |
| N-C086 | 2 ; 0.9964 | bp ; F1 | Tier 1 shift100 (1 run): extra node sequence / truvari F1 | computed: fields; from docs/results/tier1_controls.json ["replicates"]["rep1"]["shift100"]["excess_bp"]; docs/results/tier1_controls.json ["replicates"]["rep1"]["shift100"]["truvari_f1"] |
| N-C087 | 21 | bp | Tier 1 shift100 (1 run): near-cut extra bp | docs/results/tier1_controls.json ["replicates"]["rep1"]["shift100"]["excess_bp_within_10kb_of_cut"] |
| N-C088 | 968 / 969 | MB | Tier 1 peak memory of chunked builds (min / max of reported per-chunking max) across all chunkings and reps | computed: min/max max_peak_rss_mb over reps x 4 chunkings (per-build counts '123 of 126' not in file); from docs/results/tier1_controls.json ["replicates"]["rep1/rep2/rep3"]["windows0"]["max_peak_rss_mb"] |
| N-C089 | 12,455,138 | bp | seqwish -B 10M (what pggb passes), 22q11.2 graph, rerun seqwish on saved alignments (write-up text: 12.3 Mb) | docs/results/tier2.json ["seqwish_batch_bug"]["graph_length_bp"]["r22"]["10M"] |
| N-C090 | 4,366,871 | bp | seqwish -B 30000000, 22q11.2 graph (write-up text: 4.3 Mb) | docs/results/tier2.json ["seqwish_batch_bug"]["graph_length_bp"]["r22"]["30000000"] |
| N-C091 | 12.46 / 4.37 | Mb | seqwish -B 10M vs numeric, 22q11.2, in Mb (computed) | computed: bp / 1e6; from docs/results/tier2.json ["seqwish_batch_bug"]["graph_length_bp"]["r22"]["10M/30000000"] |
| N-C092 | 2,281,318 | bp | seqwish -B 10M, 17q21.31 graph length | docs/results/tier2.json ["seqwish_batch_bug"]["graph_length_bp"]["r17"]["10M"] |
| N-C093 | 2,281,318 | bp | seqwish -B 1000000, 17q21.31 graph length | docs/results/tier2.json ["seqwish_batch_bug"]["graph_length_bp"]["r17"]["1000000"] |
| N-C094 | 1,849,589 | bp | seqwish -B 2000000, 17q21.31 graph length | docs/results/tier2.json ["seqwish_batch_bug"]["graph_length_bp"]["r17"]["2000000"] |
| N-C095 | 1,379,791 | bp | seqwish -B 10000000, 17q21.31 graph length | docs/results/tier2.json ["seqwish_batch_bug"]["graph_length_bp"]["r17"]["10000000"] |
| N-C096 | 1,379,791 | bp | seqwish -B 30000000, 17q21.31 graph length | docs/results/tier2.json ["seqwish_batch_bug"]["graph_length_bp"]["r17"]["30000000"] |
| N-C097 | 10,385 ; 1,006,527 | nodes ; bp | chr21 monolithic check N5_fixed: nodes / node sequence | computed: fields; from docs/results/tier2.json ["seqwish_batch_bug"]["chr21_mono_check"]["N5_fixed"]["nodes"] |
| N-C098 | 22,830 ; 1,013,665 | nodes ; bp | chr21 monolithic check N40_fixed: nodes / node sequence | computed: fields; from docs/results/tier2.json ["seqwish_batch_bug"]["chr21_mono_check"]["N40_fixed"]["nodes"] |
| N-C099 | 22,898 ; 1,013,701 | nodes ; bp | chr21 monolithic check N40_rep1_default: nodes / node sequence | computed: fields; from docs/results/tier2.json ["seqwish_batch_bug"]["chr21_mono_check"]["N40_rep1_default"]["nodes"] |
| N-C100 | 13,362 / 13,449 | nodes | Tier 2 monolithic N=10 (+GRCh38), nodes, rep1 / rep2 (tier2.json scaling_rep1 / scaling_rep2) | computed: mono.nodes rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["mono"]["nodes"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["mono"]["nodes"] |
| N-C101 | 1,008,347 / 1,008,401 | bp | Tier 2 monolithic N=10, node sequence, rep1 / rep2 | computed: mono.bp; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["mono"]["bp"] |
| N-C102 | 163 / 167 | s | Tier 2 monolithic N=10, wall, rep1 / rep2 | computed: mono.wall; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["mono"]["wall"] |
| N-C103 | 364 / 401 | s | Tier 2 monolithic N=10, CPU, rep1 / rep2 | computed: mono.cpu; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["mono"]["cpu"] |
| N-C104 | 972 / 973 | MB | Tier 2 monolithic N=10, peak memory, rep1 / rep2 | computed: mono.rss; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["mono"]["rss"] |
| N-C105 | 87 ; 54 | nodes ; bp | Replicate noise, N=10: /nodes rep1 - rep2/ / /bp rep1 - rep2/ between two monolithic builds (Tier 2 pair) | computed: abs differences; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["mono"]["nodes"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["mono"]["nodes"] |
| N-C106 | 0.9960 | F1 | Monolithic rep1 vs rep2 truvari F1, N=10 (Tier 2) | docs/results/tier2.json ["scaling_mono_rep1_vs_rep2_f1"]["N10"] |
| N-C107 | 0 / 0 | bp | Tier 2 N=10, windows0, extra node sequence within 10 kb of a cut (seam extra bp), rep1 / rep2 | computed: windows0.excess_bp_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["windows0"]["excess_bp_near"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["windows0"]["excess_bp_near"] |
| N-C108 | 1 / -57 | bp | Tier 2 N=10, windows0, extra node sequence total, rep1 / rep2 | computed: windows0.excess_bp_total rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["windows0"]["excess_bp_total"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["windows0"]["excess_bp_total"] |
| N-C109 | 0.9982 / 0.9964 | F1 | Tier 2 N=10, windows0, truvari F1 vs own-replicate monolithic, rep1 / rep2 | computed: windows0.f1 rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["windows0"]["f1"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["windows0"]["f1"] |
| N-C110 | 0 / 0 | count | Tier 2 N=10, windows0, truvari FN within 10 kb of a cut, rep1 / rep2 | computed: windows0.fn_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["windows0"]["fn_near"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["windows0"]["fn_near"] |
| N-C111 | 0 / 0 | count | Tier 2 N=10, windows0, SVs (50 bp+) missed, rep1 / rep2 | computed: windows0.sv_fn rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["windows0"]["sv_fn"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["windows0"]["sv_fn"] |
| N-C112 | 456 / 602 | s | Tier 2 N=10, windows0, CPU all chunks, rep1 / rep2 | computed: windows0.cpu_sum rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["windows0"]["cpu_sum"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["windows0"]["cpu_sum"] |
| N-C113 | 93 / 129 | s | Tier 2 N=10, windows0, longest chunk wall, rep1 / rep2 | computed: windows0.max_wall rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["windows0"]["max_wall"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["windows0"]["max_wall"] |
| N-C114 | 969 / 968 | MB | Tier 2 N=10, windows0, peak memory per chunk, rep1 / rep2 | computed: windows0.max_rss rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["windows0"]["max_rss"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["windows0"]["max_rss"] |
| N-C115 | 0 / 0 | bp | Tier 2 N=10, hotspots300, extra node sequence within 10 kb of a cut (seam extra bp), rep1 / rep2 | computed: hotspots300.excess_bp_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["hotspots300"]["excess_bp_near"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["hotspots300"]["excess_bp_near"] |
| N-C116 | 20 / -163 | bp | Tier 2 N=10, hotspots300, extra node sequence total, rep1 / rep2 | computed: hotspots300.excess_bp_total rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["hotspots300"]["excess_bp_total"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["hotspots300"]["excess_bp_total"] |
| N-C117 | 0.9977 / 0.9966 | F1 | Tier 2 N=10, hotspots300, truvari F1 vs own-replicate monolithic, rep1 / rep2 | computed: hotspots300.f1 rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["hotspots300"]["f1"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["hotspots300"]["f1"] |
| N-C118 | 0 / 0 | count | Tier 2 N=10, hotspots300, truvari FN within 10 kb of a cut, rep1 / rep2 | computed: hotspots300.fn_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["hotspots300"]["fn_near"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["hotspots300"]["fn_near"] |
| N-C119 | 0 / 0 | count | Tier 2 N=10, hotspots300, SVs (50 bp+) missed, rep1 / rep2 | computed: hotspots300.sv_fn rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["hotspots300"]["sv_fn"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["hotspots300"]["sv_fn"] |
| N-C120 | 469 / 567 | s | Tier 2 N=10, hotspots300, CPU all chunks, rep1 / rep2 | computed: hotspots300.cpu_sum rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["hotspots300"]["cpu_sum"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["hotspots300"]["cpu_sum"] |
| N-C121 | 96 / 115 | s | Tier 2 N=10, hotspots300, longest chunk wall, rep1 / rep2 | computed: hotspots300.max_wall rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["hotspots300"]["max_wall"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["hotspots300"]["max_wall"] |
| N-C122 | 968 / 969 | MB | Tier 2 N=10, hotspots300, peak memory per chunk, rep1 / rep2 | computed: hotspots300.max_rss rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["hotspots300"]["max_rss"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["hotspots300"]["max_rss"] |
| N-C123 | 101 / 100 | bp | Tier 2 N=10, hotspots50, extra node sequence within 10 kb of a cut (seam extra bp), rep1 / rep2 | computed: hotspots50.excess_bp_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["hotspots50"]["excess_bp_near"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["hotspots50"]["excess_bp_near"] |
| N-C124 | -44 / -127 | bp | Tier 2 N=10, hotspots50, extra node sequence total, rep1 / rep2 | computed: hotspots50.excess_bp_total rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["hotspots50"]["excess_bp_total"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["hotspots50"]["excess_bp_total"] |
| N-C125 | 0.9951 / 0.9961 | F1 | Tier 2 N=10, hotspots50, truvari F1 vs own-replicate monolithic, rep1 / rep2 | computed: hotspots50.f1 rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["hotspots50"]["f1"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["hotspots50"]["f1"] |
| N-C126 | 3 / 2 | count | Tier 2 N=10, hotspots50, truvari FN within 10 kb of a cut, rep1 / rep2 | computed: hotspots50.fn_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["hotspots50"]["fn_near"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["hotspots50"]["fn_near"] |
| N-C127 | 3 / 0 | count | Tier 2 N=10, hotspots50, SVs (50 bp+) missed, rep1 / rep2 | computed: hotspots50.sv_fn rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["hotspots50"]["sv_fn"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["hotspots50"]["sv_fn"] |
| N-C128 | 663 / 876 | s | Tier 2 N=10, hotspots50, CPU all chunks, rep1 / rep2 | computed: hotspots50.cpu_sum rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["hotspots50"]["cpu_sum"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["hotspots50"]["cpu_sum"] |
| N-C129 | 79 / 101 | s | Tier 2 N=10, hotspots50, longest chunk wall, rep1 / rep2 | computed: hotspots50.max_wall rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["hotspots50"]["max_wall"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["hotspots50"]["max_wall"] |
| N-C130 | 968 / 968 | MB | Tier 2 N=10, hotspots50, peak memory per chunk, rep1 / rep2 | computed: hotspots50.max_rss rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["hotspots50"]["max_rss"]; docs/results/tier2.json ["scaling_rep2"]["N10"]["hotspots50"]["max_rss"] |
| N-C131 | 18,214 / 18,196 | nodes | Tier 2 monolithic N=20 (+GRCh38), nodes, rep1 / rep2 (tier2.json scaling_rep1 / scaling_rep2) | computed: mono.nodes rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["mono"]["nodes"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["mono"]["nodes"] |
| N-C132 | 1,011,283 / 1,011,251 | bp | Tier 2 monolithic N=20, node sequence, rep1 / rep2 | computed: mono.bp; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["mono"]["bp"] |
| N-C133 | 250 / 330 | s | Tier 2 monolithic N=20, wall, rep1 / rep2 | computed: mono.wall; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["mono"]["wall"] |
| N-C134 | 708 / 940 | s | Tier 2 monolithic N=20, CPU, rep1 / rep2 | computed: mono.cpu; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["mono"]["cpu"] |
| N-C135 | 1,197 / 1,203 | MB | Tier 2 monolithic N=20, peak memory, rep1 / rep2 | computed: mono.rss; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["mono"]["rss"] |
| N-C136 | 18 ; 32 | nodes ; bp | Replicate noise, N=20: /nodes rep1 - rep2/ / /bp rep1 - rep2/ between two monolithic builds (Tier 2 pair) | computed: abs differences; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["mono"]["nodes"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["mono"]["nodes"] |
| N-C137 | 0.9914 | F1 | Monolithic rep1 vs rep2 truvari F1, N=20 (Tier 2) | docs/results/tier2.json ["scaling_mono_rep1_vs_rep2_f1"]["N20"] |
| N-C138 | 0 / 1 | bp | Tier 2 N=20, windows0, extra node sequence within 10 kb of a cut (seam extra bp), rep1 / rep2 | computed: windows0.excess_bp_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["windows0"]["excess_bp_near"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["windows0"]["excess_bp_near"] |
| N-C139 | 7 / 36 | bp | Tier 2 N=20, windows0, extra node sequence total, rep1 / rep2 | computed: windows0.excess_bp_total rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["windows0"]["excess_bp_total"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["windows0"]["excess_bp_total"] |
| N-C140 | 0.9978 / 0.9933 | F1 | Tier 2 N=20, windows0, truvari F1 vs own-replicate monolithic, rep1 / rep2 | computed: windows0.f1 rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["windows0"]["f1"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["windows0"]["f1"] |
| N-C141 | 7 / 3 | count | Tier 2 N=20, windows0, truvari FN within 10 kb of a cut, rep1 / rep2 | computed: windows0.fn_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["windows0"]["fn_near"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["windows0"]["fn_near"] |
| N-C142 | 0 / 2 | count | Tier 2 N=20, windows0, SVs (50 bp+) missed, rep1 / rep2 | computed: windows0.sv_fn rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["windows0"]["sv_fn"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["windows0"]["sv_fn"] |
| N-C143 | 798 / 1,039 | s | Tier 2 N=20, windows0, CPU all chunks, rep1 / rep2 | computed: windows0.cpu_sum rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["windows0"]["cpu_sum"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["windows0"]["cpu_sum"] |
| N-C144 | 123 / 156 | s | Tier 2 N=20, windows0, longest chunk wall, rep1 / rep2 | computed: windows0.max_wall rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["windows0"]["max_wall"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["windows0"]["max_wall"] |
| N-C145 | 970 / 970 | MB | Tier 2 N=20, windows0, peak memory per chunk, rep1 / rep2 | computed: windows0.max_rss rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["windows0"]["max_rss"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["windows0"]["max_rss"] |
| N-C146 | -2 / 5 | bp | Tier 2 N=20, hotspots300, extra node sequence within 10 kb of a cut (seam extra bp), rep1 / rep2 | computed: hotspots300.excess_bp_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["hotspots300"]["excess_bp_near"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["hotspots300"]["excess_bp_near"] |
| N-C147 | -24 / 39 | bp | Tier 2 N=20, hotspots300, extra node sequence total, rep1 / rep2 | computed: hotspots300.excess_bp_total rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["hotspots300"]["excess_bp_total"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["hotspots300"]["excess_bp_total"] |
| N-C148 | 0.9930 / 0.9936 | F1 | Tier 2 N=20, hotspots300, truvari F1 vs own-replicate monolithic, rep1 / rep2 | computed: hotspots300.f1 rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["hotspots300"]["f1"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["hotspots300"]["f1"] |
| N-C149 | 6 / 9 | count | Tier 2 N=20, hotspots300, truvari FN within 10 kb of a cut, rep1 / rep2 | computed: hotspots300.fn_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["hotspots300"]["fn_near"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["hotspots300"]["fn_near"] |
| N-C150 | 1 / 2 | count | Tier 2 N=20, hotspots300, SVs (50 bp+) missed, rep1 / rep2 | computed: hotspots300.sv_fn rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["hotspots300"]["sv_fn"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["hotspots300"]["sv_fn"] |
| N-C151 | 780 / 1,006 | s | Tier 2 N=20, hotspots300, CPU all chunks, rep1 / rep2 | computed: hotspots300.cpu_sum rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["hotspots300"]["cpu_sum"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["hotspots300"]["cpu_sum"] |
| N-C152 | 123 / 155 | s | Tier 2 N=20, hotspots300, longest chunk wall, rep1 / rep2 | computed: hotspots300.max_wall rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["hotspots300"]["max_wall"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["hotspots300"]["max_wall"] |
| N-C153 | 969 / 969 | MB | Tier 2 N=20, hotspots300, peak memory per chunk, rep1 / rep2 | computed: hotspots300.max_rss rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["hotspots300"]["max_rss"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["hotspots300"]["max_rss"] |
| N-C154 | 50 / 60 | bp | Tier 2 N=20, hotspots50, extra node sequence within 10 kb of a cut (seam extra bp), rep1 / rep2 | computed: hotspots50.excess_bp_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["hotspots50"]["excess_bp_near"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["hotspots50"]["excess_bp_near"] |
| N-C155 | -12 / -181 | bp | Tier 2 N=20, hotspots50, extra node sequence total, rep1 / rep2 | computed: hotspots50.excess_bp_total rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["hotspots50"]["excess_bp_total"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["hotspots50"]["excess_bp_total"] |
| N-C156 | 0.9929 / 0.9923 | F1 | Tier 2 N=20, hotspots50, truvari F1 vs own-replicate monolithic, rep1 / rep2 | computed: hotspots50.f1 rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["hotspots50"]["f1"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["hotspots50"]["f1"] |
| N-C157 | 21 / 26 | count | Tier 2 N=20, hotspots50, truvari FN within 10 kb of a cut, rep1 / rep2 | computed: hotspots50.fn_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["hotspots50"]["fn_near"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["hotspots50"]["fn_near"] |
| N-C158 | 1 / 0 | count | Tier 2 N=20, hotspots50, SVs (50 bp+) missed, rep1 / rep2 | computed: hotspots50.sv_fn rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["hotspots50"]["sv_fn"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["hotspots50"]["sv_fn"] |
| N-C159 | 1,016 / 1,280 | s | Tier 2 N=20, hotspots50, CPU all chunks, rep1 / rep2 | computed: hotspots50.cpu_sum rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["hotspots50"]["cpu_sum"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["hotspots50"]["cpu_sum"] |
| N-C160 | 104 / 135 | s | Tier 2 N=20, hotspots50, longest chunk wall, rep1 / rep2 | computed: hotspots50.max_wall rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["hotspots50"]["max_wall"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["hotspots50"]["max_wall"] |
| N-C161 | 968 / 968 | MB | Tier 2 N=20, hotspots50, peak memory per chunk, rep1 / rep2 | computed: hotspots50.max_rss rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N20/rep1"]["hotspots50"]["max_rss"]; docs/results/tier2.json ["scaling_rep2"]["N20"]["hotspots50"]["max_rss"] |
| N-C162 | 22,898 / 22,904 | nodes | Tier 2 monolithic N=40 (+GRCh38), nodes, rep1 / rep2 (tier2.json scaling_rep1 / scaling_rep2) | computed: mono.nodes rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["mono"]["nodes"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["mono"]["nodes"] |
| N-C163 | 1,013,701 / 1,013,633 | bp | Tier 2 monolithic N=40, node sequence, rep1 / rep2 | computed: mono.bp; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["mono"]["bp"] |
| N-C164 | 536 / 671 | s | Tier 2 monolithic N=40, wall, rep1 / rep2 | computed: mono.wall; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["mono"]["wall"] |
| N-C165 | 1775 / 2201 | s | Tier 2 monolithic N=40, CPU, rep1 / rep2 | computed: mono.cpu; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["mono"]["cpu"] |
| N-C166 | 2,335 / 2,359 | MB | Tier 2 monolithic N=40, peak memory, rep1 / rep2 | computed: mono.rss; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["mono"]["rss"] |
| N-C167 | 6 ; 68 | nodes ; bp | Replicate noise, N=40: /nodes rep1 - rep2/ / /bp rep1 - rep2/ between two monolithic builds (Tier 2 pair) | computed: abs differences; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["mono"]["nodes"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["mono"]["nodes"] |
| N-C168 | 0.9975 | F1 | Monolithic rep1 vs rep2 truvari F1, N=40 (Tier 2) | docs/results/tier2.json ["scaling_mono_rep1_vs_rep2_f1"]["N40"] |
| N-C169 | 0 / 0 | bp | Tier 2 N=40, windows0, extra node sequence within 10 kb of a cut (seam extra bp), rep1 / rep2 | computed: windows0.excess_bp_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["windows0"]["excess_bp_near"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["windows0"]["excess_bp_near"] |
| N-C170 | -134 / 61 | bp | Tier 2 N=40, windows0, extra node sequence total, rep1 / rep2 | computed: windows0.excess_bp_total rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["windows0"]["excess_bp_total"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["windows0"]["excess_bp_total"] |
| N-C171 | 0.9961 / 0.9924 | F1 | Tier 2 N=40, windows0, truvari F1 vs own-replicate monolithic, rep1 / rep2 | computed: windows0.f1 rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["windows0"]["f1"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["windows0"]["f1"] |
| N-C172 | 0 / 0 | count | Tier 2 N=40, windows0, truvari FN within 10 kb of a cut, rep1 / rep2 | computed: windows0.fn_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["windows0"]["fn_near"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["windows0"]["fn_near"] |
| N-C173 | 0 / 5 | count | Tier 2 N=40, windows0, SVs (50 bp+) missed, rep1 / rep2 | computed: windows0.sv_fn rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["windows0"]["sv_fn"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["windows0"]["sv_fn"] |
| N-C174 | 1,790 / 2,282 | s | Tier 2 N=40, windows0, CPU all chunks, rep1 / rep2 | computed: windows0.cpu_sum rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["windows0"]["cpu_sum"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["windows0"]["cpu_sum"] |
| N-C175 | 214 / 278 | s | Tier 2 N=40, windows0, longest chunk wall, rep1 / rep2 | computed: windows0.max_wall rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["windows0"]["max_wall"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["windows0"]["max_wall"] |
| N-C176 | 970 / 970 | MB | Tier 2 N=40, windows0, peak memory per chunk, rep1 / rep2 | computed: windows0.max_rss rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["windows0"]["max_rss"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["windows0"]["max_rss"] |
| N-C177 | 1 / 0 | bp | Tier 2 N=40, hotspots300, extra node sequence within 10 kb of a cut (seam extra bp), rep1 / rep2 | computed: hotspots300.excess_bp_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots300"]["excess_bp_near"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["hotspots300"]["excess_bp_near"] |
| N-C178 | 71 / -271 | bp | Tier 2 N=40, hotspots300, extra node sequence total, rep1 / rep2 | computed: hotspots300.excess_bp_total rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots300"]["excess_bp_total"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["hotspots300"]["excess_bp_total"] |
| N-C179 | 0.9930 / 0.9895 | F1 | Tier 2 N=40, hotspots300, truvari F1 vs own-replicate monolithic, rep1 / rep2 | computed: hotspots300.f1 rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots300"]["f1"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["hotspots300"]["f1"] |
| N-C180 | 0 / 0 | count | Tier 2 N=40, hotspots300, truvari FN within 10 kb of a cut, rep1 / rep2 | computed: hotspots300.fn_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots300"]["fn_near"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["hotspots300"]["fn_near"] |
| N-C181 | 2 / 4 | count | Tier 2 N=40, hotspots300, SVs (50 bp+) missed, rep1 / rep2 | computed: hotspots300.sv_fn rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots300"]["sv_fn"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["hotspots300"]["sv_fn"] |
| N-C182 | 1,742 / 2,297 | s | Tier 2 N=40, hotspots300, CPU all chunks, rep1 / rep2 | computed: hotspots300.cpu_sum rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots300"]["cpu_sum"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["hotspots300"]["cpu_sum"] |
| N-C183 | 210 / 284 | s | Tier 2 N=40, hotspots300, longest chunk wall, rep1 / rep2 | computed: hotspots300.max_wall rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots300"]["max_wall"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["hotspots300"]["max_wall"] |
| N-C184 | 970 / 970 | MB | Tier 2 N=40, hotspots300, peak memory per chunk, rep1 / rep2 | computed: hotspots300.max_rss rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots300"]["max_rss"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["hotspots300"]["max_rss"] |
| N-C185 | 30 / -36 | bp | Tier 2 N=40, hotspots50, extra node sequence within 10 kb of a cut (seam extra bp), rep1 / rep2 | computed: hotspots50.excess_bp_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots50"]["excess_bp_near"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["hotspots50"]["excess_bp_near"] |
| N-C186 | -47 / 172 | bp | Tier 2 N=40, hotspots50, extra node sequence total, rep1 / rep2 | computed: hotspots50.excess_bp_total rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots50"]["excess_bp_total"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["hotspots50"]["excess_bp_total"] |
| N-C187 | 0.9905 / 0.9921 | F1 | Tier 2 N=40, hotspots50, truvari F1 vs own-replicate monolithic, rep1 / rep2 | computed: hotspots50.f1 rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots50"]["f1"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["hotspots50"]["f1"] |
| N-C188 | 32 / 27 | count | Tier 2 N=40, hotspots50, truvari FN within 10 kb of a cut, rep1 / rep2 | computed: hotspots50.fn_near rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots50"]["fn_near"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["hotspots50"]["fn_near"] |
| N-C189 | 5 / 5 | count | Tier 2 N=40, hotspots50, SVs (50 bp+) missed, rep1 / rep2 | computed: hotspots50.sv_fn rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots50"]["sv_fn"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["hotspots50"]["sv_fn"] |
| N-C190 | 1,771 / 2,320 | s | Tier 2 N=40, hotspots50, CPU all chunks, rep1 / rep2 | computed: hotspots50.cpu_sum rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots50"]["cpu_sum"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["hotspots50"]["cpu_sum"] |
| N-C191 | 163 / 215 | s | Tier 2 N=40, hotspots50, longest chunk wall, rep1 / rep2 | computed: hotspots50.max_wall rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots50"]["max_wall"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["hotspots50"]["max_wall"] |
| N-C192 | 853 / 969 | MB | Tier 2 N=40, hotspots50, peak memory per chunk, rep1 / rep2 | computed: hotspots50.max_rss rep1, rep2; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots50"]["max_rss"]; docs/results/tier2.json ["scaling_rep2"]["N40"]["hotspots50"]["max_rss"] |
| N-C193 | 1.01 / 1.04 | ratio | CPU ratio chunked/monolithic at N=40, windows0, rep1 / rep2 (write-up: 0.98-1.04 for 3 chunks) | computed: chunking cpu_sum / mono cpu; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["windows0"]["cpu_sum"]; docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["mono"]["cpu"] |
| N-C194 | 40 / 41 | % | Longest-chunk wall / monolithic wall at N=40, windows0, rep1 / rep2 (write-up: 39-42%) | computed: 100*max_wall/mono wall; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["windows0"]["max_wall"]; docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["mono"]["wall"] |
| N-C195 | 0.98 / 1.04 | ratio | CPU ratio chunked/monolithic at N=40, hotspots300, rep1 / rep2 (write-up: 0.98-1.04 for 3 chunks) | computed: chunking cpu_sum / mono cpu; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots300"]["cpu_sum"]; docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["mono"]["cpu"] |
| N-C196 | 39 / 42 | % | Longest-chunk wall / monolithic wall at N=40, hotspots300, rep1 / rep2 (write-up: 39-42%) | computed: 100*max_wall/mono wall; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots300"]["max_wall"]; docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["mono"]["wall"] |
| N-C197 | 1.00 / 1.05 | ratio | CPU ratio chunked/monolithic at N=40, hotspots50, rep1 / rep2 (write-up: 0.98-1.04 for 3 chunks) | computed: chunking cpu_sum / mono cpu; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots50"]["cpu_sum"]; docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["mono"]["cpu"] |
| N-C198 | 30 / 32 | % | Longest-chunk wall / monolithic wall at N=40, hotspots50, rep1 / rep2 (write-up: 39-42%) | computed: 100*max_wall/mono wall; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["hotspots50"]["max_wall"]; docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["mono"]["wall"] |
| N-C199 | 1,775 / 2,201 | s | CPU, monolithic N=40, rep1 / rep2 (headline: 1,775 s at N=40) | computed: mono.cpu; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["mono"]["cpu"] |
| N-C200 | 2,335 ; 970 / 2,359 ; 970 | MB | Peak memory, monolithic N=40 vs chunked builds (max of three chunkings), rep1 / rep2 | computed: [mono.rss, max chunk max_rss]; from docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["mono"]["rss"] |
| N-C201 | 1,366,429 / 1,366,418 | bp | 17q21.31 monolithic node sequence (numeric -B), rep1 / rep2 | docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["mono"]["bp"] |
| N-C202 | 446 / 431 | MB | 17q21.31 monolithic peak memory, rep1 / rep2 | docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["mono"]["rss"] |
| N-C203 | 267 / 281 | s | 17q21.31 monolithic CPU, rep1 / rep2 | docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["mono"]["cpu"] |
| N-C204 | 0.9828 | F1 | Monolithic rep1 vs rep2 truvari F1, 17q21.31 (Tier 2) | docs/results/tier2.json ["hard_regions_mono_rep1_vs_rep2_f1"]["r17"] |
| N-C205 | 90,448 / 90,443 | bp | Tier 2 17q21.31 windows0: extra node sequence total, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["windows0"]["excess_bp_total"] |
| N-C206 | 0 / 0 | bp | Tier 2 17q21.31 windows0: extra node sequence within 10 kb of a cut, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["windows0"]["excess_bp_near"] |
| N-C207 | 0.794 / 0.781 | F1 | Tier 2 17q21.31 windows0: truvari F1 vs monolithic, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["windows0"]["f1"] |
| N-C208 | 14 / 14 | count | Tier 2 17q21.31 windows0: SVs (50 bp+) missed, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["windows0"]["sv_fn"] |
| N-C209 | 336 / 324 | s | Tier 2 17q21.31 windows0: CPU all chunks, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["windows0"]["cpu_sum"] |
| N-C210 | 967 / 967 | MB | Tier 2 17q21.31 windows0: peak memory per chunk, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["windows0"]["max_rss"] |
| N-C211 | 6.6 / 6.6 | % | SD extra sequence: 17q21.31 windows0 extra node sequence as % of own monolithic (write-up: about 6.5%), rep1 / rep2 | computed: 100*excess_bp_total/mono.bp; from docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["windows0"]["excess_bp_total"]; docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["mono"]["bp"] |
| N-C212 | 92,126 / 92,124 | bp | Tier 2 17q21.31 hotspots300: extra node sequence total, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["hotspots300"]["excess_bp_total"] |
| N-C213 | 0 / 0 | bp | Tier 2 17q21.31 hotspots300: extra node sequence within 10 kb of a cut, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["hotspots300"]["excess_bp_near"] |
| N-C214 | 0.795 / 0.786 | F1 | Tier 2 17q21.31 hotspots300: truvari F1 vs monolithic, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["hotspots300"]["f1"] |
| N-C215 | 14 / 14 | count | Tier 2 17q21.31 hotspots300: SVs (50 bp+) missed, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["hotspots300"]["sv_fn"] |
| N-C216 | 323 / 327 | s | Tier 2 17q21.31 hotspots300: CPU all chunks, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["hotspots300"]["cpu_sum"] |
| N-C217 | 967 / 967 | MB | Tier 2 17q21.31 hotspots300: peak memory per chunk, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["hotspots300"]["max_rss"] |
| N-C218 | 6.7 / 6.7 | % | SD extra sequence: 17q21.31 hotspots300 extra node sequence as % of own monolithic (write-up: about 6.5%), rep1 / rep2 | computed: 100*excess_bp_total/mono.bp; from docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["hotspots300"]["excess_bp_total"]; docs/results/tier2.json ["hard_regions_fixed_batch"]["r17/rep1/r17/rep2"]["mono"]["bp"] |
| N-C219 | 4,347,015 / 4,346,516 | bp | 22q11.2 monolithic node sequence (numeric -B), rep1 / rep2 | docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["mono"]["bp"] |
| N-C220 | 1,185 / 1,123 | MB | 22q11.2 monolithic peak memory, rep1 / rep2 | docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["mono"]["rss"] |
| N-C221 | 1,014 / 1,028 | s | 22q11.2 monolithic CPU, rep1 / rep2 | docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["mono"]["cpu"] |
| N-C222 | 0.9728 | F1 | Monolithic rep1 vs rep2 truvari F1, 22q11.2 (Tier 2) | docs/results/tier2.json ["hard_regions_mono_rep1_vs_rep2_f1"]["r22"] |
| N-C223 | 281,553 / 284,137 | bp | Tier 2 22q11.2 windows0: extra node sequence total, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["windows0"]["excess_bp_total"] |
| N-C224 | 1 / 1 | bp | Tier 2 22q11.2 windows0: extra node sequence within 10 kb of a cut, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["windows0"]["excess_bp_near"] |
| N-C225 | 0.872 / 0.879 | F1 | Tier 2 22q11.2 windows0: truvari F1 vs monolithic, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["windows0"]["f1"] |
| N-C226 | 45 / 42 | count | Tier 2 22q11.2 windows0: SVs (50 bp+) missed, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["windows0"]["sv_fn"] |
| N-C227 | 1,147 / 1,128 | s | Tier 2 22q11.2 windows0: CPU all chunks, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["windows0"]["cpu_sum"] |
| N-C228 | 969 / 969 | MB | Tier 2 22q11.2 windows0: peak memory per chunk, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["windows0"]["max_rss"] |
| N-C229 | 6.5 / 6.5 | % | SD extra sequence: 22q11.2 windows0 extra node sequence as % of own monolithic (write-up: about 6.5%), rep1 / rep2 | computed: 100*excess_bp_total/mono.bp; from docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["windows0"]["excess_bp_total"]; docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["mono"]["bp"] |
| N-C230 | 284,659 / 285,919 | bp | Tier 2 22q11.2 hotspots300: extra node sequence total, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["hotspots300"]["excess_bp_total"] |
| N-C231 | -543 / -543 | bp | Tier 2 22q11.2 hotspots300: extra node sequence within 10 kb of a cut, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["hotspots300"]["excess_bp_near"] |
| N-C232 | 0.874 / 0.875 | F1 | Tier 2 22q11.2 hotspots300: truvari F1 vs monolithic, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["hotspots300"]["f1"] |
| N-C233 | 39 / 37 | count | Tier 2 22q11.2 hotspots300: SVs (50 bp+) missed, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["hotspots300"]["sv_fn"] |
| N-C234 | 1,168 / 1,202 | s | Tier 2 22q11.2 hotspots300: CPU all chunks, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["hotspots300"]["cpu_sum"] |
| N-C235 | 970 / 970 | MB | Tier 2 22q11.2 hotspots300: peak memory per chunk, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B) | docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["hotspots300"]["max_rss"] |
| N-C236 | 6.5 / 6.6 | % | SD extra sequence: 22q11.2 hotspots300 extra node sequence as % of own monolithic (write-up: about 6.5%), rep1 / rep2 | computed: 100*excess_bp_total/mono.bp; from docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["hotspots300"]["excess_bp_total"]; docs/results/tier2.json ["hard_regions_fixed_batch"]["r22/rep1/r22/rep2"]["mono"]["bp"] |
| N-C237 | 9/9 (3 chunkings x 3 Tier 1 replicates) | text | impg lace identical to our stitch (Tier 1 data) | docs/results/tier2.json ["impg"]["lace_identical_to_stitch"] |
| N-C238 | 4/4 haplotypes | text | impg partition first cut identical | docs/results/tier2.json ["impg"]["partition_first_cut_identical"] |
| N-C239 | 23 ; 0.74 ; 0.31 ; 0.001 | n ; share ; share ; p | Recombination map HapMapII, 5x threshold: hotspots in region ; haploblock cuts within 5 kb ; random mean ; p | computed: fields (19 cuts vs 1,000 random sets); from docs/results/tier2.json ["map_robustness"]["results"]["HapMapII_x5"]["p_value"] |
| N-C240 | 19 ; 0.68 ; 0.23 ; 0.0 | n ; share ; share ; p | Recombination map PyrhoYRI, 5x threshold: hotspots in region ; haploblock cuts within 5 kb ; random mean ; p | computed: fields (19 cuts vs 1,000 random sets); from docs/results/tier2.json ["map_robustness"]["results"]["PyrhoYRI_x5"]["p_value"] |
| N-C241 | 14 ; 0.58 ; 0.18 ; 0.0 | n ; share ; share ; p | Recombination map PyrhoCEU, 5x threshold: hotspots in region ; haploblock cuts within 5 kb ; random mean ; p | computed: fields (19 cuts vs 1,000 random sets); from docs/results/tier2.json ["map_robustness"]["results"]["PyrhoCEU_x5"]["p_value"] |
| N-C242 | 16 ; 0.63 ; 0.21 ; 0.0 | n ; share ; share ; p | Recombination map PyrhoCHB, 5x threshold: hotspots in region ; haploblock cuts within 5 kb ; random mean ; p | computed: fields (19 cuts vs 1,000 random sets); from docs/results/tier2.json ["map_robustness"]["results"]["PyrhoCHB_x5"]["p_value"] |
| N-C243 | 5 ; 0.32 ; 0.11 ; 0.016 | n ; share ; share ; p | Recombination map DeCodeSexAveraged, 5x threshold: hotspots in region ; haploblock cuts within 5 kb ; random mean ; p | computed: fields (19 cuts vs 1,000 random sets); from docs/results/tier2.json ["map_robustness"]["results"]["DeCodeSexAveraged_x5"]["p_value"] |
| N-C244 | 0.011 ; 0.013 (0.003-0.029) ; 14 of 20 | fraction | Block compression N=10: hotspot-block duplicate fraction ; random median (min-max) ; random layouts with more duplication | computed: fields; from docs/results/tier2.json ["block_compression"]["summary"]["10"]["hotspot_blocks"] |
| N-C245 | 0.010 ; 0.018 (0.011-0.037) ; 20 of 20 | fraction | Block compression N=20: hotspot-block duplicate fraction ; random median (min-max) ; random layouts with more duplication | computed: fields; from docs/results/tier2.json ["block_compression"]["summary"]["20"]["hotspot_blocks"] |
| N-C246 | 0.029 ; 0.038 (0.026-0.054) ; 18 of 20 | fraction | Block compression N=40: hotspot-block duplicate fraction ; random median (min-max) ; random layouts with more duplication | computed: fields; from docs/results/tier2.json ["block_compression"]["summary"]["40"]["hotspot_blocks"] |
| N-C247 | 0.981 / 0.981 | F1 | Tier 3 truth F1 all variants, chr21 1 Mb, monolithic, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r21/rep1/r21/rep2"]["monolithic"]["truth"]["all"]["total"]["f1"] |
| N-C248 | 0.981 / 0.981 | F1 | Tier 3 truth F1 outside SDs, chr21 1 Mb, monolithic, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r21/rep1/r21/rep2"]["monolithic"]["truth"]["all"]["other"]["f1"] |
| N-C249 | 0.943 / 0.943 | F1 | Tier 3 truth SV F1, chr21 1 Mb, monolithic, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r21/rep1/r21/rep2"]["monolithic"]["truth"]["sv"]["total"]["f1"] |
| N-C250 | 0.981 / 0.981 | F1 | Tier 3 truth F1 all variants, chr21 1 Mb, windows0, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r21/rep1/r21/rep2"]["windows0"]["truth"]["all"]["total"]["f1"] |
| N-C251 | 0.981 / 0.981 | F1 | Tier 3 truth F1 outside SDs, chr21 1 Mb, windows0, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r21/rep1/r21/rep2"]["windows0"]["truth"]["all"]["other"]["f1"] |
| N-C252 | 0.943 / 0.943 | F1 | Tier 3 truth SV F1, chr21 1 Mb, windows0, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r21/rep1/r21/rep2"]["windows0"]["truth"]["sv"]["total"]["f1"] |
| N-C253 | 0.981 / 0.981 | F1 | Tier 3 truth F1 all variants, chr21 1 Mb, hotspots300, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r21/rep1/r21/rep2"]["hotspots300"]["truth"]["all"]["total"]["f1"] |
| N-C254 | 0.981 / 0.981 | F1 | Tier 3 truth F1 outside SDs, chr21 1 Mb, hotspots300, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r21/rep1/r21/rep2"]["hotspots300"]["truth"]["all"]["other"]["f1"] |
| N-C255 | 0.943 / 0.943 | F1 | Tier 3 truth SV F1, chr21 1 Mb, hotspots300, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r21/rep1/r21/rep2"]["hotspots300"]["truth"]["sv"]["total"]["f1"] |
| N-C256 | 0.743 / 0.749 | F1 | Tier 3 truth F1 all variants, 17q21.31, monolithic, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r17/rep1/r17/rep2"]["monolithic"]["truth"]["all"]["total"]["f1"] |
| N-C257 | 0.627 / 0.637 | F1 | Tier 3 truth F1 inside SDs, 17q21.31, monolithic, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r17/rep1/r17/rep2"]["monolithic"]["truth"]["all"]["sd"]["f1"] |
| N-C258 | 0.973 / 0.973 | F1 | Tier 3 truth F1 outside SDs, 17q21.31, monolithic, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r17/rep1/r17/rep2"]["monolithic"]["truth"]["all"]["other"]["f1"] |
| N-C259 | 0.900 / 0.900 | F1 | Tier 3 truth SV F1, 17q21.31, monolithic, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r17/rep1/r17/rep2"]["monolithic"]["truth"]["sv"]["total"]["f1"] |
| N-C260 | 0.804 / 0.802 | F1 | Tier 3 truth F1 all variants, 17q21.31, windows0, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r17/rep1/r17/rep2"]["windows0"]["truth"]["all"]["total"]["f1"] |
| N-C261 | 0.720 / 0.717 | F1 | Tier 3 truth F1 inside SDs, 17q21.31, windows0, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r17/rep1/r17/rep2"]["windows0"]["truth"]["all"]["sd"]["f1"] |
| N-C262 | 0.973 / 0.973 | F1 | Tier 3 truth F1 outside SDs, 17q21.31, windows0, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r17/rep1/r17/rep2"]["windows0"]["truth"]["all"]["other"]["f1"] |
| N-C263 | 0.720 / 0.720 | F1 | Tier 3 truth SV F1, 17q21.31, windows0, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r17/rep1/r17/rep2"]["windows0"]["truth"]["sv"]["total"]["f1"] |
| N-C264 | 0.750 / 0.750 | F1 | Tier 3 truth F1 all variants, 17q21.31, sdgroup, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r17/rep1/r17/rep2"]["sdgroup"]["truth"]["all"]["total"]["f1"] |
| N-C265 | 0.637 / 0.636 | F1 | Tier 3 truth F1 inside SDs, 17q21.31, sdgroup, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r17/rep1/r17/rep2"]["sdgroup"]["truth"]["all"]["sd"]["f1"] |
| N-C266 | 0.973 / 0.973 | F1 | Tier 3 truth F1 outside SDs, 17q21.31, sdgroup, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r17/rep1/r17/rep2"]["sdgroup"]["truth"]["all"]["other"]["f1"] |
| N-C267 | 0.706 / 0.706 | F1 | Tier 3 truth SV F1, 17q21.31, sdgroup, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r17/rep1/r17/rep2"]["sdgroup"]["truth"]["sv"]["total"]["f1"] |
| N-C268 | 0.880 / 0.880 | F1 | Tier 3 truth F1 all variants, 22q11.2, monolithic, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["monolithic"]["truth"]["all"]["total"]["f1"] |
| N-C269 | 0.719 / 0.713 | F1 | Tier 3 truth F1 inside SDs, 22q11.2, monolithic, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["monolithic"]["truth"]["all"]["sd"]["f1"] |
| N-C270 | 0.973 / 0.974 | F1 | Tier 3 truth F1 outside SDs, 22q11.2, monolithic, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["monolithic"]["truth"]["all"]["other"]["f1"] |
| N-C271 | 0.761 / 0.755 | F1 | Tier 3 truth SV F1, 22q11.2, monolithic, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["monolithic"]["truth"]["sv"]["total"]["f1"] |
| N-C272 | 0.962 / 0.962 | F1 | Tier 3 truth F1 all variants, 22q11.2, windows0, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["windows0"]["truth"]["all"]["total"]["f1"] |
| N-C273 | 0.937 / 0.936 | F1 | Tier 3 truth F1 inside SDs, 22q11.2, windows0, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["windows0"]["truth"]["all"]["sd"]["f1"] |
| N-C274 | 0.978 / 0.978 | F1 | Tier 3 truth F1 outside SDs, 22q11.2, windows0, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["windows0"]["truth"]["all"]["other"]["f1"] |
| N-C275 | 0.818 / 0.814 | F1 | Tier 3 truth SV F1, 22q11.2, windows0, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["windows0"]["truth"]["sv"]["total"]["f1"] |
| N-C276 | 0.889 / 0.889 | F1 | Tier 3 truth F1 all variants, 22q11.2, sdgroup, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["sdgroup"]["truth"]["all"]["total"]["f1"] |
| N-C277 | 0.760 / 0.760 | F1 | Tier 3 truth F1 inside SDs, 22q11.2, sdgroup, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["sdgroup"]["truth"]["all"]["sd"]["f1"] |
| N-C278 | 0.975 / 0.975 | F1 | Tier 3 truth F1 outside SDs, 22q11.2, sdgroup, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["sdgroup"]["truth"]["all"]["other"]["f1"] |
| N-C279 | 0.789 / 0.774 | F1 | Tier 3 truth SV F1, 22q11.2, sdgroup, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2 | docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["sdgroup"]["truth"]["sv"]["total"]["f1"] |
| N-C280 | 0.743 | F1 | Tier 3 truth F1 all, 17q21.31, monolithic, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["monolithic"]["truth_a10k"]["all"]["total"]["f1"] |
| N-C281 | 0.628 | F1 | Tier 3 truth F1 in SDs, 17q21.31, monolithic, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["monolithic"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C282 | 0.900 | F1 | Tier 3 truth SV F1, 17q21.31, monolithic, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["monolithic"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C283 | 0.804 | F1 | Tier 3 truth F1 all, 17q21.31, windows0, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["windows0"]["truth_a10k"]["all"]["total"]["f1"] |
| N-C284 | 0.720 | F1 | Tier 3 truth F1 in SDs, 17q21.31, windows0, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["windows0"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C285 | 0.720 | F1 | Tier 3 truth SV F1, 17q21.31, windows0, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["windows0"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C286 | 0.750 | F1 | Tier 3 truth F1 all, 17q21.31, sdgroup, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["sdgroup"]["truth_a10k"]["all"]["total"]["f1"] |
| N-C287 | 0.637 | F1 | Tier 3 truth F1 in SDs, 17q21.31, sdgroup, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["sdgroup"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C288 | 0.706 | F1 | Tier 3 truth SV F1, 17q21.31, sdgroup, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["sdgroup"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C289 | 0.903 | F1 | Tier 3 truth F1 all, 22q11.2, monolithic, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["monolithic"]["truth_a10k"]["all"]["total"]["f1"] |
| N-C290 | 0.796 | F1 | Tier 3 truth F1 in SDs, 22q11.2, monolithic, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["monolithic"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C291 | 0.789 | F1 | Tier 3 truth SV F1, 22q11.2, monolithic, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["monolithic"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C292 | 0.960 | F1 | Tier 3 truth F1 all, 22q11.2, windows0, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["windows0"]["truth_a10k"]["all"]["total"]["f1"] |
| N-C293 | 0.932 | F1 | Tier 3 truth F1 in SDs, 22q11.2, windows0, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["windows0"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C294 | 0.854 | F1 | Tier 3 truth SV F1, 22q11.2, windows0, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["windows0"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C295 | 0.891 | F1 | Tier 3 truth F1 all, 22q11.2, sdgroup, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["sdgroup"]["truth_a10k"]["all"]["total"]["f1"] |
| N-C296 | 0.766 | F1 | Tier 3 truth F1 in SDs, 22q11.2, sdgroup, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["sdgroup"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C297 | 0.783 | F1 | Tier 3 truth SV F1, 22q11.2, sdgroup, -p 90, vcfbub -a 10000, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["sdgroup"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C298 | 0.468 / 0.862 | F1 | Tier 3 truth F1 all, 17q21.31, monolithic, -p 98 -s 10000 -k 47, vcfbub -a 100000 / -a 10000, rep1 only | computed: truth.f1, truth_a10k.f1; from docs/results/tier3.json ["runs"]["p98/r17/rep1"]["monolithic"]["truth"]["all"]["total"]["f1"] |
| N-C299 | 0.664 / 0.794 | F1 | Tier 3 truth F1 in SDs, 17q21.31, monolithic, -p 98 -s 10000 -k 47, vcfbub -a 100000 / -a 10000, rep1 only | computed: truth.f1, truth_a10k.f1; from docs/results/tier3.json ["runs"]["p98/r17/rep1"]["monolithic"]["truth"]["all"]["sd"]["f1"] |
| N-C300 | 0.364 / 1.000 | F1 | Tier 3 truth SV F1, 17q21.31, monolithic, -p 98 -s 10000 -k 47, vcfbub -a 100000 / -a 10000, rep1 only | computed: truth.f1, truth_a10k.f1; from docs/results/tier3.json ["runs"]["p98/r17/rep1"]["monolithic"]["truth"]["sv"]["total"]["f1"] |
| N-C301 | 0.941 / 0.941 | F1 | Tier 3 truth F1 all, 17q21.31, windows0, -p 98 -s 10000 -k 47, vcfbub -a 100000 / -a 10000, rep1 only | computed: truth.f1, truth_a10k.f1; from docs/results/tier3.json ["runs"]["p98/r17/rep1"]["windows0"]["truth"]["all"]["total"]["f1"] |
| N-C302 | 0.917 / 0.917 | F1 | Tier 3 truth F1 in SDs, 17q21.31, windows0, -p 98 -s 10000 -k 47, vcfbub -a 100000 / -a 10000, rep1 only | computed: truth.f1, truth_a10k.f1; from docs/results/tier3.json ["runs"]["p98/r17/rep1"]["windows0"]["truth"]["all"]["sd"]["f1"] |
| N-C303 | 1.000 / 1.000 | F1 | Tier 3 truth SV F1, 17q21.31, windows0, -p 98 -s 10000 -k 47, vcfbub -a 100000 / -a 10000, rep1 only | computed: truth.f1, truth_a10k.f1; from docs/results/tier3.json ["runs"]["p98/r17/rep1"]["windows0"]["truth"]["sv"]["total"]["f1"] |
| N-C304 | 0.239 / 0.929 | F1 | Tier 3 truth F1 all, 22q11.2, monolithic, -p 98 -s 10000 -k 47, vcfbub -a 100000 / -a 10000, rep1 only | computed: truth.f1, truth_a10k.f1; from docs/results/tier3.json ["runs"]["p98/r22/rep1"]["monolithic"]["truth"]["all"]["total"]["f1"] |
| N-C305 | 0.505 / 0.855 | F1 | Tier 3 truth F1 in SDs, 22q11.2, monolithic, -p 98 -s 10000 -k 47, vcfbub -a 100000 / -a 10000, rep1 only | computed: truth.f1, truth_a10k.f1; from docs/results/tier3.json ["runs"]["p98/r22/rep1"]["monolithic"]["truth"]["all"]["sd"]["f1"] |
| N-C306 | 0.073 / 0.777 | F1 | Tier 3 truth SV F1, 22q11.2, monolithic, -p 98 -s 10000 -k 47, vcfbub -a 100000 / -a 10000, rep1 only | computed: truth.f1, truth_a10k.f1; from docs/results/tier3.json ["runs"]["p98/r22/rep1"]["monolithic"]["truth"]["sv"]["total"]["f1"] |
| N-C307 | 0.962 / 0.965 | F1 | Tier 3 truth F1 all, 22q11.2, windows0, -p 98 -s 10000 -k 47, vcfbub -a 100000 / -a 10000, rep1 only | computed: truth.f1, truth_a10k.f1; from docs/results/tier3.json ["runs"]["p98/r22/rep1"]["windows0"]["truth"]["all"]["total"]["f1"] |
| N-C308 | 0.937 / 0.943 | F1 | Tier 3 truth F1 in SDs, 22q11.2, windows0, -p 98 -s 10000 -k 47, vcfbub -a 100000 / -a 10000, rep1 only | computed: truth.f1, truth_a10k.f1; from docs/results/tier3.json ["runs"]["p98/r22/rep1"]["windows0"]["truth"]["all"]["sd"]["f1"] |
| N-C309 | 0.804 / 0.852 | F1 | Tier 3 truth SV F1, 22q11.2, windows0, -p 98 -s 10000 -k 47, vcfbub -a 100000 / -a 10000, rep1 only | computed: truth.f1, truth_a10k.f1; from docs/results/tier3.json ["runs"]["p98/r22/rep1"]["windows0"]["truth"]["sv"]["total"]["f1"] |
| N-C310 | 0.981 | F1 | Tier 3 truth F1 all, chr21 1 Mb, monolithic, -p 98 (E5), vcfbub -a 100000, rep1 only | docs/results/tier3.json ["runs"]["p98/r21/rep1"]["monolithic"]["truth"]["all"]["total"]["f1"] |
| N-C311 | 0.943 | F1 | Tier 3 truth SV F1, chr21 1 Mb, monolithic, -p 98 (E5), vcfbub -a 100000, rep1 only | docs/results/tier3.json ["runs"]["p98/r21/rep1"]["monolithic"]["truth"]["sv"]["total"]["f1"] |
| N-C312 | 0.981 | F1 | Tier 3 truth F1 all, chr21 1 Mb, windows0, -p 98 (E5), vcfbub -a 100000, rep1 only | docs/results/tier3.json ["runs"]["p98/r21/rep1"]["windows0"]["truth"]["all"]["total"]["f1"] |
| N-C313 | 0.943 | F1 | Tier 3 truth SV F1, chr21 1 Mb, windows0, -p 98 (E5), vcfbub -a 100000, rep1 only | docs/results/tier3.json ["runs"]["p98/r21/rep1"]["windows0"]["truth"]["sv"]["total"]["f1"] |
| N-C314 | 0.660 / 0.933 | recall | 22q11.2 in-SD recall, monolithic vs windows0, -p 90, -a 100000 (write-up: 0.660 vs 0.933) | computed: sd.recall; from docs/results/tier3.json ["runs"]["r22/rep1"]["monolithic"]["truth"]["all"]["sd"]["recall"] |
| N-C315 | 0.790 / 0.941 | precision | 22q11.2 in-SD precision, monolithic vs windows0, -p 90, -a 100000 (write-up: 0.790 vs 0.941) | computed: sd.precision; from docs/results/tier3.json ["runs"]["r22/rep1"]["monolithic"]["truth"]["all"]["sd"]["precision"] |
| N-C316 | 0.821 | recall | 22q11.2 in-SD recall, monolithic, -a 10000 (write-up: 0.821) | docs/results/tier3.json ["runs"]["r22/rep1"]["monolithic"]["truth_a10k"]["all"]["sd"]["recall"] |
| N-C317 | 0.660 / 0.651 | recall | 22q11.2 in-SD recall, monolithic rep2 (write-up: 0.651), rep1 0.660 | docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["monolithic"]["truth"]["all"]["sd"]["recall"] |
| N-C318 | 0.68 vs 0.89 ; 0.86 vs 0.75 | recall ; precision | 22q11.2 SV recall, monolithic vs windows0 (write-up: 0.68 vs 0.89); SV precision (0.86 vs 0.75) | computed: whole-region sv.total recall and precision; from docs/results/tier3.json ["runs"]["r22/rep1"]["monolithic"]["truth"]["sv"]["total"]["recall"] |
| N-C319 | 103 | SVs | 22q11.2 truth SV count (tp_base+fn, whole region, 4 haps; write-up: 103) | computed: tp_base+fn; from docs/results/tier3.json ["runs"]["r22/rep1"]["monolithic"]["truth"]["sv"]["total"]["tp_base"] |
| N-C320 | 9 ; 5 | SVs | 17q21.31 truth SV count (whole region; write-up: 9) and inside SDs (write-up: 5) | computed: tp_base+fn; from docs/results/tier3.json ["runs"]["r17/rep1"]["monolithic"]["truth"]["sv"]["total"]["tp_base"] |
| N-C321 | 2 / 7 | count | 17q21.31 SV false positives inside SDs, monolithic vs windows0 (write-up: 2 vs 7) | computed: sv.sd.fp; from docs/results/tier3.json ["runs"]["r17/rep1"]["monolithic"]["truth"]["sv"]["sd"]["fp"] |
| N-C322 | 0.50 vs 0.63 ; 0.85 vs 0.85 | precision ; recall | 17q21.31 in-SD precision / recall, monolithic vs windows0 (write-up: 0.50/0.63 precision, recall 0.85 both) | computed: all.sd precision, recall; from docs/results/tier3.json ["runs"]["r17/rep1"]["monolithic"]["truth"]["all"]["sd"]["precision"] |
| N-C323 | 0.023 / 0.002 | recall | -p 98 monolithic recall outside SDs, vcfbub -a 100000: 17q21.31 / 22q11.2 (write-up: 0.02 / 0.003; manuscript 0.023 / 0.003) | computed: all.other.recall; from docs/results/tier3.json ["runs"]["p98/r17/rep1"]["monolithic"]["truth"]["all"]["other"]["recall"] |
| N-C324 | 0.015 | F1 | Tier 3 E1/E2 replicate agreement: max /F1 rep1 - rep2/ over all graphs, all/in-SD/SV (write-up: 0.015 or less) | computed: max over r17,r22,r21 x graphs x {all,sd,sv}; from docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["monolithic"]["truth"]["all"]["total"]["f1"] |
| N-C325 | 0.85 | share | Tier 3 E1/E2 replicate agreement: share of those differences under 0.006 (write-up: 'most') | computed: count(diff<0.006)/n; from docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["monolithic"]["truth"]["all"]["total"]["f1"] |
| N-C326 | 183 ; 167 | nodes ; bp | 22q11.2 monolithic rep1 vs rep2: node difference / bp difference (write-up: 183 / 167) | computed: abs diff; from docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["monolithic"]["nodes"] |
| N-C327 | 383 / 291 / 398 / 307 | s | 22q11.2 monolithic wall rep1 / rep2 (write-up 383 / 291); sdgroup max build wall rep1 / rep2 (398 / 307) | computed: monolithic.wall_s x2, sdgroup.max_wall_s x2; from docs/results/tier3.json ["runs"]["r22/rep1/r22/rep2"]["monolithic"]["wall_s"] |
| N-C328 | 0.000 / 0.000 | fraction | Path revisit share (pooled over all 7... paths incl. GRCh38), chr21 1 Mb, monolithic, -p 90, rep1 / rep2 | computed: sum(revisit_bp)/sum(path_bp) per gfa; from docs/results/tier3_path_revisits_rep1.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38; docs/results/tier3_path_revisits_rep2.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C329 | 0.000 / 0.000 | fraction | Path revisit share (pooled over all 7... paths incl. GRCh38), chr21 1 Mb, windows0, -p 90, rep1 / rep2 | computed: sum(revisit_bp)/sum(path_bp) per gfa; from docs/results/tier3_path_revisits_rep1.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38; docs/results/tier3_path_revisits_rep2.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C330 | 0.105 / 0.105 | fraction | Path revisit share (pooled over all 7... paths incl. GRCh38), 17q21.31, monolithic, -p 90, rep1 / rep2 | computed: sum(revisit_bp)/sum(path_bp) per gfa; from docs/results/tier3_path_revisits_rep1.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38; docs/results/tier3_path_revisits_rep2.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C331 | 0.044 / 0.044 | fraction | Path revisit share (pooled over all 7... paths incl. GRCh38), 17q21.31, windows0, -p 90, rep1 / rep2 | computed: sum(revisit_bp)/sum(path_bp) per gfa; from docs/results/tier3_path_revisits_rep1.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38; docs/results/tier3_path_revisits_rep2.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C332 | 0.138 / 0.138 | fraction | Path revisit share (pooled over all 7... paths incl. GRCh38), 17q21.31, sdgroup, -p 90, rep1 / rep2 | computed: sum(revisit_bp)/sum(path_bp) per gfa; from docs/results/tier3_path_revisits_rep1.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38; docs/results/tier3_path_revisits_rep2.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C333 | 0.090 / 0.090 | fraction | Path revisit share (pooled over all 7... paths incl. GRCh38), 22q11.2, monolithic, -p 90, rep1 / rep2 | computed: sum(revisit_bp)/sum(path_bp) per gfa; from docs/results/tier3_path_revisits_rep1.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38; docs/results/tier3_path_revisits_rep2.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C334 | 0.024 / 0.024 | fraction | Path revisit share (pooled over all 7... paths incl. GRCh38), 22q11.2, windows0, -p 90, rep1 / rep2 | computed: sum(revisit_bp)/sum(path_bp) per gfa; from docs/results/tier3_path_revisits_rep1.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38; docs/results/tier3_path_revisits_rep2.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C335 | 0.115 / 0.115 | fraction | Path revisit share (pooled over all 7... paths incl. GRCh38), 22q11.2, sdgroup, -p 90, rep1 / rep2 | computed: sum(revisit_bp)/sum(path_bp) per gfa; from docs/results/tier3_path_revisits_rep1.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38; docs/results/tier3_path_revisits_rep2.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C336 | 0.000 | fraction | Path revisit share (pooled), chr21 1 Mb, monolithic, -p 98, rep1 (write-up p98: mono 0.064/0.077, windows0 0.026/0.023) | computed: pooled share; from docs/results/tier3_path_revisits_p98.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C337 | 0.000 | fraction | Path revisit share (pooled), chr21 1 Mb, windows0, -p 98, rep1 (write-up p98: mono 0.064/0.077, windows0 0.026/0.023) | computed: pooled share; from docs/results/tier3_path_revisits_p98.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C338 | 0.064 | fraction | Path revisit share (pooled), 17q21.31, monolithic, -p 98, rep1 (write-up p98: mono 0.064/0.077, windows0 0.026/0.023) | computed: pooled share; from docs/results/tier3_path_revisits_p98.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C339 | 0.026 | fraction | Path revisit share (pooled), 17q21.31, windows0, -p 98, rep1 (write-up p98: mono 0.064/0.077, windows0 0.026/0.023) | computed: pooled share; from docs/results/tier3_path_revisits_p98.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C340 | 0.077 | fraction | Path revisit share (pooled), 22q11.2, monolithic, -p 98, rep1 (write-up p98: mono 0.064/0.077, windows0 0.026/0.023) | computed: pooled share; from docs/results/tier3_path_revisits_p98.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C341 | 0.023 | fraction | Path revisit share (pooled), 22q11.2, windows0, -p 98, rep1 (write-up p98: mono 0.064/0.077, windows0 0.026/0.023) | computed: pooled share; from docs/results/tier3_path_revisits_p98.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C342 | 0.134 | fraction | GRCh38 reference path revisit share, 17q21.31, monolithic, -p 90, rep1 (manuscript 3.7: 11.2% and 9.1% at -p 98 monolithic) | computed: share column of the GRCh38 row; from docs/results/tier3_path_revisits_rep1.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C343 | 0.075 | fraction | GRCh38 reference path revisit share, 17q21.31, windows0, -p 90, rep1 (manuscript 3.7: 11.2% and 9.1% at -p 98 monolithic) | computed: share column of the GRCh38 row; from docs/results/tier3_path_revisits_rep1.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C344 | 0.103 | fraction | GRCh38 reference path revisit share, 22q11.2, monolithic, -p 90, rep1 (manuscript 3.7: 11.2% and 9.1% at -p 98 monolithic) | computed: share column of the GRCh38 row; from docs/results/tier3_path_revisits_rep1.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C345 | 0.015 | fraction | GRCh38 reference path revisit share, 22q11.2, windows0, -p 90, rep1 (manuscript 3.7: 11.2% and 9.1% at -p 98 monolithic) | computed: share column of the GRCh38 row; from docs/results/tier3_path_revisits_rep1.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C346 | 0.112 | fraction | GRCh38 reference path revisit share, 17q21.31, monolithic, -p 98, rep1 (manuscript 3.7: 11.2% and 9.1% at -p 98 monolithic) | computed: share column of the GRCh38 row; from docs/results/tier3_path_revisits_p98.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C347 | 0.075 | fraction | GRCh38 reference path revisit share, 17q21.31, windows0, -p 98, rep1 (manuscript 3.7: 11.2% and 9.1% at -p 98 monolithic) | computed: share column of the GRCh38 row; from docs/results/tier3_path_revisits_p98.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C348 | 0.090 | fraction | GRCh38 reference path revisit share, 22q11.2, monolithic, -p 98, rep1 (manuscript 3.7: 11.2% and 9.1% at -p 98 monolithic) | computed: share column of the GRCh38 row; from docs/results/tier3_path_revisits_p98.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C349 | 0.014 | fraction | GRCh38 reference path revisit share, 22q11.2, windows0, -p 98, rep1 (manuscript 3.7: 11.2% and 9.1% at -p 98 monolithic) | computed: share column of the GRCh38 row; from docs/results/tier3_path_revisits_p98.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38 |
| N-C350 | +90,473 | bp | Tier 3 E2 17q21.31 windows0: node sequence vs monolithic, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["windows0"]["excess_bp"] |
| N-C351 | 0.646 | F1 | Tier 3 E2 17q21.31 windows0: exact-match F1 vs monolithic, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["windows0"]["f1_vs_mono_exact"] |
| N-C352 | 381 | s | Tier 3 E2 17q21.31 windows0: CPU all builds, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["windows0"]["cpu_s"] |
| N-C353 | 94 | s | Tier 3 E2 17q21.31 windows0: longest build, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["windows0"]["max_wall_s"] |
| N-C354 | 967 | MB | Tier 3 E2 17q21.31 windows0: peak memory, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["windows0"]["peak_rss_mb"] |
| N-C355 | 3 | n | Tier 3 E2 17q21.31 windows0: number of PGGB builds, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["windows0"]["builds"] |
| N-C356 | -53,620 | bp | Tier 3 E2 17q21.31 sdgroup: node sequence vs monolithic, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["sdgroup"]["excess_bp"] |
| N-C357 | 0.794 | F1 | Tier 3 E2 17q21.31 sdgroup: exact-match F1 vs monolithic, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["sdgroup"]["f1_vs_mono_exact"] |
| N-C358 | 452 | s | Tier 3 E2 17q21.31 sdgroup: CPU all builds, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["sdgroup"]["cpu_s"] |
| N-C359 | 118 | s | Tier 3 E2 17q21.31 sdgroup: longest build, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["sdgroup"]["max_wall_s"] |
| N-C360 | 967 | MB | Tier 3 E2 17q21.31 sdgroup: peak memory, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["sdgroup"]["peak_rss_mb"] |
| N-C361 | 2 | n | Tier 3 E2 17q21.31 sdgroup: number of PGGB builds, rep1 | docs/results/tier3.json ["runs"]["r17/rep1"]["sdgroup"]["builds"] |
| N-C362 | 320 / 120 | s | Tier 3 E2 17q21.31 monolithic CPU / wall, rep1 | computed: cpu_s, wall_s; from docs/results/tier3.json ["runs"]["r17/rep1"]["monolithic"]["cpu_s"] |
| N-C363 | {'group_01': 'chunk_0001,chunk_0003', 'group_02': 'chunk_0002'} | text | Tier 3 E2 17q21.31 sdgroup groups (chunk-group description) | docs/results/tier3.json ["runs"]["r17/rep1"]["sdgroup"]["groups"] |
| N-C364 | +284,710 | bp | Tier 3 E2 22q11.2 windows0: node sequence vs monolithic, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["windows0"]["excess_bp"] |
| N-C365 | 0.660 | F1 | Tier 3 E2 22q11.2 windows0: exact-match F1 vs monolithic, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["windows0"]["f1_vs_mono_exact"] |
| N-C366 | 1,284 | s | Tier 3 E2 22q11.2 windows0: CPU all builds, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["windows0"]["cpu_s"] |
| N-C367 | 159 | s | Tier 3 E2 22q11.2 windows0: longest build, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["windows0"]["max_wall_s"] |
| N-C368 | 969 | MB | Tier 3 E2 22q11.2 windows0: peak memory, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["windows0"]["peak_rss_mb"] |
| N-C369 | 7 | n | Tier 3 E2 22q11.2 windows0: number of PGGB builds, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["windows0"]["builds"] |
| N-C370 | -106,654 | bp | Tier 3 E2 22q11.2 sdgroup: node sequence vs monolithic, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["sdgroup"]["excess_bp"] |
| N-C371 | 0.719 | F1 | Tier 3 E2 22q11.2 sdgroup: exact-match F1 vs monolithic, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["sdgroup"]["f1_vs_mono_exact"] |
| N-C372 | 1,860 | s | Tier 3 E2 22q11.2 sdgroup: CPU all builds, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["sdgroup"]["cpu_s"] |
| N-C373 | 398 | s | Tier 3 E2 22q11.2 sdgroup: longest build, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["sdgroup"]["max_wall_s"] |
| N-C374 | 968 | MB | Tier 3 E2 22q11.2 sdgroup: peak memory, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["sdgroup"]["peak_rss_mb"] |
| N-C375 | 5 | n | Tier 3 E2 22q11.2 sdgroup: number of PGGB builds, rep1 | docs/results/tier3.json ["runs"]["r22/rep1"]["sdgroup"]["builds"] |
| N-C376 | 1130 / 383 | s | Tier 3 E2 22q11.2 monolithic CPU / wall, rep1 | computed: cpu_s, wall_s; from docs/results/tier3.json ["runs"]["r22/rep1"]["monolithic"]["cpu_s"] |
| N-C377 | {'group_01': 'chunk_0001,chunk_0005,chunk_0007', 'group_02': 'chunk_0002', 'group_03': 'chunk_0003', 'group_04': 'chunk_0004', 'group_05': 'chunk_0006'} | text | Tier 3 E2 22q11.2 sdgroup groups (chunk-group description) | docs/results/tier3.json ["runs"]["r22/rep1"]["sdgroup"]["groups"] |
| N-C378 | True | bool | impg lace vs our stitch (windows0), 17q21.31, rep1: identical nodes, bp and truth scores | computed: windows0.nodes,bp,truth == lace_windows0; from docs/results/tier3.json ["runs"]["r17/rep1"]["lace_windows0"]["nodes"] |
| N-C379 | True | bool | impg lace vs our stitch (windows0), chr21 1 Mb, rep1: identical nodes, bp and truth scores | computed: windows0.nodes,bp,truth == lace_windows0; from docs/results/tier3.json ["runs"]["r21/rep1"]["lace_windows0"]["nodes"] |
| N-C380 | True | bool | impg lace vs our stitch (windows0), 22q11.2, rep1: identical nodes, bp and truth scores | computed: windows0.nodes,bp,truth == lace_windows0; from docs/results/tier3.json ["runs"]["r22/rep1"]["lace_windows0"]["nodes"] |
| N-C381 | 10,066,965 | bp | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, monolithic: node sequence (write-up 10,066,965) | docs/results/tier3.json ["runs"]["r21x/rep1"]["monolithic"]["bp"] |
| N-C382 | 1,681 | s | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, monolithic: CPU | docs/results/tier3.json ["runs"]["r21x/rep1"]["monolithic"]["cpu_s"] |
| N-C383 | 582 | s | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, monolithic: wall | docs/results/tier3.json ["runs"]["r21x/rep1"]["monolithic"]["wall_s"] |
| N-C384 | 2,840 | MB | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, monolithic: peak memory | docs/results/tier3.json ["runs"]["r21x/rep1"]["monolithic"]["peak_rss_mb"] |
| N-C385 | 0.979 | F1 | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, monolithic: truth F1 all (vcfbub -a 100000) | docs/results/tier3.json ["runs"]["r21x/rep1"]["monolithic"]["truth"]["all"]["total"]["f1"] |
| N-C386 | 0.928 | F1 | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, monolithic: truth SV F1 (vcfbub -a 100000) | docs/results/tier3.json ["runs"]["r21x/rep1"]["monolithic"]["truth"]["sv"]["total"]["f1"] |
| N-C387 | +278 | bp | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 25 x 400 kb: node sequence vs monolithic | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows0"]["excess_bp"] |
| N-C388 | 0.995 | F1 | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 25 x 400 kb: exact-match F1 vs monolithic | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows0"]["f1_vs_mono_exact"] |
| N-C389 | 2,544 | s | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 25 x 400 kb: CPU, all builds | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows0"]["cpu_s"] |
| N-C390 | 1.51 | ratio | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 25 x 400 kb: CPU overhead vs monolithic (write-up: 1.51x / 1.22x / 1.06x) | computed: cpu_s / monolithic cpu_s; from docs/results/tier3.json ["runs"]["r21x/rep1"]["windows0"]["cpu_s"]; docs/results/tier3.json ["runs"]["r21x/rep1"]["monolithic"]["cpu_s"] |
| N-C391 | 75 | s | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 25 x 400 kb: longest build | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows0"]["max_wall_s"] |
| N-C392 | 969 | MB | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 25 x 400 kb: peak memory per build | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows0"]["peak_rss_mb"] |
| N-C393 | 5/5 / 25 builds | text | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 25 x 400 kb: seams-identical haplotypes / number of builds | computed: fields; from docs/results/tier3.json ["runs"]["r21x/rep1"]["windows0"]["haplotypes_identical"] |
| N-C394 | 0.979 | F1 | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 25 x 400 kb: truth F1 all (vcfbub -a 100000) | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows0"]["truth"]["all"]["total"]["f1"] |
| N-C395 | 0.936 | F1 | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 25 x 400 kb: truth SV F1 (vcfbub -a 100000) | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows0"]["truth"]["sv"]["total"]["f1"] |
| N-C396 | -180 | bp | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 10 x 1 Mb: node sequence vs monolithic | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows1m"]["excess_bp"] |
| N-C397 | 0.997 | F1 | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 10 x 1 Mb: exact-match F1 vs monolithic | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows1m"]["f1_vs_mono_exact"] |
| N-C398 | 2,057 | s | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 10 x 1 Mb: CPU, all builds | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows1m"]["cpu_s"] |
| N-C399 | 1.22 | ratio | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 10 x 1 Mb: CPU overhead vs monolithic (write-up: 1.51x / 1.22x / 1.06x) | computed: cpu_s / monolithic cpu_s; from docs/results/tier3.json ["runs"]["r21x/rep1"]["windows1m"]["cpu_s"]; docs/results/tier3.json ["runs"]["r21x/rep1"]["monolithic"]["cpu_s"] |
| N-C400 | 109 | s | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 10 x 1 Mb: longest build | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows1m"]["max_wall_s"] |
| N-C401 | 971 | MB | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 10 x 1 Mb: peak memory per build | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows1m"]["peak_rss_mb"] |
| N-C402 | 5/5 / 10 builds | text | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 10 x 1 Mb: seams-identical haplotypes / number of builds | computed: fields; from docs/results/tier3.json ["runs"]["r21x/rep1"]["windows1m"]["haplotypes_identical"] |
| N-C403 | 0.979 | F1 | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 10 x 1 Mb: truth F1 all (vcfbub -a 100000) | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows1m"]["truth"]["all"]["total"]["f1"] |
| N-C404 | 0.928 | F1 | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 10 x 1 Mb: truth SV F1 (vcfbub -a 100000) | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows1m"]["truth"]["sv"]["total"]["f1"] |
| N-C405 | -303 | bp | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 4 x 2.5 Mb: node sequence vs monolithic | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows2500k"]["excess_bp"] |
| N-C406 | 0.998 | F1 | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 4 x 2.5 Mb: exact-match F1 vs monolithic | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows2500k"]["f1_vs_mono_exact"] |
| N-C407 | 1,785 | s | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 4 x 2.5 Mb: CPU, all builds | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows2500k"]["cpu_s"] |
| N-C408 | 1.06 | ratio | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 4 x 2.5 Mb: CPU overhead vs monolithic (write-up: 1.51x / 1.22x / 1.06x) | computed: cpu_s / monolithic cpu_s; from docs/results/tier3.json ["runs"]["r21x/rep1"]["windows2500k"]["cpu_s"]; docs/results/tier3.json ["runs"]["r21x/rep1"]["monolithic"]["cpu_s"] |
| N-C409 | 189 | s | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 4 x 2.5 Mb: longest build | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows2500k"]["max_wall_s"] |
| N-C410 | 979 | MB | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 4 x 2.5 Mb: peak memory per build | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows2500k"]["peak_rss_mb"] |
| N-C411 | 5/5 / 4 builds | text | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 4 x 2.5 Mb: seams-identical haplotypes / number of builds | computed: fields; from docs/results/tier3.json ["runs"]["r21x/rep1"]["windows2500k"]["haplotypes_identical"] |
| N-C412 | 0.979 | F1 | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 4 x 2.5 Mb: truth F1 all (vcfbub -a 100000) | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows2500k"]["truth"]["all"]["total"]["f1"] |
| N-C413 | 0.928 | F1 | 10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, 4 x 2.5 Mb: truth SV F1 (vcfbub -a 100000) | docs/results/tier3.json ["runs"]["r21x/rep1"]["windows2500k"]["truth"]["sv"]["total"]["f1"] |
| N-C414 | 6.2 | ratio | Monolithic CPU growth 1 Mb -> 10 Mb (write-up: 6.2x; 271 -> 1,681 s) | computed: 10 Mb mono cpu / 1 Mb mono cpu; from docs/results/tier3.json ["runs"]["r21x/rep1"]["monolithic"]["cpu_s"]; docs/results/tier3.json ["runs"]["r21/rep1"]["monolithic"]["cpu_s"] |
| N-C415 | 0 ; 0.9956 | bp ; F1 | Tier 3 E3 N=10, windows0: extra node sequence within 10 kb of a cut / truvari F1 vs rep2 monolithic (2nd scaling replicate) | computed: seam_metrics fields; from docs/results/tier3.json ["runs"]["scaling/N10/rep2"]["seam_metrics"]["windows0"]["excess_bp_near_cut"]; docs/results/tier3.json ["runs"]["scaling/N10/rep2"]["seam_metrics"]["windows0"]["truvari"]["f1"] |
| N-C416 | 0 ; 0.9962 | bp ; F1 | Tier 3 E3 N=10, hotspots300: extra node sequence within 10 kb of a cut / truvari F1 vs rep2 monolithic (2nd scaling replicate) | computed: seam_metrics fields; from docs/results/tier3.json ["runs"]["scaling/N10/rep2"]["seam_metrics"]["hotspots300"]["excess_bp_near_cut"]; docs/results/tier3.json ["runs"]["scaling/N10/rep2"]["seam_metrics"]["hotspots300"]["truvari"]["f1"] |
| N-C417 | 100 ; 0.9963 | bp ; F1 | Tier 3 E3 N=10, hotspots50: extra node sequence within 10 kb of a cut / truvari F1 vs rep2 monolithic (2nd scaling replicate) | computed: seam_metrics fields; from docs/results/tier3.json ["runs"]["scaling/N10/rep2"]["seam_metrics"]["hotspots50"]["excess_bp_near_cut"]; docs/results/tier3.json ["runs"]["scaling/N10/rep2"]["seam_metrics"]["hotspots50"]["truvari"]["f1"] |
| N-C418 | 13,442 ; 1,008,293 ; 153 s ; 365 s ; 972 MB | mixed | Tier 3 E3 monolithic N=10 rep2: nodes ; node sequence ; wall ; CPU ; peak memory | computed: fields; from docs/results/tier3.json ["runs"]["scaling/N10/rep2"]["monolithic"]["nodes"] |
| N-C419 | 430 s ; 1.18x ; 86 s ; 56% ; 969 MB | mixed | Tier 3 E3 N=10, windows0: CPU ; CPU ratio vs rep2 monolithic ; longest chunk wall ; wall % of monolithic ; peak memory | computed: fields; from docs/results/tier3.json ["runs"]["scaling/N10/rep2"]["windows0"]["cpu_s"]; docs/results/tier3.json ["runs"]["scaling/N10/rep2"]["monolithic"]["cpu_s"] |
| N-C420 | 435 s ; 1.19x ; 86 s ; 57% ; 968 MB | mixed | Tier 3 E3 N=10, hotspots300: CPU ; CPU ratio vs rep2 monolithic ; longest chunk wall ; wall % of monolithic ; peak memory | computed: fields; from docs/results/tier3.json ["runs"]["scaling/N10/rep2"]["hotspots300"]["cpu_s"]; docs/results/tier3.json ["runs"]["scaling/N10/rep2"]["monolithic"]["cpu_s"] |
| N-C421 | 660 s ; 1.81x ; 79 s ; 52% ; 968 MB | mixed | Tier 3 E3 N=10, hotspots50: CPU ; CPU ratio vs rep2 monolithic ; longest chunk wall ; wall % of monolithic ; peak memory | computed: fields; from docs/results/tier3.json ["runs"]["scaling/N10/rep2"]["hotspots50"]["cpu_s"]; docs/results/tier3.json ["runs"]["scaling/N10/rep2"]["monolithic"]["cpu_s"] |
| N-C422 | 4 ; 0.9982 | bp ; F1 | Tier 3 E3 N=20, windows0: extra node sequence within 10 kb of a cut / truvari F1 vs rep2 monolithic (2nd scaling replicate) | computed: seam_metrics fields; from docs/results/tier3.json ["runs"]["scaling/N20/rep2"]["seam_metrics"]["windows0"]["excess_bp_near_cut"]; docs/results/tier3.json ["runs"]["scaling/N20/rep2"]["seam_metrics"]["windows0"]["truvari"]["f1"] |
| N-C423 | -2 ; 0.9931 | bp ; F1 | Tier 3 E3 N=20, hotspots300: extra node sequence within 10 kb of a cut / truvari F1 vs rep2 monolithic (2nd scaling replicate) | computed: seam_metrics fields; from docs/results/tier3.json ["runs"]["scaling/N20/rep2"]["seam_metrics"]["hotspots300"]["excess_bp_near_cut"]; docs/results/tier3.json ["runs"]["scaling/N20/rep2"]["seam_metrics"]["hotspots300"]["truvari"]["f1"] |
| N-C424 | 7 ; 0.9923 | bp ; F1 | Tier 3 E3 N=20, hotspots50: extra node sequence within 10 kb of a cut / truvari F1 vs rep2 monolithic (2nd scaling replicate) | computed: seam_metrics fields; from docs/results/tier3.json ["runs"]["scaling/N20/rep2"]["seam_metrics"]["hotspots50"]["excess_bp_near_cut"]; docs/results/tier3.json ["runs"]["scaling/N20/rep2"]["seam_metrics"]["hotspots50"]["truvari"]["f1"] |
| N-C425 | 18,218 ; 1,011,246 ; 248 s ; 712 s ; 1,181 MB | mixed | Tier 3 E3 monolithic N=20 rep2: nodes ; node sequence ; wall ; CPU ; peak memory | computed: fields; from docs/results/tier3.json ["runs"]["scaling/N20/rep2"]["monolithic"]["nodes"] |
| N-C426 | 793 s ; 1.11x ; 122 s ; 49% ; 970 MB | mixed | Tier 3 E3 N=20, windows0: CPU ; CPU ratio vs rep2 monolithic ; longest chunk wall ; wall % of monolithic ; peak memory | computed: fields; from docs/results/tier3.json ["runs"]["scaling/N20/rep2"]["windows0"]["cpu_s"]; docs/results/tier3.json ["runs"]["scaling/N20/rep2"]["monolithic"]["cpu_s"] |
| N-C427 | 810 s ; 1.14x ; 123 s ; 50% ; 969 MB | mixed | Tier 3 E3 N=20, hotspots300: CPU ; CPU ratio vs rep2 monolithic ; longest chunk wall ; wall % of monolithic ; peak memory | computed: fields; from docs/results/tier3.json ["runs"]["scaling/N20/rep2"]["hotspots300"]["cpu_s"]; docs/results/tier3.json ["runs"]["scaling/N20/rep2"]["monolithic"]["cpu_s"] |
| N-C428 | 976 s ; 1.37x ; 103 s ; 41% ; 968 MB | mixed | Tier 3 E3 N=20, hotspots50: CPU ; CPU ratio vs rep2 monolithic ; longest chunk wall ; wall % of monolithic ; peak memory | computed: fields; from docs/results/tier3.json ["runs"]["scaling/N20/rep2"]["hotspots50"]["cpu_s"]; docs/results/tier3.json ["runs"]["scaling/N20/rep2"]["monolithic"]["cpu_s"] |
| N-C429 | 0 ; 0.9934 | bp ; F1 | Tier 3 E3 N=40, windows0: extra node sequence within 10 kb of a cut / truvari F1 vs rep2 monolithic (2nd scaling replicate) | computed: seam_metrics fields; from docs/results/tier3.json ["runs"]["scaling/N40/rep2"]["seam_metrics"]["windows0"]["excess_bp_near_cut"]; docs/results/tier3.json ["runs"]["scaling/N40/rep2"]["seam_metrics"]["windows0"]["truvari"]["f1"] |
| N-C430 | 0 ; 0.9861 | bp ; F1 | Tier 3 E3 N=40, hotspots300: extra node sequence within 10 kb of a cut / truvari F1 vs rep2 monolithic (2nd scaling replicate) | computed: seam_metrics fields; from docs/results/tier3.json ["runs"]["scaling/N40/rep2"]["seam_metrics"]["hotspots300"]["excess_bp_near_cut"]; docs/results/tier3.json ["runs"]["scaling/N40/rep2"]["seam_metrics"]["hotspots300"]["truvari"]["f1"] |
| N-C431 | -35 ; 0.9888 | bp ; F1 | Tier 3 E3 N=40, hotspots50: extra node sequence within 10 kb of a cut / truvari F1 vs rep2 monolithic (2nd scaling replicate) | computed: seam_metrics fields; from docs/results/tier3.json ["runs"]["scaling/N40/rep2"]["seam_metrics"]["hotspots50"]["excess_bp_near_cut"]; docs/results/tier3.json ["runs"]["scaling/N40/rep2"]["seam_metrics"]["hotspots50"]["truvari"]["f1"] |
| N-C432 | 23,120 ; 1,013,737 ; 525 s ; 1745 s ; 2,210 MB | mixed | Tier 3 E3 monolithic N=40 rep2: nodes ; node sequence ; wall ; CPU ; peak memory | computed: fields; from docs/results/tier3.json ["runs"]["scaling/N40/rep2"]["monolithic"]["nodes"] |
| N-C433 | 1778 s ; 1.02x ; 211 s ; 40% ; 971 MB | mixed | Tier 3 E3 N=40, windows0: CPU ; CPU ratio vs rep2 monolithic ; longest chunk wall ; wall % of monolithic ; peak memory | computed: fields; from docs/results/tier3.json ["runs"]["scaling/N40/rep2"]["windows0"]["cpu_s"]; docs/results/tier3.json ["runs"]["scaling/N40/rep2"]["monolithic"]["cpu_s"] |
| N-C434 | 1733 s ; 0.99x ; 222 s ; 42% ; 970 MB | mixed | Tier 3 E3 N=40, hotspots300: CPU ; CPU ratio vs rep2 monolithic ; longest chunk wall ; wall % of monolithic ; peak memory | computed: fields; from docs/results/tier3.json ["runs"]["scaling/N40/rep2"]["hotspots300"]["cpu_s"]; docs/results/tier3.json ["runs"]["scaling/N40/rep2"]["monolithic"]["cpu_s"] |
| N-C435 | 1772 s ; 1.02x ; 155 s ; 29% ; 777 MB | mixed | Tier 3 E3 N=40, hotspots50: CPU ; CPU ratio vs rep2 monolithic ; longest chunk wall ; wall % of monolithic ; peak memory | computed: fields; from docs/results/tier3.json ["runs"]["scaling/N40/rep2"]["hotspots50"]["cpu_s"]; docs/results/tier3.json ["runs"]["scaling/N40/rep2"]["monolithic"]["cpu_s"] |
| N-C436 | 3 | n of 3 | windows0 F1 higher than BOTH hotspot layouts in how many of 3 N values, Tier 2 rep1 | computed: count windows0 > max(hotspots300, hotspots50); from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["windows0"]["f1"] |
| N-C437 | 1 | n of 3 | windows0 F1 higher than BOTH hotspot layouts in how many of 3 N values, Tier 2 rep2 (tier2.json) | computed: count windows0 > max(hotspots300, hotspots50); from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["windows0"]["f1"] |
| N-C438 | 2 | n of 3 | windows0 F1 higher than BOTH hotspot layouts in how many of 3 N values, Tier 3 E3 rep2 (tier3.json) | computed: count windows0 > max(hotspots300, hotspots50); from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["windows0"]["f1"] |
| N-C439 | 4 | of 6 | windows0 higher than hotspots300 in how many of the 6 (N x Tier 2 rep) runs (TIER2.md: 4 of 6) | computed: count; from docs/results/tier2.json ["scaling_rep1"]["N10/rep1"]["windows0"]["f1"] |
| N-C440 | 5 | of 6 | windows0 higher than both hotspot layouts in how many of the 6 (N x {Tier 2 rep1, Tier 3 E3 rep2}) comparisons (TIER3.md/manuscript: 5 of 6) | computed: count; from docs/results/tier3.json ["runs"]["scaling/N10/rep2"]["seam_metrics"]["windows0"]["truvari"]["f1"] |
| N-C441 | 80 / 4 / 222 | nodes | Monolithic node drift between Tier 3 E3 rep2 and Tier 2 rep1 at N = 10 / 20 / 40 (write-up: 4 to 222) | computed: /E3 rep2 nodes - Tier 2 rep1 nodes/; from docs/results/tier3.json ["runs"]["scaling/N40/rep2"]["monolithic"]["nodes"]; docs/results/tier2.json ["scaling_rep1"]["N40/rep1"]["mono"]["nodes"] |
| N-C442 | 806 / 276 / 928 / 120 | s | 22q11.2 -p 98 monolithic CPU / wall (write-up: 806 s / 276 s) and windows0 CPU / longest chunk (928 s / 120 s) | computed: fields; from docs/results/tier3.json ["runs"]["p98/r22/rep1"]["monolithic"]["cpu_s"] |
| N-C443 | 1.15 | ratio | 22q11.2 -p 98 CPU overhead windows0 / monolithic (write-up: 1.15x) | computed: cpu ratio; from docs/results/tier3.json ["runs"]["p98/r22/rep1"]["windows0"]["cpu_s"]; docs/results/tier3.json ["runs"]["p98/r22/rep1"]["monolithic"]["cpu_s"] |
| N-C444 | 0.468 -> 0.862 ; 0.239 -> 0.929 | F1 | vcfbub -a 100000 vs -a 10000 on the -p 98 monolithic graph: F1 17q21.31 ; 22q11.2 | computed: a100k -> a10k; from docs/results/tier3.json ["runs"]["p98/r17/rep1"]["monolithic"]["truth"]["all"]["total"]["f1"] |
| N-C445 | 0.003 | F1 | Chunked graphs' dependence on vcfbub cut: max /F1 a100k - F1 a10k/ over windows0, all, -p 90 and -p 98 (write-up: at most 0.003) | computed: max abs diff; from docs/results/tier3.json ["runs"]["r22/rep1"]["windows0"]["truth"]["all"]["total"]["f1"] |
| N-C446 | 0.048 | F1 | Chunked graphs: max /SV F1 a100k - a10k/ windows0 (write-up: up to 0.05 in 22q11.2) | computed: max abs diff; from docs/results/tier3.json ["runs"]["r22/rep1"]["windows0"]["truth"]["sv"]["total"]["f1"] |
| N-C447 | 2.75 | CPU-h | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), mono: CPU, all builds | computed: cost.cpu_s/3600; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["cost"]["cpu_s"] |
| N-C448 | 48.8 | min | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), mono: longest build | computed: cost.max_wall_s/60; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["cost"]["max_wall_s"] |
| N-C449 | 12.05 | GB | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), mono: peak memory of the largest job | computed: cost.max_peak_rss_mb/1000; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["cost"]["max_peak_rss_mb"] |
| N-C450 | 53.2 | CPU-s/Mb/hap | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), mono: CPU-s per Mb per haplotype (31 Mb, N, GRCh38 not counted) | computed: cost.cpu_s/31/N; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["cost"]["cpu_s"] |
| N-C451 | 1 | s | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), mono: stitch time | docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["stitch_s"] |
| N-C452 | 0.976 / 0.862 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), mono: truth F1 all / SV F1 / SV F1 in-SD, vcfbub 100k | computed: all.total.f1, sv.total.f1; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["truth_a100k"]["all"]["total"]["f1"]; docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["truth_a100k"]["sv"]["total"]["f1"] |
| N-C453 | 0.976 / 0.862 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), mono: truth F1 all / SV F1 / SV F1 in-SD, vcfbub a10k | computed: all.total.f1, sv.total.f1; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["truth_a10k"]["all"]["total"]["f1"]; docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C454 | 0.980 / 0.980 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), mono: HG002 vs GIAB v5.0q F1 hap1 / hap2 (all sizes), vcfbub -a 100000 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["truth_a100k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C455 | 0.980 / 0.980 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), mono: HG002 vs GIAB F1 hap1 / hap2, vcfbub -a 10000 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["truth_a10k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C456 | 0.0011 | fraction | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), mono: max path revisit share over all paths (write-up: 0.1% or less) | computed: max path_revisit_share; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["path_revisit_share"] |
| N-C457 | 1,700 ; fn=258 | SVs | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), mono: truth SV count (tp_base+fn; write-up 1,700) and SV false negatives | computed: tp_base+fn; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["truth_a100k"]["sv"]["total"]["tp_base"] |
| N-C458 | 278,118 ; 385,361 | count | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), mono: nodes ; edges | computed: stats; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["stats"]["nodes"] |
| N-C459 | 2.88 | CPU-h | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: CPU, all builds | computed: cost.cpu_s/3600; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["cost"]["cpu_s"] |
| N-C460 | 3.4 | min | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: longest build | computed: cost.max_wall_s/60; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["cost"]["max_wall_s"] |
| N-C461 | 0.97 | GB | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: peak memory of the largest job | computed: cost.max_peak_rss_mb/1000; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["cost"]["max_peak_rss_mb"] |
| N-C462 | 55.7 | CPU-s/Mb/hap | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: CPU-s per Mb per haplotype (31 Mb, N, GRCh38 not counted) | computed: cost.cpu_s/31/N; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["cost"]["cpu_s"] |
| N-C463 | 6 | s | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: stitch time | docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["stitch_s"] |
| N-C464 | 28/28 ; 7/7 | text | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: seams passed / haplotype paths identical to monolithic | computed: fields; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["boundaries_pass"] |
| N-C465 | 1.05 | ratio | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: CPU vs monolithic (write-up: 1.05 hotspots, 1.08 windows) | computed: cpu_s / mono cpu_s; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["cost"]["cpu_s"]; docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["cost"]["cpu_s"] |
| N-C466 | 0.976 / 0.855 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: truth F1 all / SV F1 / SV F1 in-SD, vcfbub 100k | computed: all.total.f1, sv.total.f1; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a100k"]["all"]["total"]["f1"]; docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a100k"]["sv"]["total"]["f1"] |
| N-C467 | 0.976 / 0.855 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: truth F1 all / SV F1 / SV F1 in-SD, vcfbub a10k | computed: all.total.f1, sv.total.f1; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a10k"]["all"]["total"]["f1"]; docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C468 | 0.980 / 0.980 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: HG002 vs GIAB v5.0q F1 hap1 / hap2 (all sizes), vcfbub -a 100000 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a100k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C469 | 0.980 / 0.980 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: HG002 vs GIAB F1 hap1 / hap2, vcfbub -a 10000 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a10k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C470 | 0.0010 | fraction | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: max path revisit share over all paths (write-up: 0.1% or less) | computed: max path_revisit_share; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["path_revisit_share"] |
| N-C471 | 1,700 ; fn=262 | SVs | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: truth SV count (tp_base+fn; write-up 1,700) and SV false negatives | computed: tp_base+fn; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a100k"]["sv"]["total"]["tp_base"] |
| N-C472 | 2.96 | CPU-h | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), windows1m: CPU, all builds | computed: cost.cpu_s/3600; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.windows1m"]["cost"]["cpu_s"] |
| N-C473 | 3.0 | min | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), windows1m: longest build | computed: cost.max_wall_s/60; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.windows1m"]["cost"]["max_wall_s"] |
| N-C474 | 0.97 | GB | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), windows1m: peak memory of the largest job | computed: cost.max_peak_rss_mb/1000; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.windows1m"]["cost"]["max_peak_rss_mb"] |
| N-C475 | 57.4 | CPU-s/Mb/hap | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), windows1m: CPU-s per Mb per haplotype (31 Mb, N, GRCh38 not counted) | computed: cost.cpu_s/31/N; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.windows1m"]["cost"]["cpu_s"] |
| N-C476 | 5 | s | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), windows1m: stitch time | docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.windows1m"]["stitch_s"] |
| N-C477 | 30/30 ; 7/7 | text | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), windows1m: seams passed / haplotype paths identical to monolithic | computed: fields; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.windows1m"]["boundaries_pass"] |
| N-C478 | 1.08 | ratio | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), windows1m: CPU vs monolithic (write-up: 1.05 hotspots, 1.08 windows) | computed: cpu_s / mono cpu_s; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.windows1m"]["cost"]["cpu_s"]; docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["cost"]["cpu_s"] |
| N-C479 | 0.976 / 0.875 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), windows1m: truth F1 all / SV F1 / SV F1 in-SD, vcfbub 100k | computed: all.total.f1, sv.total.f1; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.windows1m"]["truth_a100k"]["all"]["total"]["f1"]; docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.windows1m"]["truth_a100k"]["sv"]["total"]["f1"] |
| N-C480 | 0.976 / 0.875 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), windows1m: truth F1 all / SV F1 / SV F1 in-SD, vcfbub a10k | computed: all.total.f1, sv.total.f1; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.windows1m"]["truth_a10k"]["all"]["total"]["f1"]; docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.windows1m"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C481 | 0.980 / 0.980 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), windows1m: HG002 vs GIAB v5.0q F1 hap1 / hap2 (all sizes), vcfbub -a 100000 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.windows1m"]["truth_a100k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C482 | 0.980 / 0.980 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), windows1m: HG002 vs GIAB F1 hap1 / hap2, vcfbub -a 10000 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.windows1m"]["truth_a10k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C483 | 0.0010 | fraction | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), windows1m: max path revisit share over all paths (write-up: 0.1% or less) | computed: max path_revisit_share; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.windows1m"]["path_revisit_share"] |
| N-C484 | 1,700 ; fn=233 | SVs | Tier 4 arm chr21:15-46 Mb (31 Mb), N=6 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), windows1m: truth SV count (tp_base+fn; write-up 1,700) and SV false negatives | computed: tp_base+fn; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.windows1m"]["truth_a100k"]["sv"]["total"]["tp_base"] |
| N-C485 | ['chunk_0001'] | list | Tier 4 arm chr21:15-46 Mb (31 Mb), N=20 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), mono: missing chunks field (result not produced; kill reason/time not in file) | computed: missing; from docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json ["graphs"]["arm.mono"]["missing"] |
| N-C486 | 8.31 | CPU-h | Tier 4 arm chr21:15-46 Mb (31 Mb), N=20 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: CPU, all builds | computed: cost.cpu_s/3600; from docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json ["graphs"]["arm.hotspots1m"]["cost"]["cpu_s"] |
| N-C487 | 8.2 | min | Tier 4 arm chr21:15-46 Mb (31 Mb), N=20 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: longest build | computed: cost.max_wall_s/60; from docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json ["graphs"]["arm.hotspots1m"]["cost"]["max_wall_s"] |
| N-C488 | 1.50 | GB | Tier 4 arm chr21:15-46 Mb (31 Mb), N=20 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: peak memory of the largest job | computed: cost.max_peak_rss_mb/1000; from docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json ["graphs"]["arm.hotspots1m"]["cost"]["max_peak_rss_mb"] |
| N-C489 | 48.3 | CPU-s/Mb/hap | Tier 4 arm chr21:15-46 Mb (31 Mb), N=20 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: CPU-s per Mb per haplotype (31 Mb, N, GRCh38 not counted) | computed: cost.cpu_s/31/N; from docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json ["graphs"]["arm.hotspots1m"]["cost"]["cpu_s"] |
| N-C490 | 16 | s | Tier 4 arm chr21:15-46 Mb (31 Mb), N=20 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: stitch time | docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json ["graphs"]["arm.hotspots1m"]["stitch_s"] |
| N-C491 | 28/28 ; None/None | text | Tier 4 arm chr21:15-46 Mb (31 Mb), N=20 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: seams passed / haplotype paths identical to monolithic | computed: fields; from docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json ["graphs"]["arm.hotspots1m"]["boundaries_pass"] |
| N-C492 | 0.972 / 0.844 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=20 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: truth F1 all / SV F1 / SV F1 in-SD, vcfbub 100k | computed: all.total.f1, sv.total.f1; from docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a100k"]["all"]["total"]["f1"]; docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a100k"]["sv"]["total"]["f1"] |
| N-C493 | 0.972 / 0.842 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=20 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: truth F1 all / SV F1 / SV F1 in-SD, vcfbub a10k | computed: all.total.f1, sv.total.f1; from docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a10k"]["all"]["total"]["f1"]; docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C494 | 0.975 / 0.976 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=20 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: HG002 vs GIAB v5.0q F1 hap1 / hap2 (all sizes), vcfbub -a 100000 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a100k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C495 | 0.975 / 0.976 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=20 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: HG002 vs GIAB F1 hap1 / hap2, vcfbub -a 10000 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a10k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C496 | 0.0050 | fraction | Tier 4 arm chr21:15-46 Mb (31 Mb), N=20 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: max path revisit share over all paths (write-up: 0.1% or less) | computed: max path_revisit_share; from docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json ["graphs"]["arm.hotspots1m"]["path_revisit_share"] |
| N-C497 | ['chunk_0001'] | list | Tier 4 arm chr21:15-46 Mb (31 Mb), N=40 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), mono: missing chunks field (result not produced; kill reason/time not in file) | computed: missing; from docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json ["graphs"]["arm.mono"]["missing"] |
| N-C498 | 25.11 | CPU-h | Tier 4 arm chr21:15-46 Mb (31 Mb), N=40 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: CPU, all builds | computed: cost.cpu_s/3600; from docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json ["graphs"]["arm.hotspots1m"]["cost"]["cpu_s"] |
| N-C499 | 24.6 | min | Tier 4 arm chr21:15-46 Mb (31 Mb), N=40 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: longest build | computed: cost.max_wall_s/60; from docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json ["graphs"]["arm.hotspots1m"]["cost"]["max_wall_s"] |
| N-C500 | 2.96 | GB | Tier 4 arm chr21:15-46 Mb (31 Mb), N=40 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: peak memory of the largest job | computed: cost.max_peak_rss_mb/1000; from docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json ["graphs"]["arm.hotspots1m"]["cost"]["max_peak_rss_mb"] |
| N-C501 | 72.9 | CPU-s/Mb/hap | Tier 4 arm chr21:15-46 Mb (31 Mb), N=40 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: CPU-s per Mb per haplotype (31 Mb, N, GRCh38 not counted) | computed: cost.cpu_s/31/N; from docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json ["graphs"]["arm.hotspots1m"]["cost"]["cpu_s"] |
| N-C502 | 34 | s | Tier 4 arm chr21:15-46 Mb (31 Mb), N=40 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: stitch time | docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json ["graphs"]["arm.hotspots1m"]["stitch_s"] |
| N-C503 | 28/28 ; None/None | text | Tier 4 arm chr21:15-46 Mb (31 Mb), N=40 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: seams passed / haplotype paths identical to monolithic | computed: fields; from docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json ["graphs"]["arm.hotspots1m"]["boundaries_pass"] |
| N-C504 | 0.969 / 0.813 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=40 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: truth F1 all / SV F1 / SV F1 in-SD, vcfbub 100k | computed: all.total.f1, sv.total.f1; from docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a100k"]["all"]["total"]["f1"]; docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a100k"]["sv"]["total"]["f1"] |
| N-C505 | 0.969 / 0.812 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=40 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: truth F1 all / SV F1 / SV F1 in-SD, vcfbub a10k | computed: all.total.f1, sv.total.f1; from docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a10k"]["all"]["total"]["f1"]; docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C506 | 0.972 / 0.973 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=40 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: HG002 vs GIAB v5.0q F1 hap1 / hap2 (all sizes), vcfbub -a 100000 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a100k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C507 | 0.972 / 0.973 | F1 | Tier 4 arm chr21:15-46 Mb (31 Mb), N=40 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: HG002 vs GIAB F1 hap1 / hap2, vcfbub -a 10000 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a10k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C508 | 0.0053 | fraction | Tier 4 arm chr21:15-46 Mb (31 Mb), N=40 haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), hotspots1m: max path revisit share over all paths (write-up: 0.1% or less) | computed: max path_revisit_share; from docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json ["graphs"]["arm.hotspots1m"]["path_revisit_share"] |
| N-C509 | 2.9 / 3.0 | ratio | Tier 4 arm: total chunked CPU growth 6 -> 20 and 20 -> 40 haplotypes (write-up: 2.9x and 3.0x), hotspots1m | computed: cpu_s ratios; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["cost"]["cpu_s"]; docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json ["graphs"]["arm.hotspots1m"]["cost"]["cpu_s"]; docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json ["graphs"]["arm.hotspots1m"]["cost"]["cpu_s"] |
| N-C510 | 4 / 25 / 29 | calls | Tier 4 arm N=6: SV calls differing between graphs vs monolithic (tp_base shift; write-up: 25 to 40 of 1,700) | computed: /tp_base differences/ (hotspots-mono, windows-mono, hotspots-windows); from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["truth_a100k"]["sv"]["total"]["tp_base"]; docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["truth_a100k"]["sv"]["total"]["tp_base"]; docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.windows1m"]["truth_a100k"]["sv"]["total"]["tp_base"] |
| N-C511 | 0.0001 | F1 | Tier 4 arm: max /F1 all(-a 100000) - F1 all(-a 10000)/ over all graphs and N (write-up: within 0.002) | computed: max abs diff; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["truth_a100k"]["all"]["total"]["f1"]; docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["truth_a10k"]["all"]["total"]["f1"] |
| N-C512 | 204 ; 973 ; 604 | s ; MB ; s | Tier 4 arm: per-chunk maximum wall / RSS / CPU at N=6 hotspots1m (per-chunk dict) | computed: max over chunk_*; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["chunk"] |
| N-C513 | 494 ; 1,498 ; 1,209 ; 29 | s ; MB ; MB ; n | Tier 4 arm N=20 hotspots1m: per-chunk max wall ; max RSS ; median chunk RSS ; chunk count | computed: over chunk_*; from docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json ["graphs"]["arm.hotspots1m"]["chunk"] |
| N-C514 | 1476 ; 2,960 ; 2,411 ; 29 | s ; MB ; MB ; n | Tier 4 arm N=40 hotspots1m: per-chunk max wall ; max RSS ; median chunk RSS ; chunk count | computed: over chunk_*; from docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json ["graphs"]["arm.hotspots1m"]["chunk"] |
| N-C515 | 1.01 / 1.27 | Mb | Tier 4 arm chunk sizes N=6 hotspots1m: min / max bp (write-up: 1.01 to 1.27 Mb) | computed: min,max chunk bp; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.hotspots1m"]["chunk"] |
| N-C516 | 12.1 ; 48.8 | GB ; min | Tier 4 arm N=6 monolithic: cost fields vs write-up '49 min, 12.1 GB' (peak memory, longest build) | computed: fields; from docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json ["graphs"]["arm.mono"]["cost"]["max_peak_rss_mb"] |
| N-C517 | 0.898 / 0.897 | F1 | Tier 4 hard, 22q11.2, monolithic, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 all, vcfbub -a 100000 | docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r22.mono"]["truth_a100k"]["all"]["total"]["f1"] |
| N-C518 | 0.914 / 0.914 | F1 | Tier 4 hard, 22q11.2, monolithic, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 all, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r22.mono"]["truth_a10k"]["all"]["total"]["f1"] |
| N-C519 | 0.789 / 0.787 | F1 | Tier 4 hard, 22q11.2, monolithic, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 inside SDs, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r22.mono"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C520 | 0.801 / 0.799 | F1 | Tier 4 hard, 22q11.2, monolithic, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: SV F1, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r22.mono"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C521 | 159 | SVs | Tier 4 hard, 22q11.2, monolithic, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: truth SV count (tp_base+fn, rep1) | computed: tp_base+fn; from docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r22.mono"]["truth_a10k"]["sv"]["total"]["tp_base"] |
| N-C522 | 0.943 / 0.976 | F1 | Tier 4 hard, 22q11.2, monolithic, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: HG002 vs GIAB v5.0q F1 hap1 / hap2, vcfbub a10k, rep1 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_hard_n6_p90_rep1.json graphs["r22.mono"]["truth_a10k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C523 | 0.940 / 0.976 | F1 | Tier 4 hard, 22q11.2, monolithic, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: HG002 vs GIAB v5.0q F1 hap1 / hap2, vcfbub 100k, rep1 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_hard_n6_p90_rep1.json graphs["r22.mono"]["truth_a100k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C524 | 9,021,146 ; 0.103 ; 0.109 | bp ; fraction ; fraction | Tier 4 hard, 22q11.2, monolithic, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: node sequence ; GRCh38 path revisit share ; max revisit share over haplotype paths (rep1) | computed: stats.total_bp; path_revisit_share; from docs/results/tier4_runs/tier4_hard_n6_p90_rep1.json graphs["r22.mono"]["stats"]["total_bp"] |
| N-C525 | 2,488 s ; 1,936 MB / 1,552 s ; 1,955 MB | s ; MB | Tier 4 hard, 22q11.2, monolithic, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: CPU all builds ; peak memory of largest job | computed: cost fields rep1, rep2; from docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r22.mono"]["cost"] |
| N-C526 | 0.964 / 0.965 | F1 | Tier 4 hard, 22q11.2, windows0, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 all, vcfbub -a 100000 | docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r22.windows0"]["truth_a100k"]["all"]["total"]["f1"] |
| N-C527 | 0.964 / 0.965 | F1 | Tier 4 hard, 22q11.2, windows0, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 all, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r22.windows0"]["truth_a10k"]["all"]["total"]["f1"] |
| N-C528 | 0.935 / 0.936 | F1 | Tier 4 hard, 22q11.2, windows0, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 inside SDs, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r22.windows0"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C529 | 0.779 / 0.796 | F1 | Tier 4 hard, 22q11.2, windows0, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: SV F1, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r22.windows0"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C530 | 159 | SVs | Tier 4 hard, 22q11.2, windows0, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: truth SV count (tp_base+fn, rep1) | computed: tp_base+fn; from docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r22.windows0"]["truth_a10k"]["sv"]["total"]["tp_base"] |
| N-C531 | 0.982 / 0.982 | F1 | Tier 4 hard, 22q11.2, windows0, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: HG002 vs GIAB v5.0q F1 hap1 / hap2, vcfbub a10k, rep1 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_hard_n6_p90_rep1.json graphs["r22.windows0"]["truth_a10k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C532 | 0.982 / 0.982 | F1 | Tier 4 hard, 22q11.2, windows0, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: HG002 vs GIAB v5.0q F1 hap1 / hap2, vcfbub 100k, rep1 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_hard_n6_p90_rep1.json graphs["r22.windows0"]["truth_a100k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C533 | 9,302,326 ; 0.015 ; 0.055 | bp ; fraction ; fraction | Tier 4 hard, 22q11.2, windows0, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: node sequence ; GRCh38 path revisit share ; max revisit share over haplotype paths (rep1) | computed: stats.total_bp; path_revisit_share; from docs/results/tier4_runs/tier4_hard_n6_p90_rep1.json graphs["r22.windows0"]["stats"]["total_bp"] |
| N-C534 | 1,677 s ; 1,042 MB / 2,183 s ; 1,015 MB | s ; MB | Tier 4 hard, 22q11.2, windows0, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: CPU all builds ; peak memory of largest job | computed: cost fields rep1, rep2; from docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r22.windows0"]["cost"] |
| N-C535 | 0.694 / 0.704 | F1 | Tier 4 hard, 17q21.31, monolithic, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 all, vcfbub -a 100000 | docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r17.mono"]["truth_a100k"]["all"]["total"]["f1"] |
| N-C536 | 0.694 / 0.704 | F1 | Tier 4 hard, 17q21.31, monolithic, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 all, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r17.mono"]["truth_a10k"]["all"]["total"]["f1"] |
| N-C537 | 0.565 / 0.579 | F1 | Tier 4 hard, 17q21.31, monolithic, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 inside SDs, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r17.mono"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C538 | 0.455 / 0.625 | F1 | Tier 4 hard, 17q21.31, monolithic, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: SV F1, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r17.mono"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C539 | 9 | SVs | Tier 4 hard, 17q21.31, monolithic, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: truth SV count (tp_base+fn, rep1) | computed: tp_base+fn; from docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r17.mono"]["truth_a10k"]["sv"]["total"]["tp_base"] |
| N-C540 | 1,352,994 ; 0.168 ; 0.321 | bp ; fraction ; fraction | Tier 4 hard, 17q21.31, monolithic, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: node sequence ; GRCh38 path revisit share ; max revisit share over haplotype paths (rep1) | computed: stats.total_bp; path_revisit_share; from docs/results/tier4_runs/tier4_hard_n6_p90_rep1.json graphs["r17.mono"]["stats"]["total_bp"] |
| N-C541 | 533 s ; 600 MB / 523 s ; 604 MB | s ; MB | Tier 4 hard, 17q21.31, monolithic, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: CPU all builds ; peak memory of largest job | computed: cost fields rep1, rep2; from docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r17.mono"]["cost"] |
| N-C542 | 0.802 / 0.802 | F1 | Tier 4 hard, 17q21.31, windows0, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 all, vcfbub -a 100000 | docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r17.windows0"]["truth_a100k"]["all"]["total"]["f1"] |
| N-C543 | 0.802 / 0.801 | F1 | Tier 4 hard, 17q21.31, windows0, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 all, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r17.windows0"]["truth_a10k"]["all"]["total"]["f1"] |
| N-C544 | 0.726 / 0.725 | F1 | Tier 4 hard, 17q21.31, windows0, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 inside SDs, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r17.windows0"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C545 | 0.947 / 0.947 | F1 | Tier 4 hard, 17q21.31, windows0, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: SV F1, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r17.windows0"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C546 | 9 | SVs | Tier 4 hard, 17q21.31, windows0, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: truth SV count (tp_base+fn, rep1) | computed: tp_base+fn; from docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r17.windows0"]["truth_a10k"]["sv"]["total"]["tp_base"] |
| N-C547 | 2,081,276 ; 0.077 ; 0.102 | bp ; fraction ; fraction | Tier 4 hard, 17q21.31, windows0, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: node sequence ; GRCh38 path revisit share ; max revisit share over haplotype paths (rep1) | computed: stats.total_bp; path_revisit_share; from docs/results/tier4_runs/tier4_hard_n6_p90_rep1.json graphs["r17.windows0"]["stats"]["total_bp"] |
| N-C548 | 623 s ; 970 MB / 580 s ; 970 MB | s ; MB | Tier 4 hard, 17q21.31, windows0, -p 90, N=6 (HG00673, HG00733, HG002), rep1 / rep2: CPU all builds ; peak memory of largest job | computed: cost fields rep1, rep2; from docs/results/tier4_runs/tier4_hard_n6_p90_rep<1/2>.json graphs["r17.windows0"]["cost"] |
| N-C549 | 0.189 / 0.189 | F1 | Tier 4 hard, 22q11.2, monolithic, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 all, vcfbub -a 100000 | docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r22.mono"]["truth_a100k"]["all"]["total"]["f1"] |
| N-C550 | 0.944 / 0.943 | F1 | Tier 4 hard, 22q11.2, monolithic, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 all, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r22.mono"]["truth_a10k"]["all"]["total"]["f1"] |
| N-C551 | 0.869 / 0.868 | F1 | Tier 4 hard, 22q11.2, monolithic, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 inside SDs, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r22.mono"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C552 | 0.818 / 0.843 | F1 | Tier 4 hard, 22q11.2, monolithic, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: SV F1, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r22.mono"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C553 | 159 | SVs | Tier 4 hard, 22q11.2, monolithic, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: truth SV count (tp_base+fn, rep1) | computed: tp_base+fn; from docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r22.mono"]["truth_a10k"]["sv"]["total"]["tp_base"] |
| N-C554 | 0.982 / 0.982 | F1 | Tier 4 hard, 22q11.2, monolithic, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: HG002 vs GIAB v5.0q F1 hap1 / hap2, vcfbub a10k, rep1 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_hard_n6_p98_rep1.json graphs["r22.mono"]["truth_a10k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C555 | 0.000 / 0.000 | F1 | Tier 4 hard, 22q11.2, monolithic, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: HG002 vs GIAB v5.0q F1 hap1 / hap2, vcfbub 100k, rep1 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_hard_n6_p98_rep1.json graphs["r22.mono"]["truth_a100k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C556 | 9,073,400 ; 0.092 ; 0.097 | bp ; fraction ; fraction | Tier 4 hard, 22q11.2, monolithic, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: node sequence ; GRCh38 path revisit share ; max revisit share over haplotype paths (rep1) | computed: stats.total_bp; path_revisit_share; from docs/results/tier4_runs/tier4_hard_n6_p98_rep1.json graphs["r22.mono"]["stats"]["total_bp"] |
| N-C557 | 2,340 s ; 1,889 MB / 1,392 s ; 1,944 MB | s ; MB | Tier 4 hard, 22q11.2, monolithic, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: CPU all builds ; peak memory of largest job | computed: cost fields rep1, rep2; from docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r22.mono"]["cost"] |
| N-C558 | 0.966 / 0.966 | F1 | Tier 4 hard, 22q11.2, windows0, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 all, vcfbub -a 100000 | docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r22.windows0"]["truth_a100k"]["all"]["total"]["f1"] |
| N-C559 | 0.968 / 0.968 | F1 | Tier 4 hard, 22q11.2, windows0, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 all, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r22.windows0"]["truth_a10k"]["all"]["total"]["f1"] |
| N-C560 | 0.947 / 0.946 | F1 | Tier 4 hard, 22q11.2, windows0, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 inside SDs, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r22.windows0"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C561 | 0.850 / 0.859 | F1 | Tier 4 hard, 22q11.2, windows0, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: SV F1, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r22.windows0"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C562 | 159 | SVs | Tier 4 hard, 22q11.2, windows0, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: truth SV count (tp_base+fn, rep1) | computed: tp_base+fn; from docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r22.windows0"]["truth_a10k"]["sv"]["total"]["tp_base"] |
| N-C563 | 0.982 / 0.982 | F1 | Tier 4 hard, 22q11.2, windows0, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: HG002 vs GIAB v5.0q F1 hap1 / hap2, vcfbub a10k, rep1 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_hard_n6_p98_rep1.json graphs["r22.windows0"]["truth_a10k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C564 | 0.982 / 0.982 | F1 | Tier 4 hard, 22q11.2, windows0, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: HG002 vs GIAB v5.0q F1 hap1 / hap2, vcfbub 100k, rep1 | computed: per_hap.HG002#1/#2.all.f1; from docs/results/tier4_runs/tier4_hard_n6_p98_rep1.json graphs["r22.windows0"]["truth_a100k"]["per_hap"]["HG002#1"]["all"]["f1"] |
| N-C565 | 9,313,242 ; 0.015 ; 0.055 | bp ; fraction ; fraction | Tier 4 hard, 22q11.2, windows0, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: node sequence ; GRCh38 path revisit share ; max revisit share over haplotype paths (rep1) | computed: stats.total_bp; path_revisit_share; from docs/results/tier4_runs/tier4_hard_n6_p98_rep1.json graphs["r22.windows0"]["stats"]["total_bp"] |
| N-C566 | 1,972 s ; 1,003 MB / 1,826 s ; 1,011 MB | s ; MB | Tier 4 hard, 22q11.2, windows0, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: CPU all builds ; peak memory of largest job | computed: cost fields rep1, rep2; from docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r22.windows0"]["cost"] |
| N-C567 | 0.856 / 0.853 | F1 | Tier 4 hard, 17q21.31, monolithic, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 all, vcfbub -a 100000 | docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r17.mono"]["truth_a100k"]["all"]["total"]["f1"] |
| N-C568 | 0.857 / 0.854 | F1 | Tier 4 hard, 17q21.31, monolithic, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 all, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r17.mono"]["truth_a10k"]["all"]["total"]["f1"] |
| N-C569 | 0.789 / 0.785 | F1 | Tier 4 hard, 17q21.31, monolithic, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 inside SDs, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r17.mono"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C570 | 0.714 / 0.800 | F1 | Tier 4 hard, 17q21.31, monolithic, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: SV F1, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r17.mono"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C571 | 9 | SVs | Tier 4 hard, 17q21.31, monolithic, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: truth SV count (tp_base+fn, rep1) | computed: tp_base+fn; from docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r17.mono"]["truth_a10k"]["sv"]["total"]["tp_base"] |
| N-C572 | 1,476,732 ; 0.147 ; 0.278 | bp ; fraction ; fraction | Tier 4 hard, 17q21.31, monolithic, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: node sequence ; GRCh38 path revisit share ; max revisit share over haplotype paths (rep1) | computed: stats.total_bp; path_revisit_share; from docs/results/tier4_runs/tier4_hard_n6_p98_rep1.json graphs["r17.mono"]["stats"]["total_bp"] |
| N-C573 | 444 s ; 592 MB / 445 s ; 599 MB | s ; MB | Tier 4 hard, 17q21.31, monolithic, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: CPU all builds ; peak memory of largest job | computed: cost fields rep1, rep2; from docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r17.mono"]["cost"] |
| N-C574 | 0.939 / 0.938 | F1 | Tier 4 hard, 17q21.31, windows0, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 all, vcfbub -a 100000 | docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r17.windows0"]["truth_a100k"]["all"]["total"]["f1"] |
| N-C575 | 0.939 / 0.938 | F1 | Tier 4 hard, 17q21.31, windows0, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 all, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r17.windows0"]["truth_a10k"]["all"]["total"]["f1"] |
| N-C576 | 0.918 / 0.917 | F1 | Tier 4 hard, 17q21.31, windows0, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: F1 inside SDs, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r17.windows0"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C577 | 1.000 / 1.000 | F1 | Tier 4 hard, 17q21.31, windows0, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: SV F1, vcfbub -a 10000 | docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r17.windows0"]["truth_a10k"]["sv"]["total"]["f1"] |
| N-C578 | 9 | SVs | Tier 4 hard, 17q21.31, windows0, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: truth SV count (tp_base+fn, rep1) | computed: tp_base+fn; from docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r17.windows0"]["truth_a10k"]["sv"]["total"]["tp_base"] |
| N-C579 | 2,265,950 ; 0.075 ; 0.075 | bp ; fraction ; fraction | Tier 4 hard, 17q21.31, windows0, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: node sequence ; GRCh38 path revisit share ; max revisit share over haplotype paths (rep1) | computed: stats.total_bp; path_revisit_share; from docs/results/tier4_runs/tier4_hard_n6_p98_rep1.json graphs["r17.windows0"]["stats"]["total_bp"] |
| N-C580 | 690 s ; 970 MB / 653 s ; 970 MB | s ; MB | Tier 4 hard, 17q21.31, windows0, -p 98, N=6 (HG00673, HG00733, HG002), rep1 / rep2: CPU all builds ; peak memory of largest job | computed: cost fields rep1, rep2; from docs/results/tier4_runs/tier4_hard_n6_p98_rep<1/2>.json graphs["r17.windows0"]["cost"] |
| N-C581 | 0.67 / 1.55 | ratio | Tier 4 hard: chunked/monolithic CPU ratio, min / max over 2 settings x 2 regions x 2 reps (write-up: 0.67 to 1.55) | computed: windows0 cpu_s / mono cpu_s; from docs/results/tier4_runs/tier4_hard_n6_p90/p98_rep1/2.json graphs[<reg>.windows0/mono][cost][cpu_s] |
| N-C582 | 1.04 / 1.96 | GB | Tier 4 hard: max peak memory of chunked builds ; of monolithic 22q11.2 (write-up: 1.04 GB ; 1.9 GB) | computed: max cost.max_peak_rss_mb; from docs/results/tier4_runs/tier4_hard_n6_*.json graphs[...][cost][max_peak_rss_mb] |
| N-C583 | 1.68 | ratio | Tier 4 hard: replicate-to-replicate CPU ratio, largest over graphs (write-up: up to 1.7x) | computed: max(a,b)/min(a,b); from docs/results/tier4_runs/tier4_hard_n6_*_rep1/2.json graphs[...][cost][cpu_s] |
| N-C584 | 0.792 / 0.791 | F1 | Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), 22q11.2, mono, -p 90, N=6, rep1 / rep2 ('-' = not scored) | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r22.mono"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C585 | 0.936 / 0.936 | F1 | Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), 22q11.2, windows0, -p 90, N=6, rep1 / rep2 ('-' = not scored) | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r22.windows0"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C586 | 0.939 / 0.939 | F1 | Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), 22q11.2, sdsplit, -p 90, N=6, rep1 / rep2 ('-' = not scored) | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r22.sdsplit"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C587 | 0.935 / 0.936 | F1 | Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), 22q11.2, ctrl, -p 90, N=6, rep1 / rep2 ('-' = not scored) | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r22.ctrl"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C588 | 0.936 / 0.936 | recall | Tier 5 in-SD recall, 22q11.2, windows0, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r22.windows0"]["truth_a10k"]["all"]["sd"/"other"]["recall"] |
| N-C589 | 0.936 / 0.936 | precision | Tier 5 in-SD precision, 22q11.2, windows0, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r22.windows0"]["truth_a10k"]["all"]["sd"/"other"]["precision"] |
| N-C590 | 0.978 / 0.978 | F1 | Tier 5 outside-SD F1, 22q11.2, windows0, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r22.windows0"]["truth_a10k"]["all"]["other"]["f1"] |
| N-C591 | 7 ; 9,302,440 ; 0.0246 | n ; bp ; fraction | Tier 5 22q11.2 windows0 -p 90 rep1: chunks ; node sequence ; mean per-path revisit share (unweighted) | computed: chunks; stats.total_bp; mean(path_revisit_share); from docs/results/tier4_runs/tier4_cuts_n6_p90_rep1.json graphs["r22.windows0"]["stats"]["total_bp"] |
| N-C592 | 0.935 / 0.936 | recall | Tier 5 in-SD recall, 22q11.2, sdsplit, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r22.sdsplit"]["truth_a10k"]["all"]["sd"/"other"]["recall"] |
| N-C593 | 0.942 / 0.942 | precision | Tier 5 in-SD precision, 22q11.2, sdsplit, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r22.sdsplit"]["truth_a10k"]["all"]["sd"/"other"]["precision"] |
| N-C594 | 0.978 / 0.978 | F1 | Tier 5 outside-SD F1, 22q11.2, sdsplit, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r22.sdsplit"]["truth_a10k"]["all"]["other"]["f1"] |
| N-C595 | 9 ; 9,322,200 ; 0.0238 | n ; bp ; fraction | Tier 5 22q11.2 sdsplit -p 90 rep1: chunks ; node sequence ; mean per-path revisit share (unweighted) | computed: chunks; stats.total_bp; mean(path_revisit_share); from docs/results/tier4_runs/tier4_cuts_n6_p90_rep1.json graphs["r22.sdsplit"]["stats"]["total_bp"] |
| N-C596 | 0.935 / 0.936 | recall | Tier 5 in-SD recall, 22q11.2, ctrl, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r22.ctrl"]["truth_a10k"]["all"]["sd"/"other"]["recall"] |
| N-C597 | 0.935 / 0.936 | precision | Tier 5 in-SD precision, 22q11.2, ctrl, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r22.ctrl"]["truth_a10k"]["all"]["sd"/"other"]["precision"] |
| N-C598 | 0.978 / 0.977 | F1 | Tier 5 outside-SD F1, 22q11.2, ctrl, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r22.ctrl"]["truth_a10k"]["all"]["other"]["f1"] |
| N-C599 | 9 ; 9,301,002 ; 0.0247 | n ; bp ; fraction | Tier 5 22q11.2 ctrl -p 90 rep1: chunks ; node sequence ; mean per-path revisit share (unweighted) | computed: chunks; stats.total_bp; mean(path_revisit_share); from docs/results/tier4_runs/tier4_cuts_n6_p90_rep1.json graphs["r22.ctrl"]["stats"]["total_bp"] |
| N-C600 | 0.0036 / 0.0032 | F1 diff | Tier 5 in-SD F1, sdsplit minus ctrl, 22q11.2, -p 90, rep1 / rep2 (write-up: 0.003-0.004 at p90; 0.0005 at p98 rep1) | computed: sdsplit f1 - ctrl f1; from docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r22.sdsplit"/"r22.ctrl"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C601 | 19.8 / 18.8 | kb | Tier 5 node sequence, sdsplit minus windows0, 22q11.2, -p 90, rep1 / rep2 (17q21.31 write-up: 110-114 kb) | computed: (sdsplit total_bp - windows0 total_bp)/1000; from docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r22.sdsplit"/"r22.windows0"]["stats"]["total_bp"] |
| N-C602 | 1.44 / 3.45 | kb | Tier 5 node sequence, /ctrl minus windows0/, 22q11.2, -p 90, rep1 / rep2 (write-up: under 0.3 kb for 17q21.31) | computed: abs(ctrl total_bp - windows0 total_bp)/1000; from docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r22.ctrl"/"r22.windows0"]["stats"]["total_bp"] |
| N-C603 | 0.869 / 0.869 | F1 | Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), 22q11.2, mono, -p 98, N=6, rep1 / rep2 ('-' = not scored) | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r22.mono"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C604 | 0.945 / 0.947 | F1 | Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), 22q11.2, windows0, -p 98, N=6, rep1 / rep2 ('-' = not scored) | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r22.windows0"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C605 | 0.947 / 0.948 | F1 | Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), 22q11.2, sdsplit, -p 98, N=6, rep1 / rep2 ('-' = not scored) | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r22.sdsplit"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C606 | 0.946 / - | F1 | Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), 22q11.2, ctrl, -p 98, N=6, rep1 / rep2 ('-' = not scored) | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r22.ctrl"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C607 | 0.935 / 0.935 | recall | Tier 5 in-SD recall, 22q11.2, windows0, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r22.windows0"]["truth_a10k"]["all"]["sd"/"other"]["recall"] |
| N-C608 | 0.954 / 0.958 | precision | Tier 5 in-SD precision, 22q11.2, windows0, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r22.windows0"]["truth_a10k"]["all"]["sd"/"other"]["precision"] |
| N-C609 | 0.978 / 0.978 | F1 | Tier 5 outside-SD F1, 22q11.2, windows0, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r22.windows0"]["truth_a10k"]["all"]["other"]["f1"] |
| N-C610 | 7 ; 9,314,755 ; 0.0239 | n ; bp ; fraction | Tier 5 22q11.2 windows0 -p 98 rep1: chunks ; node sequence ; mean per-path revisit share (unweighted) | computed: chunks; stats.total_bp; mean(path_revisit_share); from docs/results/tier4_runs/tier4_cuts_n6_p98_rep1.json graphs["r22.windows0"]["stats"]["total_bp"] |
| N-C611 | 0.934 / 0.934 | recall | Tier 5 in-SD recall, 22q11.2, sdsplit, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r22.sdsplit"]["truth_a10k"]["all"]["sd"/"other"]["recall"] |
| N-C612 | 0.959 / 0.962 | precision | Tier 5 in-SD precision, 22q11.2, sdsplit, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r22.sdsplit"]["truth_a10k"]["all"]["sd"/"other"]["precision"] |
| N-C613 | 0.978 / 0.978 | F1 | Tier 5 outside-SD F1, 22q11.2, sdsplit, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r22.sdsplit"]["truth_a10k"]["all"]["other"]["f1"] |
| N-C614 | 9 ; 9,339,051 ; 0.0226 | n ; bp ; fraction | Tier 5 22q11.2 sdsplit -p 98 rep1: chunks ; node sequence ; mean per-path revisit share (unweighted) | computed: chunks; stats.total_bp; mean(path_revisit_share); from docs/results/tier4_runs/tier4_cuts_n6_p98_rep1.json graphs["r22.sdsplit"]["stats"]["total_bp"] |
| N-C615 | 0.935 / - | recall | Tier 5 in-SD recall, 22q11.2, ctrl, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r22.ctrl"]["truth_a10k"]["all"]["sd"/"other"]["recall"] |
| N-C616 | 0.957 / - | precision | Tier 5 in-SD precision, 22q11.2, ctrl, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r22.ctrl"]["truth_a10k"]["all"]["sd"/"other"]["precision"] |
| N-C617 | 0.978 / - | F1 | Tier 5 outside-SD F1, 22q11.2, ctrl, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r22.ctrl"]["truth_a10k"]["all"]["other"]["f1"] |
| N-C618 | 9 ; 9,313,621 ; 0.0241 | n ; bp ; fraction | Tier 5 22q11.2 ctrl -p 98 rep1: chunks ; node sequence ; mean per-path revisit share (unweighted) | computed: chunks; stats.total_bp; mean(path_revisit_share); from docs/results/tier4_runs/tier4_cuts_n6_p98_rep1.json graphs["r22.ctrl"]["stats"]["total_bp"] |
| N-C619 | 0.0005 / - | F1 diff | Tier 5 in-SD F1, sdsplit minus ctrl, 22q11.2, -p 98, rep1 / rep2 (write-up: 0.003-0.004 at p90; 0.0005 at p98 rep1) | computed: sdsplit f1 - ctrl f1; from docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r22.sdsplit"/"r22.ctrl"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C620 | 24.3 / 23.4 | kb | Tier 5 node sequence, sdsplit minus windows0, 22q11.2, -p 98, rep1 / rep2 (17q21.31 write-up: 110-114 kb) | computed: (sdsplit total_bp - windows0 total_bp)/1000; from docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r22.sdsplit"/"r22.windows0"]["stats"]["total_bp"] |
| N-C621 | 1.13 / - | kb | Tier 5 node sequence, /ctrl minus windows0/, 22q11.2, -p 98, rep1 / rep2 (write-up: under 0.3 kb for 17q21.31) | computed: abs(ctrl total_bp - windows0 total_bp)/1000; from docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r22.ctrl"/"r22.windows0"]["stats"]["total_bp"] |
| N-C622 | 0.577 / 0.575 | F1 | Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), 17q21.31, mono, -p 90, N=6, rep1 / rep2 ('-' = not scored) | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r17.mono"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C623 | 0.727 / 0.727 | F1 | Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), 17q21.31, windows0, -p 90, N=6, rep1 / rep2 ('-' = not scored) | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r17.windows0"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C624 | 0.644 / 0.642 | F1 | Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), 17q21.31, sdsplit, -p 90, N=6, rep1 / rep2 ('-' = not scored) | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r17.sdsplit"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C625 | 0.725 / 0.726 | F1 | Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), 17q21.31, ctrl, -p 90, N=6, rep1 / rep2 ('-' = not scored) | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r17.ctrl"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C626 | 0.870 / 0.870 | recall | Tier 5 in-SD recall, 17q21.31, windows0, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r17.windows0"]["truth_a10k"]["all"]["sd"/"other"]["recall"] |
| N-C627 | 0.624 / 0.624 | precision | Tier 5 in-SD precision, 17q21.31, windows0, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r17.windows0"]["truth_a10k"]["all"]["sd"/"other"]["precision"] |
| N-C628 | 0.965 / 0.965 | F1 | Tier 5 outside-SD F1, 17q21.31, windows0, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r17.windows0"]["truth_a10k"]["all"]["other"]["f1"] |
| N-C629 | 3 ; 2,081,114 ; 0.0565 | n ; bp ; fraction | Tier 5 17q21.31 windows0 -p 90 rep1: chunks ; node sequence ; mean per-path revisit share (unweighted) | computed: chunks; stats.total_bp; mean(path_revisit_share); from docs/results/tier4_runs/tier4_cuts_n6_p90_rep1.json graphs["r17.windows0"]["stats"]["total_bp"] |
| N-C630 | 0.756 / 0.754 | recall | Tier 5 in-SD recall, 17q21.31, sdsplit, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r17.sdsplit"]["truth_a10k"]["all"]["sd"/"other"]["recall"] |
| N-C631 | 0.560 / 0.560 | precision | Tier 5 in-SD precision, 17q21.31, sdsplit, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r17.sdsplit"]["truth_a10k"]["all"]["sd"/"other"]["precision"] |
| N-C632 | 0.965 / 0.965 | F1 | Tier 5 outside-SD F1, 17q21.31, sdsplit, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r17.sdsplit"]["truth_a10k"]["all"]["other"]["f1"] |
| N-C633 | 4 ; 2,191,887 ; 0.0136 | n ; bp ; fraction | Tier 5 17q21.31 sdsplit -p 90 rep1: chunks ; node sequence ; mean per-path revisit share (unweighted) | computed: chunks; stats.total_bp; mean(path_revisit_share); from docs/results/tier4_runs/tier4_cuts_n6_p90_rep1.json graphs["r17.sdsplit"]["stats"]["total_bp"] |
| N-C634 | 0.867 / 0.870 | recall | Tier 5 in-SD recall, 17q21.31, ctrl, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r17.ctrl"]["truth_a10k"]["all"]["sd"/"other"]["recall"] |
| N-C635 | 0.623 / 0.623 | precision | Tier 5 in-SD precision, 17q21.31, ctrl, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r17.ctrl"]["truth_a10k"]["all"]["sd"/"other"]["precision"] |
| N-C636 | 0.965 / 0.965 | F1 | Tier 5 outside-SD F1, 17q21.31, ctrl, -p 90, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r17.ctrl"]["truth_a10k"]["all"]["other"]["f1"] |
| N-C637 | 4 ; 2,081,254 ; 0.0565 | n ; bp ; fraction | Tier 5 17q21.31 ctrl -p 90 rep1: chunks ; node sequence ; mean per-path revisit share (unweighted) | computed: chunks; stats.total_bp; mean(path_revisit_share); from docs/results/tier4_runs/tier4_cuts_n6_p90_rep1.json graphs["r17.ctrl"]["stats"]["total_bp"] |
| N-C638 | -0.0812 / -0.0839 | F1 diff | Tier 5 in-SD F1, sdsplit minus ctrl, 17q21.31, -p 90, rep1 / rep2 (write-up: 0.003-0.004 at p90; 0.0005 at p98 rep1) | computed: sdsplit f1 - ctrl f1; from docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r17.sdsplit"/"r17.ctrl"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C639 | 110.8 / 110.2 | kb | Tier 5 node sequence, sdsplit minus windows0, 17q21.31, -p 90, rep1 / rep2 (17q21.31 write-up: 110-114 kb) | computed: (sdsplit total_bp - windows0 total_bp)/1000; from docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r17.sdsplit"/"r17.windows0"]["stats"]["total_bp"] |
| N-C640 | 0.14 / 0.23 | kb | Tier 5 node sequence, /ctrl minus windows0/, 17q21.31, -p 90, rep1 / rep2 (write-up: under 0.3 kb for 17q21.31) | computed: abs(ctrl total_bp - windows0 total_bp)/1000; from docs/results/tier4_runs/tier4_cuts_n6_p90_rep<1/2>.json graphs["r17.ctrl"/"r17.windows0"]["stats"]["total_bp"] |
| N-C641 | 0.790 / 0.789 | F1 | Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), 17q21.31, mono, -p 98, N=6, rep1 / rep2 ('-' = not scored) | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r17.mono"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C642 | 0.917 / 0.918 | F1 | Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), 17q21.31, windows0, -p 98, N=6, rep1 / rep2 ('-' = not scored) | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r17.windows0"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C643 | 0.691 / 0.690 | F1 | Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), 17q21.31, sdsplit, -p 98, N=6, rep1 / rep2 ('-' = not scored) | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r17.sdsplit"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C644 | 0.918 / 0.917 | F1 | Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), 17q21.31, ctrl, -p 98, N=6, rep1 / rep2 ('-' = not scored) | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r17.ctrl"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C645 | 0.876 / 0.876 | recall | Tier 5 in-SD recall, 17q21.31, windows0, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r17.windows0"]["truth_a10k"]["all"]["sd"/"other"]["recall"] |
| N-C646 | 0.963 / 0.963 | precision | Tier 5 in-SD precision, 17q21.31, windows0, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r17.windows0"]["truth_a10k"]["all"]["sd"/"other"]["precision"] |
| N-C647 | 0.965 / 0.965 | F1 | Tier 5 outside-SD F1, 17q21.31, windows0, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r17.windows0"]["truth_a10k"]["all"]["other"]["f1"] |
| N-C648 | 3 ; 2,265,838 ; 0.0287 | n ; bp ; fraction | Tier 5 17q21.31 windows0 -p 98 rep1: chunks ; node sequence ; mean per-path revisit share (unweighted) | computed: chunks; stats.total_bp; mean(path_revisit_share); from docs/results/tier4_runs/tier4_cuts_n6_p98_rep1.json graphs["r17.windows0"]["stats"]["total_bp"] |
| N-C649 | 0.541 / 0.540 | recall | Tier 5 in-SD recall, 17q21.31, sdsplit, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r17.sdsplit"]["truth_a10k"]["all"]["sd"/"other"]["recall"] |
| N-C650 | 0.957 / 0.956 | precision | Tier 5 in-SD precision, 17q21.31, sdsplit, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r17.sdsplit"]["truth_a10k"]["all"]["sd"/"other"]["precision"] |
| N-C651 | 0.965 / 0.965 | F1 | Tier 5 outside-SD F1, 17q21.31, sdsplit, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r17.sdsplit"]["truth_a10k"]["all"]["other"]["f1"] |
| N-C652 | 4 ; 2,379,647 ; 0.0015 | n ; bp ; fraction | Tier 5 17q21.31 sdsplit -p 98 rep1: chunks ; node sequence ; mean per-path revisit share (unweighted) | computed: chunks; stats.total_bp; mean(path_revisit_share); from docs/results/tier4_runs/tier4_cuts_n6_p98_rep1.json graphs["r17.sdsplit"]["stats"]["total_bp"] |
| N-C653 | 0.877 / 0.876 | recall | Tier 5 in-SD recall, 17q21.31, ctrl, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r17.ctrl"]["truth_a10k"]["all"]["sd"/"other"]["recall"] |
| N-C654 | 0.964 / 0.963 | precision | Tier 5 in-SD precision, 17q21.31, ctrl, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r17.ctrl"]["truth_a10k"]["all"]["sd"/"other"]["precision"] |
| N-C655 | 0.965 / 0.965 | F1 | Tier 5 outside-SD F1, 17q21.31, ctrl, -p 98, rep1 / rep2 | docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r17.ctrl"]["truth_a10k"]["all"]["other"]["f1"] |
| N-C656 | 4 ; 2,265,917 ; 0.0287 | n ; bp ; fraction | Tier 5 17q21.31 ctrl -p 98 rep1: chunks ; node sequence ; mean per-path revisit share (unweighted) | computed: chunks; stats.total_bp; mean(path_revisit_share); from docs/results/tier4_runs/tier4_cuts_n6_p98_rep1.json graphs["r17.ctrl"]["stats"]["total_bp"] |
| N-C657 | -0.2273 / -0.2275 | F1 diff | Tier 5 in-SD F1, sdsplit minus ctrl, 17q21.31, -p 98, rep1 / rep2 (write-up: 0.003-0.004 at p90; 0.0005 at p98 rep1) | computed: sdsplit f1 - ctrl f1; from docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r17.sdsplit"/"r17.ctrl"]["truth_a10k"]["all"]["sd"]["f1"] |
| N-C658 | 113.8 / 113.6 | kb | Tier 5 node sequence, sdsplit minus windows0, 17q21.31, -p 98, rep1 / rep2 (17q21.31 write-up: 110-114 kb) | computed: (sdsplit total_bp - windows0 total_bp)/1000; from docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r17.sdsplit"/"r17.windows0"]["stats"]["total_bp"] |
| N-C659 | 0.08 / 0.04 | kb | Tier 5 node sequence, /ctrl minus windows0/, 17q21.31, -p 98, rep1 / rep2 (write-up: under 0.3 kb for 17q21.31) | computed: abs(ctrl total_bp - windows0 total_bp)/1000; from docs/results/tier4_runs/tier4_cuts_n6_p98_rep<1/2>.json graphs["r17.ctrl"/"r17.windows0"]["stats"]["total_bp"] |
| N-C660 | True | bool | Tier 5 seams passed / haplotype paths identical in every chunked graph (all 4 files, all chunked graphs with data) | computed: all(boundaries_pass==boundaries and haplotypes_identical==haplotypes); from docs/results/tier4_runs/tier4_cuts_n6_*.json graphs[*][boundaries_pass] |
| N-C661 | {'p98 rep2 r22.ctrl': ['chunk_0009']} | list | Tier 5 graphs with missing chunks (not scored) | computed: graphs with non-empty missing; from docs/results/tier4_runs/tier4_cuts_n6_*.json graphs[*][missing] |

Total N-ids: 661

## Write-up / manuscript number vs file value

| status | document | quantity | as written | from file |
|---|---|---|---|---|
| OK | RECOMBINATION_CHUNKS | extra nodes windows | 14 | 14.00 |
| OK | RECOMBINATION_CHUNKS | extra nodes hotspots300 | 5 | 5.00 |
| OK | RECOMBINATION_CHUNKS | extra bp windows | 4723 | 4723.00 |
| OK | RECOMBINATION_CHUNKS | extra bp hotspots300 | 14 | 14.00 |
| OK | RECOMBINATION_CHUNKS | 10-chunk / 3-chunk compute | 2.6 | 2.596 |
| OK | RECOMBINATION_CHUNKS | 10-chunk / mono compute | 5.0 | 5.034 |
| OK | RECOMBINATION_CHUNKS | mono F1 windows | 0.9975 | 0.997500 |
| OK | TIER1 | node spread | 9 | 9.00 |
| OK | TIER1 | bp spread | 47 | 47.00 |
| MISMATCH | TIER2 | 22q11.2 -B 10M graph, Mb (text says 12.3) | 12.3 | 12.455 |
| MISMATCH | TIER2 | 22q11.2 numeric -B graph, Mb (text says 4.3) | 4.3 | 4.367 |
| OK | TIER2 | N=40 3-chunk CPU ratio min (write-up 0.98) | 0.98 | 0.9812 |
| OK | TIER2 | N=40 3-chunk CPU ratio max (write-up 1.04) | 1.04 | 1.0436 |
| OK | TIER3 | max replicate F1 diff, 0.015 or less | 0.015 | 0.01500 |
| OK | TIER3 Table 15 | r17 monolithic revisit share | 0.105 | 0.10455 |
| OK | TIER3 Table 15 | r17 windows0 revisit share | 0.044 | 0.04377 |
| OK | TIER3 Table 15 | r17 sdgroup revisit share | 0.138 | 0.13832 |
| OK | TIER3 Table 15 | r22 monolithic revisit share | 0.090 | 0.08960 |
| OK | TIER3 Table 15 | r22 windows0 revisit share | 0.024 | 0.02367 |
| OK | TIER3 Table 15 | r22 sdgroup revisit share | 0.115 | 0.11494 |
| OK | TIER3 E5 / manuscript Table 17 | r17 p98 monolithic revisit share | 0.064 | 0.06360 |
| OK | TIER3 E5 / manuscript Table 17 | r17 p98 windows0 revisit share | 0.026 | 0.02608 |
| OK | TIER3 E5 / manuscript Table 17 | r22 p98 monolithic revisit share | 0.077 | 0.07701 |
| OK | TIER3 E5 / manuscript Table 17 | r22 p98 windows0 revisit share | 0.023 | 0.02322 |
| OK | TIER3 E4 | CPU ratio 25 x 400 kb | 1.51 | 1.5135 |
| OK | TIER3 E4 | CPU ratio 10 x 1 Mb | 1.22 | 1.2241 |
| OK | TIER3 E4 | CPU ratio 4 x 2.5 Mb | 1.06 | 1.0619 |
| OK | TIER4 | CPU growth 6->20 | 2.9 | 2.891 |
| OK | TIER4 | CPU growth 20->40 | 3.0 | 3.021 |
| OK | TIER4 | hard CPU ratio min | 0.67 | 0.6741 |
| OK | TIER4 | hard CPU ratio max | 1.55 | 1.5548 |
| OK | TIER3 E1 | 22q11.2 windows0 F1 | 0.962 | 0.96200 |
| OK | TIER3 E1 | 22q11.2 monolithic F1 | 0.880 | 0.88020 |
| OK | TIER3 E5 | 22q11.2 mono a10k F1 | 0.903 | 0.90310 |
| OK | TIER3 E5 | 22q11.2 mono in-SD recall a10k | 0.821 | 0.82050 |
| OK | TIER3 E5 | p98 17q21.31 monolithic a100k F1 | 0.468 | 0.46780 |
| OK | TIER3 E5 | p98 22q11.2 monolithic a100k F1 | 0.239 | 0.23950 |
| OK | TIER3 E5 | p98 17q21.31 windows0 F1 | 0.941 | 0.94130 |
| OK | TIER3 E5 | p98 22q11.2 windows0 a10k F1 | 0.965 | 0.96460 |
| OK | TIER3 E4 | 10 Mb mono CPU growth | 6.2 | 6.195 |
| OK | TIER4 | arm N6 mono CPU-h | 2.75 | 2.7478 |
| OK | TIER4 | arm N6 mono per Mb per hap | 53.2 | 53.183 |
| OK | TIER4 | arm N6 hotspots CPU ratio | 1.05 | 1.0464 |
| OK | TIER4 | arm N6 windows CPU ratio | 1.08 | 1.0785 |
| OK | TIER4 | arm N40 hotspots per Mb per hap | 72.9 | 72.894 |
| OK | TIER4 | arm N6 mono peak GB | 12.1 | 12.053 |
| OK | TIER4 | arm N6 mono longest build min | 48.8 | 48.763 |
| OK | TIER4 | arm N6 F1 all (mono) | 0.976 | 0.97620 |
| OK | TIER4 | arm N6 HG002 hap1 (mono) | 0.980 | 0.98000 |
| OK | TIER4 | arm N40 F1 all | 0.969 | 0.96890 |
| OK | TIER4 | arm N20 F1 SV | 0.844 | 0.84410 |
| OK | TIER4 | arm N40 F1 SV | 0.813 | 0.81340 |
| OK | TIER4 | hard r22 p90 windows0 F1 a10k rep1 | 0.964 | 0.96420 |
| OK | TIER4 | hard r22 p98 mono F1 a100k rep1 | 0.189 | 0.18860 |
| OK | TIER4 | hard r17 p98 windows0 in-SD F1 a10k rep1 | 0.919 | 0.91850 |
| OK | TIER5 | 17q21.31 p98 sdsplit in-SD recall rep1 vs windows0 0.876 | 0.541 | 0.54080 |
| OK | TIER5 | 17q21.31 p98 windows0 in-SD recall | 0.876 | 0.87600 |
| OK | TIER5 | 17q21.31 p98 sdsplit in-SD F1 rep1 | 0.691 | 0.69120 |
| OK | TIER3 Table E1 / manuscript Table 14 | r21 monolithic all.total.precision rep1 | 0.977 | 0.97670 |
| OK | TIER3 Table E1 / manuscript Table 14 | r21 monolithic all.total.recall rep1 | 0.985 | 0.98460 |
| OK | TIER3 Table E1 / manuscript Table 14 | r21 monolithic all.total.f1 rep1 | 0.981 | 0.98060 |
| OK | TIER3 Table E1 / manuscript Table 14 | r21 monolithic all.other.f1 rep1 | 0.981 | 0.98060 |
| OK | TIER3 Table E1 / manuscript Table 14 | r21 monolithic sv.total.f1 rep1 | 0.943 | 0.94340 |
| OK | TIER3 Table E1 / manuscript Table 14 | r17 monolithic all.total.precision rep1 | 0.632 | 0.63170 |
| OK | TIER3 Table E1 / manuscript Table 14 | r17 monolithic all.total.recall rep1 | 0.903 | 0.90290 |
| OK | TIER3 Table E1 / manuscript Table 14 | r17 monolithic all.total.f1 rep1 | 0.743 | 0.74330 |
| OK | TIER3 Table E1 / manuscript Table 14 | r17 monolithic all.sd.f1 rep1 | 0.627 | 0.62740 |
| OK | TIER3 Table E1 / manuscript Table 14 | r17 monolithic all.other.f1 rep1 | 0.973 | 0.97250 |
| OK | TIER3 Table E1 / manuscript Table 14 | r17 monolithic sv.total.f1 rep1 | 0.900 | 0.90000 |
| OK | TIER3 Table E1 / manuscript Table 14 | r17 windows0 all.total.precision rep1 | 0.726 | 0.72560 |
| OK | TIER3 Table E1 / manuscript Table 14 | r17 windows0 all.total.recall rep1 | 0.902 | 0.90200 |
| OK | TIER3 Table E1 / manuscript Table 14 | r17 windows0 all.total.f1 rep1 | 0.804 | 0.80420 |
| OK | TIER3 Table E1 / manuscript Table 14 | r17 windows0 all.sd.f1 rep1 | 0.720 | 0.72020 |
| OK | TIER3 Table E1 / manuscript Table 14 | r17 windows0 all.other.f1 rep1 | 0.973 | 0.97320 |
| OK | TIER3 Table E1 / manuscript Table 14 | r17 windows0 sv.total.f1 rep1 | 0.720 | 0.72000 |
| OK | TIER3 Table E1 / manuscript Table 14 | r22 monolithic all.total.precision rep1 | 0.909 | 0.90920 |
| OK | TIER3 Table E1 / manuscript Table 14 | r22 monolithic all.total.recall rep1 | 0.853 | 0.85310 |
| OK | TIER3 Table E1 / manuscript Table 14 | r22 monolithic all.total.f1 rep1 | 0.880 | 0.88020 |
| OK | TIER3 Table E1 / manuscript Table 14 | r22 monolithic all.sd.f1 rep1 | 0.719 | 0.71910 |
| OK | TIER3 Table E1 / manuscript Table 14 | r22 monolithic all.other.f1 rep1 | 0.973 | 0.97260 |
| OK | TIER3 Table E1 / manuscript Table 14 | r22 monolithic sv.total.f1 rep1 | 0.761 | 0.76090 |
| OK | TIER3 Table E1 / manuscript Table 14 | r22 windows0 all.total.precision rep1 | 0.964 | 0.96410 |
| OK | TIER3 Table E1 / manuscript Table 14 | r22 windows0 all.total.recall rep1 | 0.960 | 0.95990 |
| OK | TIER3 Table E1 / manuscript Table 14 | r22 windows0 all.total.f1 rep1 | 0.962 | 0.96200 |
| OK | TIER3 Table E1 / manuscript Table 14 | r22 windows0 all.sd.f1 rep1 | 0.937 | 0.93680 |
| OK | TIER3 Table E1 / manuscript Table 14 | r22 windows0 all.other.f1 rep1 | 0.978 | 0.97750 |
| OK | TIER3 Table E1 / manuscript Table 14 | r22 windows0 sv.total.f1 rep1 | 0.818 | 0.81780 |
| OK | TIER3 replicate table / manuscript Table 14b | r17 monolithic all.total.f1 rep2 | 0.749 | 0.74940 |
| OK | TIER3 replicate table / manuscript Table 14b | r17 monolithic all.sd.f1 rep2 | 0.637 | 0.63680 |
| OK | TIER3 replicate table / manuscript Table 14b | r17 monolithic sv.total.f1 rep2 | 0.900 | 0.90000 |
| OK | TIER3 replicate table / manuscript Table 14b | r17 windows0 all.total.f1 rep2 | 0.802 | 0.80190 |
| OK | TIER3 replicate table / manuscript Table 14b | r17 windows0 all.sd.f1 rep2 | 0.717 | 0.71710 |
| OK | TIER3 replicate table / manuscript Table 14b | r17 windows0 sv.total.f1 rep2 | 0.720 | 0.72000 |
| OK | TIER3 replicate table / manuscript Table 14b | r17 sdgroup all.total.f1 rep2 | 0.750 | 0.74960 |
| OK | TIER3 replicate table / manuscript Table 14b | r17 sdgroup all.sd.f1 rep2 | 0.636 | 0.63600 |
| OK | TIER3 replicate table / manuscript Table 14b | r17 sdgroup sv.total.f1 rep2 | 0.706 | 0.70590 |
| OK | TIER3 replicate table / manuscript Table 14b | r22 monolithic all.total.f1 rep2 | 0.880 | 0.87960 |
| OK | TIER3 replicate table / manuscript Table 14b | r22 monolithic all.sd.f1 rep2 | 0.713 | 0.71340 |
| OK | TIER3 replicate table / manuscript Table 14b | r22 monolithic sv.total.f1 rep2 | 0.755 | 0.75470 |
| OK | TIER3 replicate table / manuscript Table 14b | r22 windows0 all.total.f1 rep2 | 0.962 | 0.96190 |
| OK | TIER3 replicate table / manuscript Table 14b | r22 windows0 all.sd.f1 rep2 | 0.936 | 0.93640 |
| OK | TIER3 replicate table / manuscript Table 14b | r22 windows0 sv.total.f1 rep2 | 0.814 | 0.81420 |
| OK | TIER3 replicate table / manuscript Table 14b | r22 sdgroup all.total.f1 rep2 | 0.889 | 0.88940 |
| OK | TIER3 replicate table / manuscript Table 14b | r22 sdgroup all.sd.f1 rep2 | 0.760 | 0.76000 |
| OK | TIER3 replicate table / manuscript Table 14b | r22 sdgroup sv.total.f1 rep2 | 0.774 | 0.77420 |
| OK | TIER3 E5 / manuscript Table 17 | r17 monolithic p90 truth all.total.f1 | 0.743 | 0.74330 |
| OK | TIER3 E5 / manuscript Table 17 | r17 monolithic p90 truth_a10k all.total.f1 | 0.743 | 0.74340 |
| OK | TIER3 E5 / manuscript Table 17 | r17 monolithic p90 truth all.sd.f1 | 0.627 | 0.62740 |
| OK | TIER3 E5 / manuscript Table 17 | r17 monolithic p90 truth_a10k all.sd.f1 | 0.628 | 0.62760 |
| OK | TIER3 E5 / manuscript Table 17 | r17 monolithic p90 truth sv.total.f1 | 0.90 | 0.9000 |
| OK | TIER3 E5 / manuscript Table 17 | r17 monolithic p90 truth_a10k sv.total.f1 | 0.90 | 0.9000 |
| OK | TIER3 E5 / manuscript Table 17 | r17 windows0 p90 truth all.total.f1 | 0.804 | 0.80420 |
| OK | TIER3 E5 / manuscript Table 17 | r17 windows0 p90 truth_a10k all.total.f1 | 0.804 | 0.80420 |
| OK | TIER3 E5 / manuscript Table 17 | r17 windows0 p90 truth all.sd.f1 | 0.720 | 0.72020 |
| OK | TIER3 E5 / manuscript Table 17 | r17 windows0 p90 truth_a10k all.sd.f1 | 0.720 | 0.72020 |
| OK | TIER3 E5 / manuscript Table 17 | r17 windows0 p90 truth sv.total.f1 | 0.72 | 0.7200 |
| OK | TIER3 E5 / manuscript Table 17 | r17 windows0 p90 truth_a10k sv.total.f1 | 0.72 | 0.7200 |
| OK | TIER3 E5 / manuscript Table 17 | r17 sdgroup p90 truth all.total.f1 | 0.750 | 0.75010 |
| OK | TIER3 E5 / manuscript Table 17 | r17 sdgroup p90 truth_a10k all.total.f1 | 0.750 | 0.75020 |
| OK | TIER3 E5 / manuscript Table 17 | r17 sdgroup p90 truth all.sd.f1 | 0.637 | 0.63670 |
| OK | TIER3 E5 / manuscript Table 17 | r17 sdgroup p90 truth_a10k all.sd.f1 | 0.637 | 0.63700 |
| OK | TIER3 E5 / manuscript Table 17 | r17 sdgroup p90 truth sv.total.f1 | 0.71 | 0.7059 |
| OK | TIER3 E5 / manuscript Table 17 | r17 sdgroup p90 truth_a10k sv.total.f1 | 0.71 | 0.7059 |
| OK | TIER3 E5 / manuscript Table 17 | r17 monolithic p98 truth all.total.f1 | 0.468 | 0.46780 |
| OK | TIER3 E5 / manuscript Table 17 | r17 monolithic p98 truth_a10k all.total.f1 | 0.862 | 0.86230 |
| OK | TIER3 E5 / manuscript Table 17 | r17 monolithic p98 truth all.sd.f1 | 0.664 | 0.66360 |
| OK | TIER3 E5 / manuscript Table 17 | r17 monolithic p98 truth_a10k all.sd.f1 | 0.794 | 0.79450 |
| OK | TIER3 E5 / manuscript Table 17 | r17 monolithic p98 truth sv.total.f1 | 0.36 | 0.3636 |
| OK | TIER3 E5 / manuscript Table 17 | r17 monolithic p98 truth_a10k sv.total.f1 | 1.00 | 1.0000 |
| OK | TIER3 E5 / manuscript Table 17 | r17 windows0 p98 truth all.total.f1 | 0.941 | 0.94130 |
| OK | TIER3 E5 / manuscript Table 17 | r17 windows0 p98 truth_a10k all.total.f1 | 0.941 | 0.94130 |
| OK | TIER3 E5 / manuscript Table 17 | r17 windows0 p98 truth all.sd.f1 | 0.917 | 0.91710 |
| OK | TIER3 E5 / manuscript Table 17 | r17 windows0 p98 truth_a10k all.sd.f1 | 0.917 | 0.91710 |
| OK | TIER3 E5 / manuscript Table 17 | r17 windows0 p98 truth sv.total.f1 | 1.00 | 1.0000 |
| OK | TIER3 E5 / manuscript Table 17 | r17 windows0 p98 truth_a10k sv.total.f1 | 1.00 | 1.0000 |
| OK | TIER3 E5 / manuscript Table 17 | r22 monolithic p90 truth all.total.f1 | 0.880 | 0.88020 |
| OK | TIER3 E5 / manuscript Table 17 | r22 monolithic p90 truth_a10k all.total.f1 | 0.903 | 0.90310 |
| OK | TIER3 E5 / manuscript Table 17 | r22 monolithic p90 truth all.sd.f1 | 0.719 | 0.71910 |
| OK | TIER3 E5 / manuscript Table 17 | r22 monolithic p90 truth_a10k all.sd.f1 | 0.796 | 0.79650 |
| OK | TIER3 E5 / manuscript Table 17 | r22 monolithic p90 truth sv.total.f1 | 0.76 | 0.7609 |
| OK | TIER3 E5 / manuscript Table 17 | r22 monolithic p90 truth_a10k sv.total.f1 | 0.79 | 0.7892 |
| OK | TIER3 E5 / manuscript Table 17 | r22 windows0 p90 truth all.total.f1 | 0.962 | 0.96200 |
| OK | TIER3 E5 / manuscript Table 17 | r22 windows0 p90 truth_a10k all.total.f1 | 0.960 | 0.96010 |
| OK | TIER3 E5 / manuscript Table 17 | r22 windows0 p90 truth all.sd.f1 | 0.937 | 0.93680 |
| OK | TIER3 E5 / manuscript Table 17 | r22 windows0 p90 truth_a10k all.sd.f1 | 0.932 | 0.93180 |
| OK | TIER3 E5 / manuscript Table 17 | r22 windows0 p90 truth sv.total.f1 | 0.82 | 0.8178 |
| OK | TIER3 E5 / manuscript Table 17 | r22 windows0 p90 truth_a10k sv.total.f1 | 0.85 | 0.8544 |
| OK | TIER3 E5 / manuscript Table 17 | r22 sdgroup p90 truth all.total.f1 | 0.889 | 0.88880 |
| OK | TIER3 E5 / manuscript Table 17 | r22 sdgroup p90 truth_a10k all.total.f1 | 0.891 | 0.89100 |
| OK | TIER3 E5 / manuscript Table 17 | r22 sdgroup p90 truth all.sd.f1 | 0.760 | 0.75980 |
| OK | TIER3 E5 / manuscript Table 17 | r22 sdgroup p90 truth_a10k all.sd.f1 | 0.766 | 0.76600 |
| OK | TIER3 E5 / manuscript Table 17 | r22 sdgroup p90 truth sv.total.f1 | 0.79 | 0.7892 |
| OK | TIER3 E5 / manuscript Table 17 | r22 sdgroup p90 truth_a10k sv.total.f1 | 0.78 | 0.7826 |
| OK | TIER3 E5 / manuscript Table 17 | r22 monolithic p98 truth all.total.f1 | 0.239 | 0.23950 |
| OK | TIER3 E5 / manuscript Table 17 | r22 monolithic p98 truth_a10k all.total.f1 | 0.929 | 0.92910 |
| OK | TIER3 E5 / manuscript Table 17 | r22 monolithic p98 truth all.sd.f1 | 0.505 | 0.50490 |
| OK | TIER3 E5 / manuscript Table 17 | r22 monolithic p98 truth_a10k all.sd.f1 | 0.855 | 0.85470 |
| OK | TIER3 E5 / manuscript Table 17 | r22 monolithic p98 truth sv.total.f1 | 0.07 | 0.0734 |
| OK | TIER3 E5 / manuscript Table 17 | r22 monolithic p98 truth_a10k sv.total.f1 | 0.78 | 0.7766 |
| OK | TIER3 E5 / manuscript Table 17 | r22 windows0 p98 truth all.total.f1 | 0.962 | 0.96210 |
| OK | TIER3 E5 / manuscript Table 17 | r22 windows0 p98 truth_a10k all.total.f1 | 0.965 | 0.96460 |
| OK | TIER3 E5 / manuscript Table 17 | r22 windows0 p98 truth all.sd.f1 | 0.937 | 0.93670 |
| OK | TIER3 E5 / manuscript Table 17 | r22 windows0 p98 truth_a10k all.sd.f1 | 0.943 | 0.94310 |
| OK | TIER3 E5 / manuscript Table 17 | r22 windows0 p98 truth sv.total.f1 | 0.80 | 0.8036 |
| OK | TIER3 E5 / manuscript Table 17 | r22 windows0 p98 truth_a10k sv.total.f1 | 0.85 | 0.8517 |
| OK | TIER4 E7 / manuscript Table 19 | r22 mono p90 truth_a100k all.total.f1 rep1 | 0.898 | 0.89800 |
| OK | TIER4 E7 / manuscript Table 19 | r22 mono p90 truth_a100k all.total.f1 rep2 | 0.898 | 0.89750 |
| OK | TIER4 E7 / manuscript Table 19 | r22 mono p90 truth_a10k all.total.f1 rep1 | 0.914 | 0.91430 |
| OK | TIER4 E7 / manuscript Table 19 | r22 mono p90 truth_a10k all.total.f1 rep2 | 0.914 | 0.91400 |
| OK | TIER4 E7 / manuscript Table 19 | r22 mono p90 truth_a10k all.sd.f1 rep1 | 0.789 | 0.78940 |
| OK | TIER4 E7 / manuscript Table 19 | r22 mono p90 truth_a10k all.sd.f1 rep2 | 0.787 | 0.78700 |
| OK | TIER4 E7 / manuscript Table 19 | r22 windows0 p90 truth_a100k all.total.f1 rep1 | 0.964 | 0.96420 |
| OK | TIER4 E7 / manuscript Table 19 | r22 windows0 p90 truth_a100k all.total.f1 rep2 | 0.965 | 0.96460 |
| OK | TIER4 E7 / manuscript Table 19 | r22 windows0 p90 truth_a10k all.total.f1 rep1 | 0.964 | 0.96420 |
| OK | TIER4 E7 / manuscript Table 19 | r22 windows0 p90 truth_a10k all.total.f1 rep2 | 0.965 | 0.96460 |
| OK | TIER4 E7 / manuscript Table 19 | r22 windows0 p90 truth_a10k all.sd.f1 rep1 | 0.935 | 0.93510 |
| OK | TIER4 E7 / manuscript Table 19 | r22 windows0 p90 truth_a10k all.sd.f1 rep2 | 0.936 | 0.93640 |
| OK | TIER4 E7 / manuscript Table 19 | r22 mono p98 truth_a100k all.total.f1 rep1 | 0.189 | 0.18860 |
| OK | TIER4 E7 / manuscript Table 19 | r22 mono p98 truth_a100k all.total.f1 rep2 | 0.189 | 0.18850 |
| OK | TIER4 E7 / manuscript Table 19 | r22 mono p98 truth_a10k all.total.f1 rep1 | 0.944 | 0.94380 |
| OK | TIER4 E7 / manuscript Table 19 | r22 mono p98 truth_a10k all.total.f1 rep2 | 0.943 | 0.94300 |
| OK | TIER4 E7 / manuscript Table 19 | r22 mono p98 truth_a10k all.sd.f1 rep1 | 0.869 | 0.86920 |
| OK | TIER4 E7 / manuscript Table 19 | r22 mono p98 truth_a10k all.sd.f1 rep2 | 0.868 | 0.86820 |
| OK | TIER4 E7 / manuscript Table 19 | r22 windows0 p98 truth_a100k all.total.f1 rep1 | 0.966 | 0.96600 |
| OK | TIER4 E7 / manuscript Table 19 | r22 windows0 p98 truth_a100k all.total.f1 rep2 | 0.966 | 0.96600 |
| OK | TIER4 E7 / manuscript Table 19 | r22 windows0 p98 truth_a10k all.total.f1 rep1 | 0.968 | 0.96820 |
| OK | TIER4 E7 / manuscript Table 19 | r22 windows0 p98 truth_a10k all.total.f1 rep2 | 0.968 | 0.96790 |
| OK | TIER4 E7 / manuscript Table 19 | r22 windows0 p98 truth_a10k all.sd.f1 rep1 | 0.947 | 0.94660 |
| OK | TIER4 E7 / manuscript Table 19 | r22 windows0 p98 truth_a10k all.sd.f1 rep2 | 0.946 | 0.94570 |
| OK | TIER4 E7 / manuscript Table 19 | r17 mono p90 truth_a100k all.total.f1 rep1 | 0.694 | 0.69400 |
| OK | TIER4 E7 / manuscript Table 19 | r17 mono p90 truth_a100k all.total.f1 rep2 | 0.704 | 0.70350 |
| OK | TIER4 E7 / manuscript Table 19 | r17 mono p90 truth_a10k all.total.f1 rep1 | 0.694 | 0.69420 |
| OK | TIER4 E7 / manuscript Table 19 | r17 mono p90 truth_a10k all.total.f1 rep2 | 0.704 | 0.70370 |
| OK | TIER4 E7 / manuscript Table 19 | r17 mono p90 truth_a10k all.sd.f1 rep1 | 0.565 | 0.56510 |
| OK | TIER4 E7 / manuscript Table 19 | r17 mono p90 truth_a10k all.sd.f1 rep2 | 0.579 | 0.57920 |
| OK | TIER4 E7 / manuscript Table 19 | r17 windows0 p90 truth_a100k all.total.f1 rep1 | 0.802 | 0.80160 |
| OK | TIER4 E7 / manuscript Table 19 | r17 windows0 p90 truth_a100k all.total.f1 rep2 | 0.802 | 0.80240 |
| OK | TIER4 E7 / manuscript Table 19 | r17 windows0 p90 truth_a10k all.total.f1 rep1 | 0.802 | 0.80160 |
| OK | TIER4 E7 / manuscript Table 19 | r17 windows0 p90 truth_a10k all.total.f1 rep2 | 0.802 | 0.80150 |
| OK | TIER4 E7 / manuscript Table 19 | r17 windows0 p90 truth_a10k all.sd.f1 rep1 | 0.726 | 0.72560 |
| OK | TIER4 E7 / manuscript Table 19 | r17 windows0 p90 truth_a10k all.sd.f1 rep2 | 0.725 | 0.72530 |
| OK | TIER4 E7 / manuscript Table 19 | r17 mono p98 truth_a100k all.total.f1 rep1 | 0.856 | 0.85550 |
| OK | TIER4 E7 / manuscript Table 19 | r17 mono p98 truth_a100k all.total.f1 rep2 | 0.853 | 0.85250 |
| OK | TIER4 E7 / manuscript Table 19 | r17 mono p98 truth_a10k all.total.f1 rep1 | 0.857 | 0.85670 |
| OK | TIER4 E7 / manuscript Table 19 | r17 mono p98 truth_a10k all.total.f1 rep2 | 0.854 | 0.85410 |
| OK | TIER4 E7 / manuscript Table 19 | r17 mono p98 truth_a10k all.sd.f1 rep1 | 0.789 | 0.78920 |
| OK | TIER4 E7 / manuscript Table 19 | r17 mono p98 truth_a10k all.sd.f1 rep2 | 0.785 | 0.78510 |
| OK | TIER4 E7 / manuscript Table 19 | r17 windows0 p98 truth_a100k all.total.f1 rep1 | 0.939 | 0.93850 |
| OK | TIER4 E7 / manuscript Table 19 | r17 windows0 p98 truth_a100k all.total.f1 rep2 | 0.938 | 0.93780 |
| OK | TIER4 E7 / manuscript Table 19 | r17 windows0 p98 truth_a10k all.total.f1 rep1 | 0.939 | 0.93850 |
| OK | TIER4 E7 / manuscript Table 19 | r17 windows0 p98 truth_a10k all.total.f1 rep2 | 0.938 | 0.93780 |
| OK | TIER4 E7 / manuscript Table 19 | r17 windows0 p98 truth_a10k all.sd.f1 rep1 | 0.919 | 0.91850 |
| OK | TIER4 E7 / manuscript Table 19 | r17 windows0 p98 truth_a10k all.sd.f1 rep2 | 0.917 | 0.91720 |
| OK | TIER4 E7 HG002 (a10k, rep1) | 22q11.2 mono p90 HG002#1 | 0.943 | 0.94250 |
| OK | TIER4 E7 HG002 (a10k, rep1) | 22q11.2 mono p90 HG002#2 | 0.976 | 0.97550 |
| OK | TIER4 E7 HG002 (a10k, rep1) | 22q11.2 windows0 p90 HG002#1 | 0.982 | 0.98160 |
| OK | TIER4 E7 HG002 (a10k, rep1) | 22q11.2 windows0 p90 HG002#2 | 0.982 | 0.98230 |
| OK | TIER4 E7 HG002 (a10k, rep1) | 22q11.2 mono p98 HG002#1 | 0.982 | 0.98150 |
| OK | TIER4 E7 HG002 (a10k, rep1) | 22q11.2 mono p98 HG002#2 | 0.982 | 0.98230 |
| OK | TIER4 E7 HG002 (a10k, rep1) | 22q11.2 windows0 p98 HG002#1 | 0.982 | 0.98160 |
| OK | TIER4 E7 HG002 (a10k, rep1) | 22q11.2 windows0 p98 HG002#2 | 0.982 | 0.98230 |
| OK | TIER5 table / manuscript Table 20 | r22 p90 mono in-SD F1 rep1 | 0.792 | 0.79200 |
| OK | TIER5 table / manuscript Table 20 | r22 p90 mono in-SD F1 rep2 | 0.791 | 0.79110 |
| OK | TIER5 table / manuscript Table 20 | r22 p90 windows0 in-SD F1 rep1 | 0.936 | 0.93600 |
| OK | TIER5 table / manuscript Table 20 | r22 p90 windows0 in-SD F1 rep2 | 0.936 | 0.93600 |
| OK | TIER5 table / manuscript Table 20 | r22 p90 sdsplit in-SD F1 rep1 | 0.939 | 0.93880 |
| OK | TIER5 table / manuscript Table 20 | r22 p90 sdsplit in-SD F1 rep2 | 0.939 | 0.93910 |
| OK | TIER5 table / manuscript Table 20 | r22 p90 ctrl in-SD F1 rep1 | 0.935 | 0.93520 |
| OK | TIER5 table / manuscript Table 20 | r22 p90 ctrl in-SD F1 rep2 | 0.936 | 0.93590 |
| OK | TIER5 table / manuscript Table 20 | r22 p98 mono in-SD F1 rep1 | 0.869 | 0.86940 |
| OK | TIER5 table / manuscript Table 20 | r22 p98 mono in-SD F1 rep2 | 0.869 | 0.86910 |
| OK | TIER5 table / manuscript Table 20 | r22 p98 windows0 in-SD F1 rep1 | 0.945 | 0.94450 |
| OK | TIER5 table / manuscript Table 20 | r22 p98 windows0 in-SD F1 rep2 | 0.947 | 0.94650 |
| OK | TIER5 table / manuscript Table 20 | r22 p98 sdsplit in-SD F1 rep1 | 0.947 | 0.94650 |
| OK | TIER5 table / manuscript Table 20 | r22 p98 sdsplit in-SD F1 rep2 | 0.948 | 0.94790 |
| OK | TIER5 table / manuscript Table 20 | r22 p98 ctrl in-SD F1 rep1 | 0.946 | 0.94600 |
| OK | TIER5 table / manuscript Table 20 | r17 p90 mono in-SD F1 rep1 | 0.577 | 0.57720 |
| OK | TIER5 table / manuscript Table 20 | r17 p90 mono in-SD F1 rep2 | 0.575 | 0.57450 |
| OK | TIER5 table / manuscript Table 20 | r17 p90 windows0 in-SD F1 rep1 | 0.727 | 0.72660 |
| OK | TIER5 table / manuscript Table 20 | r17 p90 windows0 in-SD F1 rep2 | 0.727 | 0.72660 |
| OK | TIER5 table / manuscript Table 20 | r17 p90 sdsplit in-SD F1 rep1 | 0.644 | 0.64360 |
| OK | TIER5 table / manuscript Table 20 | r17 p90 sdsplit in-SD F1 rep2 | 0.642 | 0.64240 |
| OK | TIER5 table / manuscript Table 20 | r17 p90 ctrl in-SD F1 rep1 | 0.725 | 0.72480 |
| OK | TIER5 table / manuscript Table 20 | r17 p90 ctrl in-SD F1 rep2 | 0.726 | 0.72630 |
| OK | TIER5 table / manuscript Table 20 | r17 p98 mono in-SD F1 rep1 | 0.790 | 0.79020 |
| OK | TIER5 table / manuscript Table 20 | r17 p98 mono in-SD F1 rep2 | 0.789 | 0.78930 |
| OK | TIER5 table / manuscript Table 20 | r17 p98 windows0 in-SD F1 rep1 | 0.917 | 0.91740 |
| OK | TIER5 table / manuscript Table 20 | r17 p98 windows0 in-SD F1 rep2 | 0.918 | 0.91770 |
| OK | TIER5 table / manuscript Table 20 | r17 p98 sdsplit in-SD F1 rep1 | 0.691 | 0.69120 |
| OK | TIER5 table / manuscript Table 20 | r17 p98 sdsplit in-SD F1 rep2 | 0.690 | 0.68990 |
| OK | TIER5 table / manuscript Table 20 | r17 p98 ctrl in-SD F1 rep1 | 0.919 | 0.91850 |
| OK | TIER5 table / manuscript Table 20 | r17 p98 ctrl in-SD F1 rep2 | 0.917 | 0.91740 |
| OK | TIER5 recall table | r17 p90 windows0 in-SD recall rep1 | 0.870 | 0.87040 |
| OK | TIER5 recall table | r17 p90 sdsplit in-SD recall rep1 | 0.756 | 0.75620 |
| OK | TIER5 recall table | r17 p90 sdsplit in-SD recall rep2 | 0.754 | 0.75360 |
| OK | TIER5 recall table | r17 p98 windows0 in-SD recall rep1 | 0.876 | 0.87600 |
| OK | TIER5 recall table | r17 p98 sdsplit in-SD recall rep1 | 0.541 | 0.54080 |
| OK | TIER5 recall table | r17 p98 sdsplit in-SD recall rep2 | 0.540 | 0.53980 |
| OK | TIER5 | 17q21.31 p98 windows0 precision (text 0.963) | 0.963 | 0.96290 |
| OK | TIER5 | 17q21.31 p98 sdsplit precision (text 0.957) | 0.957 | 0.95740 |
| OK | TIER5 | 17q21.31 p98 windows0 outside-SD F1 (text 0.965) | 0.965 | 0.96500 |
| OK | TIER5 | 17q21.31 p98 sdsplit outside-SD F1 (text 0.965) | 0.965 | 0.96500 |
| OK | TIER5 | 17q21.31 p98 ctrl outside-SD F1 (text 0.965) | 0.965 | 0.96530 |
| OK | TIER5 | 17q21.31 p98 sdsplit mean revisit share (0.0015) | 0.0015 | 0.001486 |
| OK | TIER5 | 17q21.31 p98 windows0 mean revisit share (0.029) | 0.029 | 0.02867 |
| OK | TIER2 section 5 table | N=10 windows0 F1 rep1 | 0.9982 | 0.998200 |
| OK | TIER2 section 5 table | N=10 windows0 total extra bp rep1 | 1 | 1.00 |
| OK | TIER2 section 5 table | N=10 windows0 near-cut bp rep1 | 0 | 0.00 |
| OK | TIER2 section 5 table | N=10 windows0 F1 rep2 | 0.9964 | 0.996400 |
| OK | TIER2 section 5 table | N=10 windows0 total extra bp rep2 | -57 | -57.00 |
| OK | TIER2 section 5 table | N=10 windows0 near-cut bp rep2 | 0 | 0.00 |
| OK | TIER2 section 5 table | N=10 hotspots300 F1 rep1 | 0.9977 | 0.997700 |
| OK | TIER2 section 5 table | N=10 hotspots300 total extra bp rep1 | 20 | 20.00 |
| OK | TIER2 section 5 table | N=10 hotspots300 near-cut bp rep1 | 0 | 0.00 |
| OK | TIER2 section 5 table | N=10 hotspots300 F1 rep2 | 0.9966 | 0.996600 |
| OK | TIER2 section 5 table | N=10 hotspots300 total extra bp rep2 | -163 | -163.00 |
| OK | TIER2 section 5 table | N=10 hotspots300 near-cut bp rep2 | 0 | 0.00 |
| OK | TIER2 section 5 table | N=10 hotspots50 F1 rep1 | 0.9951 | 0.995100 |
| OK | TIER2 section 5 table | N=10 hotspots50 total extra bp rep1 | -44 | -44.00 |
| OK | TIER2 section 5 table | N=10 hotspots50 near-cut bp rep1 | 101 | 101.00 |
| OK | TIER2 section 5 table | N=10 hotspots50 F1 rep2 | 0.9961 | 0.996100 |
| OK | TIER2 section 5 table | N=10 hotspots50 total extra bp rep2 | -127 | -127.00 |
| OK | TIER2 section 5 table | N=10 hotspots50 near-cut bp rep2 | 100 | 100.00 |
| OK | TIER2 section 5 table | N=20 windows0 F1 rep1 | 0.9978 | 0.997800 |
| OK | TIER2 section 5 table | N=20 windows0 total extra bp rep1 | 7 | 7.00 |
| OK | TIER2 section 5 table | N=20 windows0 near-cut bp rep1 | 0 | 0.00 |
| OK | TIER2 section 5 table | N=20 windows0 F1 rep2 | 0.9933 | 0.993300 |
| OK | TIER2 section 5 table | N=20 windows0 total extra bp rep2 | 36 | 36.00 |
| OK | TIER2 section 5 table | N=20 windows0 near-cut bp rep2 | 1 | 1.00 |
| OK | TIER2 section 5 table | N=20 hotspots300 F1 rep1 | 0.9930 | 0.993000 |
| OK | TIER2 section 5 table | N=20 hotspots300 total extra bp rep1 | -24 | -24.00 |
| OK | TIER2 section 5 table | N=20 hotspots300 near-cut bp rep1 | -2 | -2.00 |
| OK | TIER2 section 5 table | N=20 hotspots300 F1 rep2 | 0.9936 | 0.993600 |
| OK | TIER2 section 5 table | N=20 hotspots300 total extra bp rep2 | 39 | 39.00 |
| OK | TIER2 section 5 table | N=20 hotspots300 near-cut bp rep2 | 5 | 5.00 |
| OK | TIER2 section 5 table | N=20 hotspots50 F1 rep1 | 0.9929 | 0.992900 |
| OK | TIER2 section 5 table | N=20 hotspots50 total extra bp rep1 | -12 | -12.00 |
| OK | TIER2 section 5 table | N=20 hotspots50 near-cut bp rep1 | 50 | 50.00 |
| OK | TIER2 section 5 table | N=20 hotspots50 F1 rep2 | 0.9923 | 0.992300 |
| OK | TIER2 section 5 table | N=20 hotspots50 total extra bp rep2 | -181 | -181.00 |
| OK | TIER2 section 5 table | N=20 hotspots50 near-cut bp rep2 | 60 | 60.00 |
| OK | TIER2 section 5 table | N=40 windows0 F1 rep1 | 0.9961 | 0.996100 |
| OK | TIER2 section 5 table | N=40 windows0 total extra bp rep1 | -134 | -134.00 |
| OK | TIER2 section 5 table | N=40 windows0 near-cut bp rep1 | 0 | 0.00 |
| OK | TIER2 section 5 table | N=40 windows0 F1 rep2 | 0.9924 | 0.992400 |
| OK | TIER2 section 5 table | N=40 windows0 total extra bp rep2 | 61 | 61.00 |
| OK | TIER2 section 5 table | N=40 windows0 near-cut bp rep2 | 0 | 0.00 |
| OK | TIER2 section 5 table | N=40 hotspots300 F1 rep1 | 0.9930 | 0.993000 |
| OK | TIER2 section 5 table | N=40 hotspots300 total extra bp rep1 | 71 | 71.00 |
| OK | TIER2 section 5 table | N=40 hotspots300 near-cut bp rep1 | 1 | 1.00 |
| OK | TIER2 section 5 table | N=40 hotspots300 F1 rep2 | 0.9895 | 0.989500 |
| OK | TIER2 section 5 table | N=40 hotspots300 total extra bp rep2 | -271 | -271.00 |
| OK | TIER2 section 5 table | N=40 hotspots300 near-cut bp rep2 | 0 | 0.00 |
| OK | TIER2 section 5 table | N=40 hotspots50 F1 rep1 | 0.9905 | 0.990500 |
| OK | TIER2 section 5 table | N=40 hotspots50 total extra bp rep1 | -47 | -47.00 |
| OK | TIER2 section 5 table | N=40 hotspots50 near-cut bp rep1 | 30 | 30.00 |
| OK | TIER2 section 5 table | N=40 hotspots50 F1 rep2 | 0.9921 | 0.992100 |
| OK | TIER2 section 5 table | N=40 hotspots50 total extra bp rep2 | 172 | 172.00 |
| OK | TIER2 section 5 table | N=40 hotspots50 near-cut bp rep2 | -36 | -36.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=10 windows0 near-cut bp rep1 | 0 | 0.00 |
| OK | manuscript Tables 11/11b | N=10 windows0 total extra bp rep1 | 1 | 1.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=10 windows0 F1 rep1 | 0.9982 | 0.998200 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=10 windows0 near-cut bp rep2 | 0 | 0.00 |
| OK | manuscript Tables 11/11b | N=10 windows0 total extra bp rep2 | 54 | 54.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=10 windows0 F1 rep2 | 0.9956 | 0.995564 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=10 hotspots300 near-cut bp rep1 | 0 | 0.00 |
| OK | manuscript Tables 11/11b | N=10 hotspots300 total extra bp rep1 | 20 | 20.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=10 hotspots300 F1 rep1 | 0.9977 | 0.997700 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=10 hotspots300 near-cut bp rep2 | 0 | 0.00 |
| OK | manuscript Tables 11/11b | N=10 hotspots300 total extra bp rep2 | 21 | 21.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=10 hotspots300 F1 rep2 | 0.9962 | 0.996170 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=10 hotspots50 near-cut bp rep1 | 101 | 101.00 |
| OK | manuscript Tables 11/11b | N=10 hotspots50 total extra bp rep1 | -44 | -44.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=10 hotspots50 F1 rep1 | 0.9951 | 0.995100 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=10 hotspots50 near-cut bp rep2 | 100 | 100.00 |
| OK | manuscript Tables 11/11b | N=10 hotspots50 total extra bp rep2 | 132 | 132.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=10 hotspots50 F1 rep2 | 0.9963 | 0.996272 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=20 windows0 near-cut bp rep1 | 0 | 0.00 |
| OK | manuscript Tables 11/11b | N=20 windows0 total extra bp rep1 | 7 | 7.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=20 windows0 F1 rep1 | 0.9978 | 0.997800 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=20 windows0 near-cut bp rep2 | 4 | 4.00 |
| OK | manuscript Tables 11/11b | N=20 windows0 total extra bp rep2 | 7 | 7.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=20 windows0 F1 rep2 | 0.9982 | 0.998177 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=20 hotspots300 near-cut bp rep1 | -2 | -2.00 |
| OK | manuscript Tables 11/11b | N=20 hotspots300 total extra bp rep1 | -24 | -24.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=20 hotspots300 F1 rep1 | 0.9930 | 0.993000 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=20 hotspots300 near-cut bp rep2 | -2 | -2.00 |
| OK | manuscript Tables 11/11b | N=20 hotspots300 total extra bp rep2 | 23 | 23.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=20 hotspots300 F1 rep2 | 0.9931 | 0.993141 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=20 hotspots50 near-cut bp rep1 | 50 | 50.00 |
| OK | manuscript Tables 11/11b | N=20 hotspots50 total extra bp rep1 | -12 | -12.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=20 hotspots50 F1 rep1 | 0.9929 | 0.992900 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=20 hotspots50 near-cut bp rep2 | 7 | 7.00 |
| OK | manuscript Tables 11/11b | N=20 hotspots50 total extra bp rep2 | -79 | -79.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=20 hotspots50 F1 rep2 | 0.9923 | 0.992337 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=40 windows0 near-cut bp rep1 | 0 | 0.00 |
| OK | manuscript Tables 11/11b | N=40 windows0 total extra bp rep1 | -134 | -134.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=40 windows0 F1 rep1 | 0.9961 | 0.996100 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=40 windows0 near-cut bp rep2 | 0 | 0.00 |
| OK | manuscript Tables 11/11b | N=40 windows0 total extra bp rep2 | -15 | -15.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=40 windows0 F1 rep2 | 0.9934 | 0.993441 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=40 hotspots300 near-cut bp rep1 | 1 | 1.00 |
| OK | manuscript Tables 11/11b | N=40 hotspots300 total extra bp rep1 | 71 | 71.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=40 hotspots300 F1 rep1 | 0.9930 | 0.993000 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=40 hotspots300 near-cut bp rep2 | 0 | 0.00 |
| OK | manuscript Tables 11/11b | N=40 hotspots300 total extra bp rep2 | -81 | -81.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=40 hotspots300 F1 rep2 | 0.9861 | 0.986150 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=40 hotspots50 near-cut bp rep1 | 30 | 30.00 |
| OK | manuscript Tables 11/11b | N=40 hotspots50 total extra bp rep1 | -47 | -47.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=40 hotspots50 F1 rep1 | 0.9905 | 0.990500 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=40 hotspots50 near-cut bp rep2 | -35 | -35.00 |
| OK | manuscript Tables 11/11b | N=40 hotspots50 total extra bp rep2 | 144 | 144.00 |
| OK | manuscript Tables 11/11b / TIER3 E3 | N=40 hotspots50 F1 rep2 | 0.9888 | 0.988758 |
| OK | manuscript Table 10 rep2 rows | N=10 monolithic rep2 nodes | 13,442 | 13442.00 |
| OK | manuscript Table 10 rep2 rows | N=10 monolithic rep2 bp | 1,008,293 | 1008293.00 |
| OK | manuscript Table 10 rep2 rows | N=10 monolithic rep2 wall | 153 | 152.80 |
| OK | manuscript Table 10 rep2 rows | N=10 monolithic rep2 cpu | 365 | 365.10 |
| OK | manuscript Table 10 rep2 rows | N=10 monolithic rep2 rss | 972 | 972.30 |
| OK | manuscript Table 10 rep2 rows | N=20 monolithic rep2 nodes | 18,218 | 18218.00 |
| OK | manuscript Table 10 rep2 rows | N=20 monolithic rep2 bp | 1,011,246 | 1011246.00 |
| OK | manuscript Table 10 rep2 rows | N=20 monolithic rep2 wall | 249 | 248.50 |
| OK | manuscript Table 10 rep2 rows | N=20 monolithic rep2 cpu | 712 | 712.40 |
| OK | manuscript Table 10 rep2 rows | N=20 monolithic rep2 rss | 1,181 | 1180.70 |
| OK | manuscript Table 10 rep2 rows | N=40 monolithic rep2 nodes | 23,120 | 23120.00 |
| OK | manuscript Table 10 rep2 rows | N=40 monolithic rep2 bp | 1,013,737 | 1013737.00 |
| OK | manuscript Table 10 rep2 rows | N=40 monolithic rep2 wall | 525 | 525.30 |
| OK | manuscript Table 10 rep2 rows | N=40 monolithic rep2 cpu | 1,745 | 1744.70 |
| OK | manuscript Table 10 rep2 rows | N=40 monolithic rep2 rss | 2,210 | 2210.30 |
| OK | TIER2 section 5 table (rep2 column) | N=10 monolithic rep2 nodes (tier2.json) | 13,449 | 13449.00 |
| OK | TIER2 section 5 table (rep2 column) | N=10 monolithic rep2 bp (tier2.json) | 1,008,401 | 1008401.00 |
| OK | TIER2 section 5 table (rep2 column) | N=20 monolithic rep2 nodes (tier2.json) | 18,196 | 18196.00 |
| OK | TIER2 section 5 table (rep2 column) | N=20 monolithic rep2 bp (tier2.json) | 1,011,251 | 1011251.00 |
| OK | TIER2 section 5 table (rep2 column) | N=40 monolithic rep2 nodes (tier2.json) | 22,904 | 22904.00 |
| OK | TIER2 section 5 table (rep2 column) | N=40 monolithic rep2 bp (tier2.json) | 1,013,633 | 1013633.00 |
| OK | TIER3 E3 text | N=40 windows0 CPU rep2 (text 1,779) | 1779 | 1778.50 |
| OK | TIER3 E3 text | N=40 monolithic wall rep2 (text 525) | 525 | 525.30 |
| OK | TIER3 E3 text | N=40 monolithic CPU rep2 (text 1,745) | 1745 | 1744.70 |
| MISMATCH | TIER3 p98 text | 22q11.2 p98 mono recall outside SD (text 0.003) | 0.003 | 0.00150 |
| OK | manuscript 3.7 | p98 22q11.2 monolithic GRCh38 path revisit (text 9.1%) | 9.1 | 9.050 |
| OK | manuscript 3.7 | p98 17q21.31 monolithic GRCh38 path revisit (text 11.2%) | 11.2 | 11.170 |
| MISMATCH | TIER4 summary | 17q21.31 mono GRCh38 revisit in Tier 3 with 4 haplotypes, p90 (text 11%) | 11 | 13.41 |
| OK | TIER4 summary | 17q21.31 mono GRCh38 revisit p90 6 haplotypes (text over 17%) | 17 | 16.78 |
| MISMATCH | TIER4 arm | arm: max path revisit share at N=20/40 chunked (text: every path 0.1% or less), in % | 0.1 | 0.530 |
| MISMATCH | TIER4 arm | SV call difference between graphs at N=6, max (text: 25 to 40 of 1,700) | 40 | 29.00 |
| OK | TIER2 section 4 | block compression N=10 random max (text 0.030) | 0.030 | 0.02950 |
| MISMATCH | TIER4 E7 | 22q11.2 mono SV F1 minimum over p90/p98 reps a10k excl. trapped (text 0.78 to 0.84) | 0.78 | 0.7991 |
| MISMATCH | TIER4 E7 | monolithic 22q11.2 peak memory max GB (text 1.9) | 1.9 | 1.955 |

MISMATCH count: 8 of 407

## SHA-256 of every file read

| file | SHA-256 |
|---|---|
| docs/results/recombination_chunks_comparison.json | 08704a3418f06499464ad9ea6713fbe0e587a7a0b7517c3e23cbfc6fe46a8f38 |
| docs/results/tier1_controls.json | 73d95ccb7990c16b15070aecb1b5edd95d9bf29a6fc15a3382dd2f968269fdb2 |
| docs/results/tier2.json | da28f4ded6e322e5a7809401f6dc82731962d5a74b157917f831de9944c86bc6 |
| docs/results/tier3.json | 815d8b82900aafc60cd649f390a252da5086fd2a4c31e05efd421be58c81aec6 |
| docs/results/tier3_path_revisits_p98.tsv | ba60f992a991261bdf05b44ccb2e0dec7e9729a5f4b80097a29cf6b601454a7b |
| docs/results/tier3_path_revisits_rep1.tsv | 2e162a802ebc7c3276cd675e4888b3406e70858dce0d4f92de3d4c1441f6c255 |
| docs/results/tier3_path_revisits_rep2.tsv | 17e800b40afdbb050f53d3e6ec51c6f1e705c730066d8bf23f9000b4cef6e880 |
| docs/results/tier4_runs/tier4_arm_n20_p90_rep1.json | afee30405173f580f12169fd72c92fbeb316ceec34a017d803df4d983cb57956 |
| docs/results/tier4_runs/tier4_arm_n40_p90_rep1.json | fa495ad85f564616722fc9ddb111ce34a5a7450d1906b77a8ba338c6c66dd22e |
| docs/results/tier4_runs/tier4_arm_n6_p90_rep1.json | 8fe5a0886d55f9e9715e09fad4d7a5198b091095a4507bc5ac61a7c0d0e944f2 |
| docs/results/tier4_runs/tier4_cuts_n6_p90_rep1.json | c2058376a6447ba90f72e287ec822b3dfccabf81498145d37fd285fc488e93b2 |
| docs/results/tier4_runs/tier4_cuts_n6_p90_rep2.json | cde749fe836f7dcb442b5369fc9e0684f40f47349a8134883ad8a990d2f57c5e |
| docs/results/tier4_runs/tier4_cuts_n6_p98_rep1.json | 4e6feb84ffe652adf3aec6ed6492d957c4bde32db98ae3003e11ce628178f56b |
| docs/results/tier4_runs/tier4_cuts_n6_p98_rep2.json | f23e96b9aff944dddcecbdfc6c2163345e2629ae71b1ba279b809dd1ed4ba3f3 |
| docs/results/tier4_runs/tier4_hard_n6_p90_rep1.json | 3d755ad63244273167cb05bcc73ed91ee52946433c16140ea8533889f27842da |
| docs/results/tier4_runs/tier4_hard_n6_p90_rep2.json | 7701da49ed5e1b25f85810967a02c883b8dda2b445a9d082912fecadac6a0a15 |
| docs/results/tier4_runs/tier4_hard_n6_p98_rep1.json | 30a00fb1b6f8fc05d0399982b19b1763d18570d8ab7736cf3245ceee4422888b |
| docs/results/tier4_runs/tier4_hard_n6_p98_rep2.json | 580238c21d7f274cfdeacfda86460896660eb6e5e6b020d57550f209a47915b2 |

## 2. Claims (C-ids)

Verb scale: "shows" = measured difference outside the replicate spread; "suggests" = direction consistent but small, one replicate or inside noise; "is consistent with" = mechanism inferred, not tested. Replicates = independent PGGB builds scored separately.

| C-id | Claim (from the write-ups) | N-ids | Verb and replicate count |
|---|---|---|---|
| C-C01 | In the pilot, three hotspot chunks (no overlap) differ from monolithic by 5 nodes / 14 bp, three 50 kb-overlap windows by 14 nodes / 4,723 bp | N-C009 to N-C013 | shows the numbers; 1 run per build, so no statement about hotspots as cause |
| C-C02 | The 4,723 bp excess comes from the 50 kb overlap, not from hotspot placement | N-C033, N-C041, N-C049, N-C057, N-C042, N-C050, N-C068, N-C069 | shows (4,723 bp in all 3 reps, 0 bp without overlap); 3 replicates |
| C-C03 | Hotspot placement gives no advantage over random cuts at N=4 | N-C075 to N-C083 | suggests; hotspots300 beats 14 of 20 random sets (rule was 19); random and shifted sets are 1 run each |
| C-C04 | Zero-overlap seams add 0 to 5 bp near cuts up to 40 haplotypes, all haplotype paths identical | N-C107 to N-C192, N-C415 to N-C431 | shows for 3-chunk layouts; 2 replicates per N (but two different "rep2" files, see OPEN ISSUES 6) |
| C-C05 | Ten small chunks add up to about 100 bp near cuts and lose up to 5 SVs | N-C123, N-C154, N-C185, N-C127, N-C158, N-C189 | suggests; 2 replicates |
| C-C06 | Two monolithic PGGB builds of the same input differ (9 nodes / 47 bp at N=4; 6 to 222 nodes at larger N), so single-run differences of that size are noise | N-C068, N-C069, N-C105, N-C136, N-C167, N-C441, N-C326 | shows; 2 to 3 builds per setting |
| C-C07 | Chunking does not cost accuracy outside duplications (chr21 truth F1 0.981, SV F1 0.943; 10 Mb 0.979) | N-C247 to N-C255, N-C385, N-C394, N-C403, N-C412 | shows for chr21 1 Mb (2 reps); 10 Mb is 1 replicate |
| C-C08 | In 22q11.2 the chunked graph is closer to the assembly-based truth than the monolithic one (F1 0.962 vs 0.880; in-SD 0.937 vs 0.719), with a smaller gap once the vcfbub trap is removed (0.960 vs 0.903) | N-C268, N-C272, N-C269, N-C273, N-C289, N-C292, N-C314, N-C316 | shows; 2 replicates at -p 90 (Tier 3), plus 2 replicates with HG002 (N-C518, N-C527, N-C519, N-C528) |
| C-C09 | In 17q21.31 the result is mixed (small-variant precision up, SV F1 0.90 to 0.72, SV counts 5 to 9) | N-C256, N-C260, N-C259, N-C321, N-C320 | suggests only; 2 replicates, 9 truth SVs |
| C-C10 | Monolithic graphs collapse paralogs more: path revisit share 10.5% / 9.0% vs 4.4% / 2.4% chunked | N-C330, N-C331, N-C333, N-C334 | shows the revisit measurement; the causal story (merged paralogs) is consistent with, not tested at base level |
| C-C11 | Duplication-aware grouping (sdgroup) moves the graph toward monolithic and away from truth, and costs as much wall time as the monolithic build in 22q11.2 | N-C350 to N-C377, N-C276, N-C277, N-C335, N-C332 | shows for 2 regions; 2 replicates |
| C-C12 | vcfbub -a 100000 drops nested sites in monolithic duplication graphs at -p 98 (F1 0.468 / 0.239; 0.862 / 0.929 with -a 10000) | N-C298, N-C304, N-C444, N-C549, N-C550, N-C555 | shows; Tier 3 is 1 replicate, Tier 4 reproduces it in 2 |
| C-C13 | At -p 98 monolithic graphs improve but stay below chunked (0.941 / 0.965 chunked vs 0.862 / 0.929) | N-C298, N-C301, N-C304, N-C307, N-C338 to N-C341, N-C550, N-C559, N-C568, N-C575 | suggests (Tier 3, 1 replicate); Tier 4 repeats it with 2 replicates and HG002 |
| C-C14 | A seqwish batch-size parsing problem under-collapses inputs over about 1 Mb; numeric -B fixes it | N-C089 to N-C099 | shows for 17q21.31 and 22q11.2 re-runs (single seqwish reruns); published value differs from text (OPEN ISSUES 1) |
| C-C15 | Against the curated GIAB benchmark the chunked 22q11.2 graph scores HG002 F1 0.982 vs 0.943 / 0.976 monolithic at -p 90, and 0.982 for both at -p 98 | N-C522, N-C531, N-C554, N-C563 | suggests; GIAB covers only part of the LCR22s; hap results from rep1 (rep2 also in file) |
| C-C16 | At 31 Mb and 6 haplotypes chunking costs no accuracy (F1 0.976, HG002 0.980) at 1.05x CPU, 3.4 min and 0.97 GB per chunk against 48.8 min and 12.1 GB | N-C447 to N-C484, N-C465 | shows for N=6; 1 run per graph, SV differences small |
| C-C17 | Chunked builds complete at 20 and 40 haplotypes where the monolithic builds did not (per-chunk 8.2 min / 1.50 GB and 24.6 min / 2.96 GB) | N-C485 to N-C508 | shows completion of chunked builds; monolithic failure reason is not in the files (OPEN ISSUES 11); 1 run |
| C-C18 | CPU per Mb per haplotype is 48 to 57 up to N=20 and 73 at N=40; total CPU grows 2.9x then 3.0x | N-C450, N-C462, N-C475, N-C489, N-C501, N-C509 | suggests; 1 replicate, shared runners |
| C-C19 | At 10 Mb the CPU overhead of chunking is 1.51x / 1.22x / 1.06x for 0.4 / 1 / 2.5 Mb chunks | N-C390, N-C399, N-C408, N-C414 | suggests; 1 replicate |
| C-C20 | At N=40 (1 Mb) three chunks use about the same CPU as monolithic (0.98 to 1.05x) and the longest chunk takes 39 to 42% of the wall time | N-C193 to N-C198, N-C433 to N-C435 | suggests; 2 replicates, replicate 2 runs about 25% slower |
| C-C21 | An extra cut between paralog copies (sdsplit) does not help: +0.003 to +0.004 in-SD F1 in 22q11.2, -0.08 to -0.23 in 17q21.31 | N-C584 to N-C661 (sdsplit rows: N-C586, N-C605, N-C624, N-C643) | suggests for 22q11.2 (small); shows for the 17q21.31 loss; 2 replicates, ctrl p98 rep2 missing; mechanism is consistent with only |
| C-C22 | Cut positions are real hotspots, but exact-duplicate block compression does not favour hotspot blocks | N-C239 to N-C246 | shows (single analysis, 1,000 random sets / 20 layouts); not a replicated experiment |

## 3. OPEN ISSUES

All counts below come from `python3 docs/paper/ledger/chunking.py` (407 write-up cells checked; 8 mismatches, listed first).

### A. Mismatches between a write-up or manuscript number and the file value

1. Seqwish batch bug, 22q11.2 (TIER2.md Summary, manuscript 3.3 text): "12.3 Mb ... 4.3 Mb". File `tier2.json["seqwish_batch_bug"]["graph_length_bp"]["r22"]` gives 12,455,138 (-B 10M) and 4,366,871 (-B 30000000), i.e. 12.5 and 4.4 Mb. The 12.3 Mb is the first-pass monolithic build, which is not in any file (also "2.26 vs 1.49 Mb", "12.3 vs 6.4 Mb"). 17q21.31 table values match (N-C092 to N-C096).
2. TIER3.md E5 (and manuscript 3.7 "0.023 and 0.003"): -p 98 monolithic 22q11.2 recall outside duplications is 0.003 in the text; file gives 0.0015 (N-C323). 17q21.31 (0.023) matches.
3. TIER4.md summary and manuscript 3.8: "GRCh38 path revisits ... (11% in Tier 3 with 4 haplotypes)". File: 17q21.31 monolithic GRCh38 row in `tier3_path_revisits_rep1.tsv` is 0.134 at -p 90 (N-C342); 0.112 is the -p 98 value (N-C346). Also TIER4 "over 17%" matches the file (0.168, N-C540).
4. TIER4.md summary: "On the chr21 arm every path's figure is 0.1% or less". True at N=6 (max 0.0011, N-C456, N-C470, N-C483) but 0.0050 at N=20 and 0.0053 at N=40 (N-C496, N-C508).
5. TIER4.md E6: "SV differences at 6 haplotypes are 25 to 40 calls out of 1,700". Differences in `truth_a100k.sv.total.tp_base` between the three graphs are 4, 25 and 29 (N-C510; fn 258, 262, 233). The write-up's 40 is not reproduced.
6. Two different "replicate 2" datasets for the 1 Mb scaling series. TIER2.md reports two replicates per N from `tier2.json["scaling_rep2"]` (e.g. N=10 monolithic 13,449 nodes, N-C100); TIER3.md E3 says the series "ran once" and repeats it, and the manuscript Tables 10/11b use `tier3.json["runs"]["scaling/N*/rep2"]` (13,442 nodes, N-C418). The values differ (windows0 N=10 F1 rep2 0.9964 vs 0.9956; windows0 beats both hotspot layouts in 1 of 3 N in the tier2.json rep2 against 2 of 3 in E3). Manuscript 3.2 also says "one replicate per N". The paper needs one statement of how many independent builds exist (three monolithic builds per N appear to exist).
7. TIER4.md E7: "SV F1 is 0.78 to 0.84 for the monolithic" 22q11.2 graphs. In the `-a 10000` data the monolithic range (excluding the trapped -p 98 -a 100000 VCF) is 0.799 to 0.843 (N-C520, N-C529 chunked 0.779 to 0.861 matches). Unclear which cut the write-up used.
8. TIER4.md E7 cost: "1.9 GB monolithic" in 22q11.2; file maximum is 1.955 GB (N-C582), which rounds to 2.0.
9. TIER3.md Summary: "impg lace and our stitch give identical graphs on all 4 regions". `tier3.json` has `lace_windows0` for 3 regions (chr21, 17q21.31, 22q11.2; N-C378 to N-C380).
10. TIER3.md Summary: both replicates "moved truth F1 by 0.015 or less" including the 10/20/40-haplotype scaling series (E3). E3 entries have `truth: null`; only seam/truvari-vs-monolithic scores exist for them. The 0.015 bound holds for E1/E2 only (N-C324).
11. `tier1_controls.json["pggb"]` is labelled "v0.6.0 pinned"; AGENTS.md, TIER write-ups and manuscript 2.5 say the image is pggb commit 4225c6c and not v0.6.0. Provenance label in the data file is stale.
12. N naming: pilot and TIER1 call the 4 samples + GRCh38 "five haplotypes" (N = 5) while the manuscript says "four haplotypes plus GRCh38"; N=10/20/40 means that many haplotypes plus GRCh38 (41 paths). Fix wording before quoting N.
13. Tier 4 write-up says -a 10000 gives F1 "to within 0.002" of -a 100000: confirmed (max 0.0001, N-C511). Listed so nobody re-checks.

### B. Numbers in the write-ups or manuscript with no traceable file (not in the table)

- Tier 1: "peak memory 966 to 971 MB in 123 of 126 builds; smallest chunk (67 kb) 796 to 873 MB" (the JSON keeps only the per-chunking maximum; N-C088 gives 968 to 969); loci at 20.275 to 20.300 and 20.725 to 20.750 Mb, random sets 08, 10, 14, 17 shifts of -51 to -74 nodes and +102 to +155 bp; "3 SVs reported at shifted positions".
- Pilot: the 3 missed SVs are 130 to 156 bp insertions at 20,742,472 vs 20,742,477, 41 kb from a cut; haplotype lengths 1,001,586 to 1,001,742 bp (contig lengths exist only in the TSV path columns, not read).
- Tier 2: share of truvari errors in duplicated blocks (0.92 to 0.95), the 100 kb bins and "17% / 28%" of the region; the near-cut locus at about 20.657 Mb and "88 of 111 near-cut errors at 20,583,159" (manuscript says "46 of their 56 across the three values of N"; the two counts differ and neither is in a file); first-pass graph sizes; "wfmash 99.8% identity"; haplotype lengths and sample draw; haploblocks.org cluster statistics (5,096 haplotypes, 3 to 1,002 clusters, median about 120; external); the "2.6 times / 5 times compute" is computed (N-C030, N-C031) but "1.3 to 1.5 times at N = 5 to 10" for 3 chunks is only partly covered (N-C071 to N-C073 cover N=4).
- Tier 3: truth-set callable shares and call counts; 990 nested sites over about 700 kb, a 20 kb top-level bubble at chr17:46.49 Mb, VCF record counts 880 vs 1,800; "-a 100000 changes in-SD recall by about 0.005 at most" (Tier 5 text); 46 of 99 false positives near a cut at N=40; per-build GRCh38 length claims for the bug table beyond tier2.json.
- Tier 4: monolithic arm at N=20 "killed (exit 137) after 63 minutes" and N=40 "runner stopped after 5 hours" (files record only `missing: ["chunk_0001"]` and zero cost, N-C485, N-C497); "builds ran up to 20 at a time"; haplotype eligibility counts (212 samples); GIAB benchmark coverage "about 70% of 22q11.2"; per-hap HG002 hard-region values for rep2 are in the file but the write-up reports rep1 only.
- Tier 5: 61 and 24 paralog pairs, 53 and 23 already split, cut coordinates (18,684,562 and 21,150,815; 46,436,202): sourced from `docs/results/tier5/*.tsv`, which I did not read (outside the file list); mean per-path revisit share is an unweighted mean of the per-path values because the cuts JSON has no path lengths (N-C591 etc.), so 0.0015 / 0.029 are reproduced only under that definition.
- Manuscript: Figure data sources not re-derived here (figures 1 to 5 use the same files); sections 2.x method statements (tool versions, minimap2 2.28 vs mappy 2.31, GIAB v3.3 track) are methods, not results, and have no N-ids.

### C. Results resting on a single replicate (or one of two missing)

- Pilot (RECOMBINATION_CHUNKS.md): one build per layout, one region.
- Tier 1: shift50, shift100 and the 20 random cut sets are 1 run each (N-C075 to N-C087). Main chunkings have 3 replicates.
- Tier 2/3 scaling: 2 to 3 builds per N and layout; the 10-chunk layout hotspots50 only in these.
- Tier 3 E4 (10 Mb): 1 replicate (N-C381 to N-C413); no truth scores with -a 10000.
- Tier 3 E5 (-p 98, all of N-C298 to N-C309, N-C336 to N-C341, N-C442, N-C443): 1 replicate. Tier 4 hard runs repeat -p 98 with 2 replicates.
- Tier 3 seqwish -B reruns: single reruns of seqwish on saved alignments (N-C089 to N-C096).
- Tier 4 arm (E6): 1 run per N and layout (N-C447 to N-C509); chunked-only comparison at N=20 and 40; HG002 hap-level numbers come from that single run.
- Tier 4 hard and Tier 5: 2 replicates, but `ctrl` at -p 98 rep2 (22q11.2) lost chunk 9 and was not scored (N-C606, N-C619, N-C621, N-C661), so that sdsplit-vs-ctrl comparison is one pair.
- Recombination map robustness and block compression (N-C239 to N-C246) are single analyses of the haploblocks.org cuts, not replicated builds.
- Scope: Tier 1 to 3 use 2 samples (4 haplotypes) per region; Tier 4 and 5 use 3 samples; one chromosome 21 region plus two duplication loci.

### D. Method notes on how the table was computed

- Path revisit shares are pooled sums of `revisit_bp` / `path_bp` over all paths including GRCh38, as in `scripts/make_paper_figures.py`.
- "rep1 / rep2" cells show the replicates in file order; "-" means the graph was not scored. Slashes inside bracketed key paths mean "either of".
- Bundled check cells (`## Write-up / manuscript number vs file value`) compare the number as typed in the write-up with the file; a MISMATCH there is the source for section A above.
- Hashes recorded at the time of the run; if any hash changes, re-run the script and re-read the rows.
