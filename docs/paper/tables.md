**Table 2. Run-to-run variation of PGGB on identical input.**

| Comparison | Difference |
|---|---|
| chr21 1 Mb, 4 haplotypes, three monolithic builds: spread of nodes ; node sequence (bp) | 9 ; 47 |
| chr21 1 Mb, 10 haplotypes, two monolithic builds: nodes ; bp | 87 ; 54 |
| chr21 1 Mb, 20 haplotypes: nodes ; bp | 18 ; 32 |
| chr21 1 Mb, 40 haplotypes: nodes ; bp | 6 ; 68 |
| 22q11.2, 4 haplotypes, `-p 90`: nodes ; bp | 183 ; 167 |
| 17q21.31, 100 haplotypes, `-p 98 -k 311`, monolithic | 205 nodes, 3.2 kb |
| same, monolithic with `-x auto` | 25 nodes, 1.3 kb |
| same, three zero-overlap chunks | 73 nodes, 1.7 kb |
| same, graph edit distance per Mb between replicates: monolithic ; `-x auto` ; chunked | 880 ; 913 ; 300 |

Graph edit distance counts node-boundary edits (pancat) and is not a measure of accuracy.

**Table 3. The 31 Mb chr21 long arm (chr21:15-46 Mb), one build per layout, `-p 90`.**

| Layout | CPU (h) | Longest job (min) | Peak memory of largest job (GB) | CPU-s per Mb per haplotype | Truth F1 (HG00673, HG00733, HG002) | HG002 vs GIAB Q100 F1 (hap1 / hap2) | Seams passed |
|---|---|---|---|---|---|---|---|
| Monolithic, N = 6 | 2.75 | 48.8 | 12.05 | 53.2 | 0.976 | 0.980 / 0.980 | - |
| hotspots1m (29 chunks), N = 6 | 2.88 | 3.4 | 0.97 | 55.7 | 0.976 | 0.980 / 0.980 | 28/28 |
| windows1m (31 chunks), N = 6 | 2.96 | 3.0 | 0.97 | 57.4 | 0.976 | 0.980 / 0.980 | 30/30 |
| hotspots1m, N = 20 | 8.31 | 8.2 | 1.50 | 48.3 | 0.972 | 0.975 / 0.976 | 28/28 |
| hotspots1m, N = 40 | 25.11 | 24.6 | 2.96 | 72.9 | 0.969 | 0.972 / 0.973 | 28/28 |

The monolithic build produced no graph at N = 20 and N = 40 on a 16 GB runner. Truth F1 with `vcfbub -a 100000`; `-a 10000` gives the same values (ledger).

**Table 4. Cost and accuracy at 100 haplotypes of 17q21.31 (E6), `-p 98 -k 311`, two replicates, ratios to the monolithic build.**

| Quantity | `-x auto` | Three chunks |
|---|---|---|
| CPU time | 0.48 and 0.70 | 0.71 and 0.75 |
| Wall time (chunks: longest chunk) | 0.49 and 0.71 | 0.39 and 0.36 |
| Peak memory | 0.98 and 1.00 | 0.39 and 0.39 |
| Graph size | 1.064 and 1.067 | 1.50 and 1.51 |
| Median in-SD F1 change, vg deconstruct (noise band 0.0223) | +0.0030, +0.0269 -> within replicate noise (needs > 0.0446 in both, same sign) | +0.0952, +0.1316 -> beyond noise (needs > 0.0446 in both, same sign) |
| Median in-SD F1 change, path-walk (noise band 0.0054) | -0.0021, +0.0093 -> within replicate noise (needs > 0.0108 in both, same sign) | +0.0095, +0.0135 -> within replicate noise (needs > 0.0108 in both, same sign) |

F1 is scored on the 40 E3 haplotypes inside the 100-haplotype graphs. The noise band is the difference between the two monolithic replicates; a change counts only if it exceeds twice the band in both replicates with the same sign (rule fixed before the runs).

**Table 5. Truth F1 in the SD regions with six haplotypes (HG00673, HG00733, HG002; at 17q21.31 two samples, four haplotypes, are scored). Deconstruct rows: two replicate builds (rep1 / rep2). Path-walk rows: one build.**

| Region, settings, graph, caller | F1, all variants | F1 inside SDs |
|---|---|---|
| 22q11.2, `-p 98 -k 47`, monolithic, deconstruct | 0.944 / 0.943 | 0.869 / 0.868 |
| 22q11.2, `-p 98 -k 47`, windows0, deconstruct | 0.968 / 0.968 | 0.947 / 0.946 |
| 17q21.31, `-p 98 -k 47`, monolithic, deconstruct | 0.857 / 0.854 | 0.789 / 0.785 |
| 17q21.31, `-p 98 -k 47`, windows0, deconstruct | 0.939 / 0.938 | 0.918 / 0.917 |
| 22q11.2, `-p 98 -k 47`, monolithic, path-walk (rep1) |  | 0.942 |
| 22q11.2, `-p 98 -k 311`, monolithic: deconstruct ; path-walk ; windows0 deconstruct |  | 0.808 ; 0.945 ; 0.950 |
| 22q11.2, `-p 95 -k 79`, monolithic: deconstruct ; path-walk ; windows0 deconstruct |  | 0.812 ; 0.947 ; 0.946 |
| 17q21.31, `-p 98 -k 47`, monolithic: plain path-walk ; path-walk `--refill-ends` |  | 0.699 ; 0.976 |

Deconstruct calls filtered with `vcfbub -l 0 -a 10000`. Truth: assembly-derived calls for HG00673 and HG00733, GIAB Q100 v5.0q for HG002 where it has benchmark regions. `--refill-ends` was designed after seeing the 17q21.31 result.

**Table 5b. 40 haplotypes (E3 graphs, one build per arm, post hoc E3c): median per-haplotype in-SD F1, chunked (windows0) vs monolithic.**

| Locus, settings | vg deconstruct: chunked vs monolithic | Path-walk `--refill-ends`: median paired difference, chunked minus monolithic [95% interval over haplotypes] |
|---|---|---|
| 22q11.2, `-p 95 -k 79` | 0.892 vs 0.789 | +0.0023 [+0.0001, +0.0035] |
| 17q21.31, `-p 95 -k 79` | 0.823 vs 0.728 | +0.0023 [-0.0015, +0.0055] |
| 22q11.2, `-p 98 -k 311` | 0.826 vs 0.749 | -0.0020 [-0.0036, +0.0008] |
| 17q21.31, `-p 98 -k 311` | 0.905 vs 0.852 | +0.0021 [-0.0009, +0.0055] |

Path-walk build noise was measured once: two monolithic builds at 17q21.31 `-p 95 -k 79` differed by 0.0079 in in-SD F1 per haplotype on average (mean absolute difference); the median paired difference, the measure used in this table, was 0.0028. The intervals resample haplotypes within one build pair and do not include build-to-build variation.

**Table 6. HPRC release 2 released PGGB calls (`p98-k311`) against assembly-derived truth, HG00673, HG00733 and HG002 (E2, one scoring run).**

| Locus | In-SD F1, as released (every record) | In-SD F1 after `vcfbub -l 0 -a 10000` | In-SD recall after `-a 10000` | F1 outside SDs (`-a 10000`) |
|---|---|---|---|---|
| 22q11.2 | 0.696 | 0.647 | 0.505 | 0.971 |
| SMN1/SMN2 | 0.644 | 0.638 | 0.529 | 0.960 |
| 17q21.31 | 0.822 | 0.710 | 0.637 | 0.955 |
| 7q11.23 | 0.913 | 0.895 | - | 0.953 |
| 16p11.2 | 0.819 | 0.255 | 0.148 | 0.883 |

Path-walk on the released graph (E1b, after the strand fix): 22q11.2 in-SD recall 0.985, F1 0.960; 17q21.31 with `--refill-ends` in-SD recall 0.975, F1 0.955; SMN2 truth variants found 65 of 65 (released VCF after `-a 10000`: 56). 7q11.23 and 16p11.2 were not re-called.

**Table 7. Per-person in-SD genotype-match F1 gain (path-walk panel minus deconstruct panel), pre-registered tests 1 and 2.**

| Test 1 person | Test 1 gain | Test 2 person | Test 2 gain |
|---|---|---|---|
| HG002 | -0.091 | NA12878 | +0.011 |
| NA20870 | +0.084 | NA19468 | +0.123 |
| HG01109 | +0.074 | NA20827 | +0.099 |
| HG00738 | +0.057 | HG00272 | +0.083 |
| HG02984 | +0.054 | HG02293 | +0.080 |
| HG02178 | +0.042 | HG02040 | +0.077 |
| HG00350 | +0.037 | NA18960 | +0.060 |
| HG03654 | +0.023 | HG02622 | +0.044 |
| NA18906 | +0.006 | HG01150 | +0.035 |
| HG02135 | -0.059 | HG03927 | +0.029 |
| HG00320 | -0.073 | HG03804 | +0.008 |
| median | +0.037 | median | +0.060 |
| 95% interval of mean | -0.022 to +0.047 | 95% interval of mean | +0.038 to +0.080 |
| verdict | claim dropped | verdict | claim survives |

Ledger ids: test 1 N-K073-N-K092, test 2 N-K097-N-K112. First row: the GIAB-scored person (HG002 against Q100 v5.0q in test 1; NA12878 against HG001 v4.2.1 in test 2).

