# Evidence ledger for the manuscript

The only source of facts for `manuscript.src.md`. Built 2026-12-13.

## How it works

- `ledger/chunking.py` (N-C ids, pilot to Tier 5), `ledger/calling.py` (N-K ids, E1, E1b, E2, planted variants, held-out and pre-registered genotyping) and `ledger/frontier.py` (N-F ids, E3, E3c, E4, E2b, E6) read the committed result files in `docs/results/`, compute every value in code and print one row per number with its source file and JSON key path, plus the SHA-256 of every file read. Run them from the repository root.
- `ledger/chunking.md`, `ledger/calling.md` and `ledger/frontier.md` hold each script's printed table, the claims (C-ids) with the strongest verb the evidence allows, and the open issues.
- `ledger/tables.py` builds Tables 2-7 (`tables.md`) from the same printed values; no table cell is typed by hand.
- `check_numbers.py` lists every number in the manuscript's Background, Results, Discussion and Conclusions that matches no ledger value. On 2026-12-13 the list held only parameters, coordinates, years and values that are rounded or rescaled ledger values (0.457 from 0.4569, 12.5 and 4.4 Mb from 12.46 and 4.37, 11.5%, 7.7%, 2.3% and 6.4% from shares, 114 kb from 113.8, 0.007 from 0.0067), plus "232 individuals", which comes from the cited HPRC release 2 preprint.
- `references-verified.md` is the citation ledger: each entry was looked up live on 2026-12-13 (PubMed, bioRxiv, GitHub, Zenodo, NCBI FTP). `number_refs.py` refuses any key not in it and any entry marked NOT FOUND.

## Corrections made when the ledger was built

Values that earlier write-ups or the 2026-11-28 draft quoted differently from the files. The manuscript uses the file value.

| Topic | Earlier text | File value | Ledger |
|---|---|---|---|
| seqwish `-B 10M` vs numeric, 22q11.2 node sequence | 12.3 vs 4.3 Mb | 12.46 vs 4.37 Mb | N-C089-N-C091 |
| 22q11.2 monolithic `-p 98` outside-SD recall | 0.003 | 0.0015 | chunking.md 3 |
| 17q21.31 monolithic GRCh38 path revisit, Tier 3 | 11% | 13.4% at `-p 90`, 11.2% at `-p 98` | N-C342, N-C346 |
| Arm path revisit "0.1% or less" | all N | N = 6 only; 0.50-0.53% at N = 20 and 40 | N-C456, N-C496, N-C508 |
| Arm SV calls differing from monolithic | 25-40 of 1,700 | 4, 25, 29 | N-C510 |
| PanGenie coverage peak at 1, test 1 | 5 of 5 logged people | 8 of 11 once rep3 logs are counted | calling.md A1 |
| Released VCF in-SD F1 | quoted without filter label | `-a 10000` values; every-record values differ (0.696, 0.644, 0.822, 0.913, 0.819) | N-K001-N-K015 |
| E1b 22q11.2 recall | 0.94 and 0.985 used interchangeably | 0.940 before and 0.985 after the strand fix | N-K034, N-K040 |
| E3 arm table | F median 0.954; M `-p 98` mean 0.953 | 0.953; 0.952 | N-F029, N-F032 |

## Open issues that block "ready for submission"

1. Venue and format not confirmed. The journal's author pages are not reachable from the build environment; the 250-word structured abstract and section order follow third-party summaries of Genome Biology's Research article format.
2. `[MISSING]` items in the manuscript: affiliations and corresponding author, stdpopsim citation, archived release DOI, AI-use statement wording, competing interests, funding, author contributions, other acknowledgements, Additional file 1.
3. Citations are verified on title, first author, year and venue, but support was checked per abstract or metadata for most entries. The HPRC release 2 claims (partition-and-lace construction; no accuracy benchmark of the PGGB graph) rest on the project's reading notes (`pangenome/research-plan/HPRC2_READING.md` in the project files) and should be re-checked against the preprint's text before submission.
4. Untraced numbers kept out of the manuscript: Tier 5 pair counts, near-cut error counts, the 141 kb SMN inverted block, the Tier 4 monolithic failure reason at N = 20 and 40, E6 RC-path lengths, test-2 PanGenie coverage peaks (test 2 QC rests on concordance), the `frontier_e3c_pathwalk_compare.json` derivation file (E3c values recomputed from raw files instead). See each part's OPEN ISSUES.
5. Single-replicate results named in the text: pilot, Tier 1 random sets, 10 Mb chunk sizes, the 31 Mb arm, E3 arms (one spot-check replicate), E3c, E4, planted variants, E2b.
6. Figures: the draft points to README Figures 1 and 2; Figure 2c does not yet show test 1.
