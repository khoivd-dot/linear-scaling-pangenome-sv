# Revision log

## Round 1 (2026-12-13)

Simulated panel (a self-check by two AI reviewers, not peer review; never to be quoted in the paper or a cover letter). Full reviews: project files `pangenome/paper/REVIEW_A.md` (evidence and rigor) and `REVIEW_B.md` (positioning and clarity).

Scores before revision: A soundness 5, calibration 4, reproducibility 5; B significance 6, positioning 5, clarity 6.

Applied (all MUST-FIX items of both reviewers):
- E3c wording narrowed to "consistent with"; added the deconstruct chunked-vs-monolithic medians for all four E3c cells (new ledger rows N-F159-N-F162, Table 5b) and the 100-haplotype residual under path-walk.
- Deleted "the graph is not the bottleneck; the VCF is"; the 13 collapsed H1 haplotypes are now reported as a graph-level limit in Results and Discussion; circularity of path-walk against alignment-derived truth is stated where the caller is introduced.
- Released-call audit now leads with values as shipped (every record; new ledger rows N-K167-N-K169 for recall) and labels the `-a 10000` values; heading narrowed to two SDs; re-calling claim limited to 22q11.2 (17q21.31 and SMN2 given separately; 7q11.23 and 16p11.2 not re-called).
- E6 `-x auto` sentence rewritten to the pre-set rule (the old wording was false for replicate 2).
- Cut-placement conclusion limited to outside SDs; the 17q21.31 paralog-cut loss stated.
- The held-out "independent review" is now described as an AI model prompted as a sceptical reviewer.
- Pre-registration: four tests, with commit hashes and dates; E4 described as a narrow pass of its primary rule that added nothing beyond the SD annotation; E3 go/no-go marked as checked before the freeze.
- Conditions added: 6.5-6.7% at four haplotypes (1.50 times at 100); `-p 98` revisit shares one replicate; arm revisit 0.11% at N = 6, 0.53% at 40; Table 5 n per row and single builds; untraced "10 to 25%" callable loss removed; monolithic arm failure reason "not recorded".
- Genotyping: comparator named as a deconstruct-derived panel from the same graph; outside-SD cost in the abstract; test-1 cause "most likely"; "two people" for the development comparison; "one change to the index".
- Positioning: search statement with dates and the impg caveat; HPRC release 2 statements limited to what the full-text reading (main text and methods, 2026-12-11) supports; "232 individuals" replaced by the abstract's 460 haplotypes; vg deconstruct's own context-matching option (`-c`, vg v1.71.0 source) acknowledged; path-walk related to dipcall-style calling; impg's memory caveat addressed.
- Ledger-id columns removed from printed tables (ids stay in `ledger/tables.py`).

Not yet applied (SHOULD-FIX or larger):
- Figure plan of Reviewer B (5 main figures with schematics; current draft points to the two README figures).
- Moving toolchain problems to Methods and tier detail to supplementary; Additional file 1.
- Path-walk Methods detail (aligner, chain weights, refill on inversions) marked `[MISSING]`.
- Optional new experiments that would let the wording be stronger (Reviewer A 11a-b): path-walk on the six-haplotype chunked graphs, and replicate E3c builds at 22q11.2 and at `-p 98 -k 311`. Not run; wording was narrowed instead.
- vcfeval sensitivity check for per-haplotype truvari scores (Reviewer A 17).

## Corrections from the code check (2026-12-24)

- Table 5b footnote named the wrong quantity: 0.0079 is the mean absolute difference per haplotype between two monolithic builds, not a difference in median F1 (that is 0.0214). The footnote and the E3c paragraph now also give the median paired difference, 0.0028 (new ledger row N-F163), which is what the table reports for chunked against monolithic graphs (-0.0020 to +0.0023). Chunking stays within build noise, by less than the old text suggested.
- Table 3, truth F1: the column was headed "HG00673, HG00733" but pools HG002 as well. Header corrected, no value changed. For the first two people alone the values are 0.974 instead of 0.976 (N = 6), 0.970 instead of 0.972 (N = 20) and 0.967 instead of 0.969 (N = 40).
