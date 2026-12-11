# Frontier E3: can an orthology filter on the alignments fix paralog collapse without chunking?

**Status: DRAFT pre-registration, 2026-12-11. Not approved, not frozen, nothing has run.** Khoa
approves the final text before any build is dispatched. Until then every number in "Rules" can change;
after approval the file is frozen and only "Results" and "Deviations" are added.

This replaces E3 as written in [FRONTIER_PLAN.md](FRONTIER_PLAN.md) section 3. Two things found since
that plan was written change the question.

## 1. Why the plan's E3 needs rewriting

**The 22q11.2 chunk advantage was a calling effect, not a graph effect.** E3 was meant to explain why
chunked graphs beat monolithic ones inside SDs. E1 ([FRONTIER_E1.md](FRONTIER_E1.md)) has since called
the same monolithic graphs by walking each haplotype's path, and the gap closes at every setting tried:

| 22q11.2, in-SD F1 | vg deconstruct, monolithic | path-walk, monolithic | vg deconstruct, chunked |
|---|---|---|---|
| `-p 98 -k 47` | 0.868 | 0.942 | 0.946 |
| `-p 98 -k 311` | 0.808 | 0.945 | 0.950 |
| `-p 95 -k 79` | 0.812 | 0.947 | 0.946 |

The remaining differences (0.005 or less) sit inside the replicate noise
we measured for PGGB (up to 0.015 F1). So the graphs carry the same information; `vg deconstruct`
reads the looped monolithic graph badly. Arms 3 to 5 of the old E3 (zero-overlap chunks, a masked
paralog, padding) were built to explain a graph-level advantage that, in 22q11.2, is not there.

**The plan's arm 2 is already PGGB's default.** Arm 2 was "a monolithic graph with the PAF filtered to
one mapping per segment per target haplotype". The pinned image
(`ghcr.io/pangenome/pggb@sha256:44f3563c...`, pggb commit 4225c6c) sets `n_mappings=1` and passes
`-n 1` to wfmash, whose help text reads "number of mappings to retain for each query/reference pair".
Each of our haplotypes is one sequence per locus, so the monolithic builds already keep one mapping per
segment per target haplotype. A synthetic check confirms it: two 180 kb haplotypes, each carrying two
copies of a 30 kb block that differ by 1%, mapped with `-s 5000 -p 95 --hg-filter-ani-diff 30 -M`,
gave 36 segment mappings with `-n 1` (all collinear) and 48 with `-n 2` (the extra 12 are the
cross-copy mappings, 6 segments in each direction). Running arm 2 would re-run the baseline.

**What is still broken.** One case resists every caller. At 17q21.31 with `-p 95 -k 79`, the
setting of HPRC release 2's p95-k79 PGGB graph, in-SD F1 stays low:

| 17q21.31, in-SD F1 (precision) | vg deconstruct, mono | path-walk `--refill-ends`, mono | vg deconstruct, chunked |
|---|---|---|---|
| `-p 98 -k 47` | 0.789 (0.752) | 0.976 (0.973) | 0.917 (0.963) |
| `-p 98 -k 311` | 0.852 (0.856) | 0.973 (0.964) | 0.932 (0.969) |
| `-p 95 -k 79` | 0.647 (0.528) | 0.716 (0.606) | 0.734 (0.642) |

Precision falls to 0.53-0.64 with every caller, chunked graphs included, which points at paralog
copies merged during construction. `--refill-ends` was designed on this locus (E1), so the 0.97 values
are not an independent test; it is used here as a fixed, already-written caller. The genes at this
locus (MAPT, KANSL1, CRHR1) are the ones behind Koolen-de Vries syndrome and the H1/H2 associations with
Parkinson's disease and progressive supranuclear palsy, so a construction error there matters to
anyone who uses the released p95-k79 graph.

Tier 5 ([TIER5.md](TIER5.md)) adds one more reason not to fix this with cuts: one extra cut between
paralogous copies at 17q21.31 dropped in-SD recall from 0.876 to 0.541 and left about 110 kb of
sequence unaligned. Position-based cutting removes good alignments together with bad ones.

## 2. Question

When a monolithic PGGB graph merges paralogous copies, do the merges come from cross-copy alignments
that wfmash's one-mapping filter lets through, and does removing those alignments before seqwish fix
the graph, without chunking?

The intervention is a filter on the alignment PAF, applied between wfmash and seqwish (pggb `-a`).
It keeps the build monolithic, so it is a different approach from both our reference-projected chunks
and HPRC release 2's impg partitioning.

## 3. Design

**Loci and settings.** 17q21.31 (chr17:45.4-46.6 Mb) and 22q11.2 (chr22:18.6-21.5 Mb), the Tier 4
regions. Primary setting `-p 95 -s 10000 -k 79`; secondary `-p 98 -s 10000 -k 311`. Both match the
HPRC release 2 PGGB builds. Two diagnostic builds, 17q21.31 only, separate `-p` from `-k`:
`-p 95 -k 311` and `-p 98 -k 79` (arm M only).

**Panel.** The 20 release 2 people of `haps_heldout.tsv` (40 haplotypes) plus GRCh38, for both loci.
17q21.31 needs a new table, `haps_e3.tsv`: the same people, one contig per haplotype covering the
region, chosen by the same rule as `haps_heldout.tsv`. A haplotype with no single covering contig (the
H1/H2 inversion makes this more likely here) is replaced by the next person of the seeded draw in
`select_samples.py`. Replacements are made before any graph is built and are listed in the results.

**Arms.** All arms of one locus and setting share **one** wfmash run. pggb is run once to produce the
alignment PAF (`*.alignments.wfmash.paf`); every arm then runs pggb `-a <PAF>` with identical
settings. This removes wfmash run-to-run noise from the comparison.

| Arm | PAF given to seqwish |
|---|---|
| M | unfiltered (the baseline monolithic graph) |
| F | positional orthology filter: drop an alignment record when the GRCh38 positions of its query and target midpoints, projected through each haplotype's collinear chain (`project_chunks.projector`, the same projection the chunked builds use), differ by more than D = 100 kb; records touching GRCh38 itself are judged by their GRCh38 coordinate directly |
| R | reciprocal-best filter: keep a record only if it is the best record (most matching bases) for its query interval against that target sequence and for its target interval against that query sequence |
| C | chunked windows0, built as in Tier 4 (reference arm, its own wfmash runs) |

D = 100 kb is set now. D = 25 kb and D = 400 kb (about one windows0 chunk) are reported as
sensitivity results only and do not enter the rules.

**Calling and scoring.** Primary caller: path-walk with `--refill-ends`
(`pipeline/benchmark/frontier/pathwalk_call.py`, at the commit frozen with this file). Secondary:
`vg deconstruct` + `vcfbub -l 0 -a 10000`. Truth and stratification as in Tier 4: dipcall-style calls
from the HPRC GRCh38 alignments (`tier3/truth_calls.py`), HG002 against GIAB Q100 v5.0q, SDs from GIAB
v3.3 segdups. Every scored haplotype is in the graph (this measures how faithfully the graph and caller
represent known haplotypes, not genotyping from reads).

**Planted-variant check.** The truth and arm F both rest on a collinear alignment to GRCh38, so a
gain in F could be agreement with the truth's own orthology assignment rather than a better graph. To
test this, the FRONTIER_VALIDATION planting (500 paralog-specific SNVs at known positions, stage
`frontier-plant`) is repeated on 17q21.31 for arms M and F at the primary setting. Planted variants
have a known copy independent of any alignment.

**Descriptive counts (no rule attached).** For each locus and setting: aligned bp in the unfiltered PAF
whose projected positions differ by more than 100 kb ("off-diagonal bp"), by `-p`/`-k`; graph length;
GRCh38 path node revisits (`path_revisits.py`).

**Replicates.** One build per arm, plus a second wfmash run for arms M and F at 17q21.31 primary as a
spot check. Tier 1-4 replicates measure PGGB noise (up to 0.015 F1), not biological variance.

## 4. Rules (set before any build)

Unit: haplotype. Statistic: paired difference F minus M in in-SD F1, path-walk caller. Interval: 95%
bootstrap of the mean over people (10,000 resamples, seed 42, resampling people so both haplotypes
move together).

QC gates, checked before any variant is scored:
1. Arm F keeps at least 95% of each haplotype's aligned bp to GRCh38 in the unfiltered PAF. A filter
   that throws away orthologous alignments fails here, not in the scores.
2. At least 10 of the 20 people have assembly truth at each locus. If fewer, the draft goes back to
   Khoa before anything is scored.

Primary claim: **"a positional orthology filter fixes paralog collapse at 17q21.31 with `-p 95 -k 79`
without chunking."** It survives only if all four hold:

1. median in-SD F1 gain (F minus M) at 17q21.31, primary setting, is at least 0.05;
2. the 95% interval of the mean gain excludes zero;
3. on planted variants, F places at least as many in the right copy as M;
4. F does not cost more than 0.01 median F1 outside SDs at 17q21.31, or inside SDs at 22q11.2
   (primary setting).

If 1 and 2 hold and 3 fails, the result is reported as "agrees better with alignment-based truth",
not as a fix. Arm R and the `-p 98 -k 311` setting are secondary: reported in full, no claim.

## 5. What each outcome would mean

- **F works:** the collapse is an alignment-filter problem. A PAF filter is a cheap patch for anyone
  building PGGB graphs of SD loci, and an upstream suggestion (wfmash or pggb) once Khoa agrees.
- **F fails, diagnostic builds show the collapse needs `-k 79`:** the merges come from seqwish's short
  matches inside otherwise-correct alignments, not from cross-copy alignments. The next step would be a
  `-k` floor for SD loci, not a filter.
- **F fails and `-p 95 -k 311` is also bad:** wfmash at 95% identity lets the copies align and the
  filter does not catch them at D = 100 kb (the sensitivity rows show whether a smaller D would). That
  would be reported as a negative and E5 (the paralog cut rule) stays closed.

## 6. Cost and limits

About 8 wfmash runs, 18 seqwish-to-final builds (2 loci x 2 settings x 4 arms, plus 2 diagnostic) and
4 planted builds, each a few hundred MB of sequence: roughly 20-25 runner-hours on free public-repo
runners (the fork is public since 2026-12-11; the repository visibility is checked again at dispatch).
Claude usage is the real budget: one implementation pass, one advisor review of this draft, one of the
results.

Out of scope here, deferred: FastGA or sweepga as aligners (not in the pinned image; would need vetting
first); genotyping from reads; the other three clinical loci; any comparison with HPRC's impg partition
graph.

## 7. Before freezing

- [ ] Advisor review of this draft (Opus), changes recorded below.
- [ ] `haps_e3.tsv` built and the truth-availability count (QC gate 2) known, without building graphs.
- [ ] Filter scripts written with unit tests (synthetic PAF with a planted cross-copy record).
- [ ] Khoa approves.

## Results

Not run.

## Deviations

None yet.
