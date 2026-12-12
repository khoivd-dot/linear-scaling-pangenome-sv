# Frontier E3: can an orthology filter on the alignments reduce paralog collapse without chunking?

**Status: FROZEN pre-registration, approved by Khoa 2026-12-12 20:33 UTC.** From here only "Results" and
"Deviations" are added. Two advisor reviews (2026-12-11 and 2026-12-12) are folded in (see "Review log").
The three runs of "How it runs" ran from the commit that froze this file; results added 2026-12-12.

This replaces E3 as written in [FRONTIER_PLAN.md](FRONTIER_PLAN.md) section 3. Two things found since
that plan was written change the question.

## 1. Why the plan's E3 needs rewriting

**In 22q11.2 the chunk advantage disappears with a different caller.** E3 was meant to explain why
chunked graphs beat monolithic ones inside SDs. E1 ([FRONTIER_E1.md](FRONTIER_E1.md)) has since called
the same monolithic graphs by walking each haplotype's path, and the gap closes at every setting tried:

| 22q11.2, in-SD F1 | vg deconstruct, monolithic | path-walk, monolithic | vg deconstruct, chunked |
|---|---|---|---|
| `-p 98 -k 47` | 0.868 | 0.942 | 0.946 |
| `-p 98 -k 311` | 0.808 | 0.945 | 0.950 |
| `-p 95 -k 79` | 0.812 | 0.947 | 0.946 |

The remaining differences (0.005 or less) sit inside the replicate noise we measured for PGGB (up to
0.015 F1). So, called by path-walk, the monolithic graphs score as well as the chunked ones; that does
not make the graphs identical (Tier 2 found chunked against monolithic truvari F1 of 0.87-0.88 in these
regions). These E1 numbers come from 3 people (HG00673, HG00733, HG002). Arms 3 to 5 of the old E3
(zero-overlap chunks, a masked paralog, padding) were built to explain a scoring advantage that, in
22q11.2, a better caller removes.

**The plan's arm 2 is already PGGB's default.** Arm 2 was "a monolithic graph with the PAF filtered to
one mapping per segment per target haplotype". The pinned image
(`ghcr.io/pangenome/pggb@sha256:44f3563c...`, pggb commit 4225c6c) sets `n_mappings=1` and passes
`-n 1` to wfmash, whose help text reads "number of mappings to retain for each query/reference pair".
Each of our haplotypes is one sequence per locus, so the monolithic builds already keep one mapping per
segment per target haplotype. A synthetic check with pggb's own mapping parameters (`-s 10000 -l 50000
-k 19 -H 0.001 --hg-filter-ani-diff 30`, merged mappings) confirms it: two 340 kb haplotypes, each
carrying two copies of an 80 kb block that differ by 1%, gave only the collinear mapping with `-n 1`
and added both 80 kb cross-copy mappings with `-n 2`, at `-p 95` and at `-p 98`. Running arm 2 would
re-run the baseline. (Copies shorter than the 50 kb block length are dropped by `-l` whatever `-n` is.)

**What is still broken.** One case resists every caller. At 17q21.31 with `-p 95 -k 79` (the `-p`/`-k`
of HPRC release 2's earlier p95-k79 PGGB build), in-SD F1 stays low:

| 17q21.31, in-SD F1 (precision) | vg deconstruct, mono | path-walk `--refill-ends`, mono | vg deconstruct, chunked |
|---|---|---|---|
| `-p 98 -k 47` | 0.789 (0.752) | 0.976 (0.973) | 0.917 (0.963) |
| `-p 98 -k 311` | 0.852 (0.856) | 0.973 (0.964) | 0.932 (0.969) |
| `-p 95 -k 79` | 0.647 (0.528) | 0.716 (0.606) | 0.734 (0.642) |

Precision falls to 0.53-0.64 with every caller, chunked graphs included, which points at paralog
copies merged during construction. `--refill-ends` was designed on this locus (E1), so the 0.97 values
are not an independent test; it is used here as a fixed, already-written caller. The genes at this
locus (MAPT, KANSL1, CRHR1) are the ones behind Koolen-de Vries syndrome and the H1/H2 associations with
Parkinson's disease and progressive supranuclear palsy. HPRC's released p95-k79 VCF (an earlier,
laced build, not our graph) also scores low there: in-SD F1 0.616, precision 0.565
([FRONTIER_E2.md](FRONTIER_E2.md), `vcfbub -a 10000`). Whether it has the same cause is not tested.

Tier 5 ([TIER5.md](TIER5.md)) adds one reason not to fix this with cuts: at `-p 98`, one extra cut
between paralogous copies in a chunked build (sdsplit against windows0) dropped in-SD recall from
0.876 to 0.541, and the graph held 110-114 kb more sequence, which Tier 5 reads as sequence no longer
aligned to its truth copy.

## 2. Question

When a monolithic PGGB graph merges paralogous copies, do the merges come from cross-copy alignments
that wfmash's one-mapping filter lets through, and does removing those alignments before seqwish reduce
the merging, without chunking?

The intervention is a filter on the alignment PAF, applied between wfmash and seqwish (pggb `-a`).
It keeps the build monolithic, so it is a different approach from both our reference-projected chunks
and HPRC release 2's impg partitioning.

## 3. Design

**Loci and settings.** 17q21.31 (chr17:45.4-46.6 Mb) and 22q11.2 (chr22:18.6-21.5 Mb), the Tier 4
regions. Primary setting `-p 95 -k 79`; secondary `-p 98 -k 311` (the `-p`/`-k` of HPRC release 2's
two PGGB builds); `-s 10000` as in Tier 4. Two diagnostic builds, 17q21.31 only, separate `-p` from
`-k`: `-p 95 -k 311` and `-p 98 -k 79` (arm M only). They reuse the `-p 95` and `-p 98` PAFs, since
`-k` acts only in seqwish.

**Panel.** The 20 release 2 people of `haps_heldout.tsv` (40 haplotypes) plus GRCh38, for both loci.
HG002 and HG00733 are not in it, and of E1's three people only HG00673 is. 17q21.31 needs a new
table, `haps_e3.tsv`: the same people, one contig per haplotype covering the region, chosen by the same
rule as `haps_heldout.tsv`. A person with a haplotype that has no single covering contig is replaced as
a whole by the next person of the seeded draw in `select_samples.py`, and the replacements are listed.
Each 17q21.31 haplotype is labelled H1 or H2 from its alignment orientation over the inversion. All
replacements and labels are fixed before any graph is built.

**Arms.** All arms of one locus and setting share **one** wfmash run. pggb is run once to produce the
alignment PAF (`*.alignments.wfmash.paf`); every arm then runs pggb `-a <PAF>` with identical
settings. This removes wfmash run-to-run noise from the comparison.

| Arm | PAF given to seqwish |
|---|---|
| M | unfiltered (the baseline monolithic graph) |
| F | positional orthology filter: drop a record when the GRCh38 positions of its query midpoint and of the target base aligned to that midpoint (read from the record's CIGAR) differ by more than D = 100 kb. Each haplotype's positions are projected through its strand-aware minimap2 chain to GRCh38 (`project_chunks.projector`, the projection the chunked builds use). Records touching GRCh38 use the GRCh38 coordinate directly. A record whose query midpoint or aligned target base has no projection (outside the chain, for example extra LCR22A copies or the H2 inverted segment if the chain misses it) is kept, and its bp are reported |
| R | reciprocal-best filter: for each pair of sequences, keep a record only if no other record of that pair overlapping at least 50% of its query interval, or at least 50% of its target interval, has more matching bases. Ties keep both |
| C | chunked windows0, built as in Tier 4 (reference arm, its own wfmash runs) |

D = 100 kb is set now. D = 25 kb and D = 400 kb (about one windows0 chunk) are run as sensitivity
builds for arm F at 17q21.31 primary only, and do not enter the rules.

**Calling and scoring.** Primary caller: path-walk with `--refill-ends`
(`pipeline/benchmark/frontier/pathwalk_call.py`, at the commit frozen with this file). Secondary:
`vg deconstruct` + `vcfbub -l 0 -a 10000`. Truth and stratification as in Tier 4: dipcall-style calls
from the HPRC GRCh38 winnowmap alignments (`tier3/truth_calls.py`), SDs from GIAB v3.3 segdups. Every
scored haplotype is in the graph (this measures how faithfully the graph and caller represent known
haplotypes, not genotyping from reads).

**Circularity and its checks.** The truth and arm F both rest on aligning each haplotype to GRCh38, so a
gain in F could be agreement with that alignment rather than a better graph. Two checks, neither fully
independent:

1. *Planted variants.* The FRONTIER_VALIDATION planting (stage `frontier-plant`: 500 variants, 400
   SNVs, 80 indels and 20 SVs, at sites whose 401 bp context is identical to a GRCh38 paralog) is
   repeated on 17q21.31 for arms M and F at the primary setting, scored with path-walk. Each planted
   variant's copy is set by the haplotype's own minimap2 asm5 alignment, the same kind of alignment F
   projects through, so this guards against errors in the winnowmap truth, not against F's own
   assumption.
2. *Alignment-free.* Per-haplotype self-revisit share (how much of each haplotype's path re-uses its own
   nodes) for M and F. Merged paralogs show up as revisits without any reference. Rule 6 below.

**Descriptive counts (no rule attached).** For each locus and setting: aligned bp in the unfiltered PAF
whose projected midpoints differ by more than 100 kb ("off-diagonal bp"); bp in records with no
projection; graph length and GRCh38 path revisits, on both the seqwish GFA and the final GFA (smoothxg
can merge again what seqwish kept apart); F minus M reported separately for H1 and H2 haplotypes.

**Replicates.** One build per arm, plus a second run for arms M and F at 17q21.31 primary as a
spot check. Tier 1-4 replicates measure PGGB noise (up to 0.015 F1), not biological variance. wfmash itself
gives the same records on a rerun (checked locally on GRCh38 plus one H1 and one H2 haplotype: the two PAFs
differ only in line order), so the spot check measures the noise of seqwish, smoothxg and odgi, not of wfmash.

## 4. Rules (set before any build)

Unit: haplotype. Statistic: paired difference F minus M in in-SD F1, path-walk caller. Interval: 95%
bootstrap of the median of those differences (10,000 resamples, seed 42, resampling people so both
haplotypes move together). The interval of the mean is reported too.

Before freezing (a go/no-go that looks at inputs, not outcomes):
- A wfmash-only run on the 17q21.31 primary panel counts off-diagonal bp. If they are under 1% of
  aligned bp, F cannot change the graph, and the draft goes back to Khoa for redesign.
- At least 10 of the 20 people have assembly truth at each locus. If fewer, the draft goes back to
  Khoa.

QC gate, checked before any variant is scored: F's drops are re-projected through a second, independent
alignment, HPRC release 2's minigraph-cactus chains of each assembly against GRCh38 (every chain on the
contig, either strand; a position covered by two chains or none has no projection;
`frontier/e3_mcproj.py`). Of F's dropped bp at 17q21.31 with both ends projected this way, at least 90%
must also be more than D apart. If not, F is throwing away alignments the second projection calls
orthologous, and there is no claim. The share of F's *kept* bp that the second projection calls
off-diagonal is reported as the cross-copy alignment F misses.

Primary claim: **"a positional orthology filter reduces paralog collapse at 17q21.31 with `-p 95 -k 79`
without chunking."** It survives only if the QC gate passes and all six hold:

1. median in-SD F1 gain (F minus M) at 17q21.31, primary setting, is at least 0.05;
2. the 95% interval of that median lies above zero;
3. the spot-check replicate's median gain is at least 0.035 (0.05 minus the 0.015 noise);
4. on planted variants (at least 200 accepted at 17q21.31, otherwise inconclusive and no claim), F's
   wrong-copy count is at most M's plus 5;
5. the median paired difference F minus M is at least -0.015 both outside SDs at 17q21.31 and inside
   SDs at 22q11.2, primary setting;
6. alignment-free: F lowers the haplotype's self-revisit share in the final graph for more than half of
   the 17q21.31 haplotypes, and the median paired change is below zero.

A stronger statement, "F closes most of the gap", is made only if F also recovers at least half the
in-SD F1 gap between M at `-p 95 -k 79` and M at `-p 98 -k 311` on the same panel.

If 1-3 hold and 4 or 6 fails, the result is reported as "agrees better with alignment-based truth", not
as a reduction in collapse. If 1-4 and 6 hold and 5 fails, it is reported as a trade-off, not a claim.
Rules 1-3 use the median over 40 haplotypes, 36 of them H1. A gain seen only in H2 (H2 median at least
0.05, H1 median below it) is reported as an H2-only effect and is never the panel's claim. Arm R and
the `-p 98 -k 311` setting are secondary: reported in full, no claim.

## 5. What each outcome would mean

- **F works:** the collapse comes largely from cross-copy alignments. A PAF filter is a cheap patch for
  anyone building PGGB graphs of SD loci, and an upstream suggestion (wfmash or pggb) once Khoa agrees.
- **F fails and the `-k` diagnostic points at seqwish:** if M at `-p 98 -k 79` has in-SD F1 within 0.05
  of M at `-p 95 -k 79`, while M at `-p 95 -k 311` is within 0.05 of M at `-p 98 -k 311`, the merges
  come from short matches, not cross-copy alignments. The next step would be a `-k` floor for SD loci.
- **F fails and the `-p` diagnostic points at mapping:** the opposite pattern (`-p 95 -k 311` low,
  `-p 98 -k 79` high) means wfmash at 95% lets the copies align and D = 100 kb does not catch them; the
  sensitivity builds show whether a smaller D would. Reported as a negative; E5 (the paralog cut rule)
  stays closed.
- **Mixed diagnostics:** reported as found, with no mechanism claimed.

## 6. Cost and limits

wfmash runs: 4 shared (2 loci x 2 settings), 1 spot check, about 8 for arm C's chunks, 1 go/no-go,
and the planted pair. seqwish-to-final builds: 16 (2 loci x 2 settings x M, F, R, C), 2 diagnostic,
2 D-sensitivity, 1 spot check and 2 planted, each a few Mb of sequence. Roughly 25-30 runner-hours on
free public-repo runners (the fork is public since 2026-12-11; the repository's visibility is checked
again at dispatch). Claude usage is the real budget: one implementation pass, one advisor review of the
frozen draft, one of the results.

Out of scope here, deferred: FastGA or sweepga as aligners (not in the pinned image; would need vetting
first, so FRONTIER_PLAN's "E3 arm 6 covers it" no longer holds); genotyping from reads; the other three
clinical loci; any comparison with HPRC's impg partition graph.

## 7. Before freezing

- [x] Advisor review of the first draft (Opus, 2026-12-11), fixes applied.
- [x] `haps_e3.tsv` built (`frontier/select_e3.py`, 2026-12-12): all 40 haplotypes have a chain covering 17q21.31,
      so there are no replacements.
- [x] Truth availability: all 20 people have both HPRC winnowmap GRCh38 BAMs and indexes (HTTP check,
      2026-12-12), so QC gate 2 can only fail on callable coverage, which is known after the truth job.
- [x] H1/H2 labels, without building graphs (`frontier/e3_labels.py`, 2026-12-12,
      [`tier4/haps_e3_labels.tsv`](../pipeline/benchmark/tier4/haps_e3_labels.tsv)): 36 H1, 4 H2. A haplotype is H2
      when more of MAPT (GRCh38 chr17:45,894,527-46,028,334) aligns to its contig on the opposite strand than on the
      same strand in its HPRC minigraph-cactus chain. All 40 are unambiguous: the four H2 haplotypes (HG00344#2,
      HG01433#1, NA20503#2, NA20809#2) have about 132 kb of MAPT on the opposite strand and none on the same strand.
- [x] Go/no-go wfmash-only run (approved by Khoa 2026-12-12; run 49006507210, stage `frontier-e3-gonogo`,
      [`frontier_e3_gonogo_rep1.json`](frontier_runs/frontier_e3_gonogo_rep1.json)): **go**. See below.
- [x] Filter scripts written with unit tests (synthetic PAF with a planted cross-copy record and an
      unprojectable record): `frontier/e3_paf_filter.py` (arms F and R), `tests/test_e3.py`.
- [x] Workflow stage `tier4-e3` and analysis script `frontier/e3_analyse.py` (see "How it runs").
- [x] Second advisor pass (2026-12-12; Fable was asked for, refused for missing usage credits, so Opus ran it),
      fixes applied. See "Review log".
- [x] Khoa approves (2026-12-12 20:33 UTC).

## Go/no-go result (2026-12-12)

pggb's own wfmash mapping and alignment passes at `-p 95 -s 10000` on GRCh38 plus the 40 haplotypes of 17q21.31
(no seqwish, no graph) gave 5,392 alignment records covering 2.217 Gb of query span. Projected through each
haplotype's minimap2 chain to GRCh38:

| | aligned bp | off-diagonal at D = 25 kb | at D = 100 kb | at D = 400 kb | no projection |
|---|---:|---:|---:|---:|---:|
| all records | 2,216,934,357 | 6.63% | **6.63%** | 2.55% | 10.48% |
| haplotype to haplotype | 2,115,667,524 | 6.61% | 6.61% | 2.55% | 10.78% |
| GRCh38 to haplotype | 101,266,833 | 6.91% | 6.91% | 2.46% | 4.09% |

1,576 records are off-diagonal at 100 kb (696 at 400 kb). The rule was "under 1% at D = 100 kb means redesign";
6.6% is well above it, so E3 goes ahead to the remaining pre-freeze steps. Three things to keep in mind:

- No record falls between 25 and 100 kb apart, so D = 25 kb and D = 100 kb will filter the same records here.
- The largest off-diagonal pairs carry about 260 kb each, and 58-80% of that joins positions more than 400 kb
  apart on GRCh38, the spacing of the large duplication blocks here, so they are not edge effects of the projection.
- 10.5% of aligned bp has no projection (long insertions relative to GRCh38, including inverted H2 sequence where
  the chain does not cover it). Arm F keeps those records, so they stay in the graph either way.

This counts candidate cross-copy alignments; it does not show that they cause the merging. That is what the
arms test.

Since the labels exist, one more input-level fact: 19 of the 20 largest off-diagonal pairs involve one of the four
H2 haplotypes, and they carry 95% of those pairs' off-diagonal bp. Cross-copy alignment at 17q21.31 is
concentrated in H2, so F's effect may be too. A merge joins two paths, so an H2-H1 cross-copy alignment can also
damage the H1 haplotype's path, but the rules use the median over 40 haplotypes, of which 36 are H1. The H1 and
H2 medians are reported for every arm.

Local check of the corrected test on GRCh38 plus NA20905#2 (H1) and NA20503#2 (H2), the case behind the
largest pairs: the CIGAR-aligned positions call the same 741 kb off-diagonal as the midpoints did (8.7% of
8.5 Mb), and the minigraph-cactus projection confirms all of it. It also calls 12.5% of the bp F keeps
off-diagonal: most of the H2 slice's first 800 kb has no projection through its minimap2 chain (it holds an
inverted copy of GRCh38 chr17:46.57-47.07 Mb, just past the region), so F keeps those records. F is therefore
a partial filter on H2 haplotypes. The full run reports this share per locus.

## How it runs

Stage `tier4-e3` of `.github/workflows/experiment.yml`, three dispatches from the frozen commit:

| Dispatch | `pggb` | `rep` | What it builds |
|---|---|---|---|
| primary | `p95k79` | `1` | both loci: M, F, R, C (`windows0`); 17q21.31 also F25k, F400k, M at `-k 311`; planted M and F |
| secondary | `p98k311` | `1` | both loci: M, F, R, C; 17q21.31 also M at `-k 79` |
| spot check | `p95k79` | `spot1` | 17q21.31 only: M and F from a second wfmash run |

- `e3-paf` (one job per locus): the monolithic input (GRCh38 plus 40 haplotypes), pggb 4225c6c's own two wfmash
  passes (`frontier/e3_paf.sh`), each haplotype against the GRCh38 slice with minimap2 asm5 for the projection,
  the off-diagonal counts and the filtered PAFs with their stats.
- `t4-build`: every PAF arm is pggb `-a <arm>.paf` on the exact FASTA the PAF was made from (`-A` keeps the
  seqwish GFA, whose length and path revisits are recorded before smoothxg); arm C is the Tier 4 chunked build.
- `t4-graph`: path-walk `--refill-ends` (always on for E3) and `vg deconstruct` + vcfbub at `-a 100000` and
  `-a 10000`, truvari per haplotype against the dipcall-style truth of all 20 people, split by GIAB v3.3 segdups.
- `e3-plant-paf`, `e3-plant-call` (primary dispatch only): 500 variants planted with seed 1, the planted input's own
  shared PAF, arms M and F, path-walk calls.
- `t4-summary`: `tier4/summarize.py`, then `frontier/e3_analyse.py`, which computes the paired F minus M
  differences, the bootstrap intervals, the five rules and the verdict. Summaries are committed to
  `docs/tier4_runs/tier4_e3_n40_<pggb>_rep<rep>.json` and `docs/frontier_runs/frontier_e3_*.json`. The rules need
  all three dispatches, so the final verdict is recomputed with `e3_analyse.py` from the three committed summaries
  and the planted result once the last one lands.

## Review log

2026-12-11, Opus advisor on the first draft. Must-fix items applied: the planted check was misdescribed
(500 = 400 SNVs, 80 indels, 20 SVs) and shares F's alignment assumption, so an alignment-free
revisit check was added; F now says what happens to records without a projection and reports H1/H2
separately; the QC gate now covers haplotype-to-haplotype records; HG002 was removed (not in the
panel); "fixes" became "reduces", with a half-gap rule for any stronger statement and a spot-check
rule; the released p95-k79 graph is no longer equated with ours. Should-fix items applied: the
synthetic check rerun with pggb's own mapping parameters; non-inferiority margin set to the 0.015
noise; planted-count floor and tolerance; seqwish-GFA metrics; arm R defined; whole-person replacement;
outcome definitions; costs recounted.

2026-12-12, second advisor pass on the full draft, code and workflow (Fable 5.2 requested; the account has no
Fable usage credits, so Opus ran it). Must-fix items applied: the old QC gate was met by construction (it
counted only kept records) and is replaced by the minigraph-cactus re-projection; F compared the two interval
midpoints, which are not aligned to each other when a record carries a net insertion, and now projects the query
midpoint and the target base the CIGAR aligns to it; rule 2 now bootstraps the median, matching rule 1, and an
H2-only gain is defined in advance; an alignment-free rule (6) was added so that "reduces collapse" does not rest
on GRCh38 alignment alone. Also applied: the spot check is described as build noise, since wfmash reruns give the
same records.

## Results

Runs 49022966323 (`p95k79`, rep 1), 49022976420 (`p98k311`, rep 1) and 49022986734 (`p95k79`, spot check),
all from the frozen commit 5318a8e, all jobs successful. Summaries:
[`tier4_e3_n40_p95k79_rep1.json`](tier4_runs/tier4_e3_n40_p95k79_rep1.json),
[`tier4_e3_n40_p98k311_rep1.json`](tier4_runs/tier4_e3_n40_p98k311_rep1.json),
[`tier4_e3_n40_p95k79_repspot1.json`](tier4_runs/tier4_e3_n40_p95k79_repspot1.json); analysis
[`frontier_e3_p95k79_rep1.json`](frontier_runs/frontier_e3_p95k79_rep1.json) and planted variants
[`frontier_e3_plant_rep1.json`](frontier_runs/frontier_e3_plant_rep1.json). The run's own analysis already had the
other two summaries and the planted result; rerunning `e3_analyse.py` locally on the committed files gives the
same rules and verdict.

**Verdict: claim dropped.** A positional orthology filter does not measurably improve in-SD calling at 17q21.31
with `-p 95 -k 79`. It does remove cross-copy alignments and lowers self-revisits, but the calls barely change.

| Check (17q21.31, `-p 95 -k 79`, path-walk `--refill-ends`) | Result | Rule | Holds |
|---|---|---|---|
| QC gate: F's dropped bp confirmed off-diagonal by the minigraph-cactus chains | 99.6% (of the 58.5 of 146.9 Mb the chains project) | >= 90% | yes |
| 1. median in-SD F1 gain F minus M (n = 40) | **+0.0043** | >= 0.05 | **no** |
| 2. 95% interval of that median | [+0.0016, +0.0054] | above 0 | yes |
| 3. spot-check median gain | +0.0062 | >= 0.035 | **no** |
| 4. planted variants, wrong copy (500 accepted) | M 1, F 1 (right copy 489 each, missed 10 each) | F <= M + 5 | yes |
| 5. median F minus M outside SDs at 17q21.31 / inside SDs at 22q11.2 | +0.0022 / +0.0020 | >= -0.015 | yes |
| 6. self-revisit share lower in F | 40 of 40 haplotypes, median change -0.032 | > half, median < 0 | yes |

The gain is small for H1 and H2 alike (median +0.0039 and +0.0046), so there is no H2-only effect. "Closes most
of the gap" is not met: the median paired gap between M at `-p 98 -k 311` and M at `-p 95 -k 79` is only 0.0094
(the mean gap is 0.104, carried by the collapsed haplotypes below); F's 0.0043 is a little under half of it,
and the stronger statement needed rules 1-6 to hold first.

**Why the median barely moves: a third of the haplotypes collapse, and F does not rescue them.** At
`-p 95 -k 79`, 13 of the 40 haplotypes have in-SD F1 below 0.8 (0.60-0.65) in arm M; the other 27 sit near 0.95.
All 13 are H1. The same 13 stay below 0.8 in F, R and M at `-k 311`. At `-p 98`, with either `-k`, only one
(HG00232#1, 0.77) does.

| 17q21.31 in-SD F1, path-walk | median | mean | haplotypes below 0.8 |
|---|---:|---:|---:|
| M, `-p 95 -k 79` | 0.951 | 0.845 | 13 |
| F, `-p 95 -k 79` | 0.954 | 0.849 | 13 |
| R, `-p 95 -k 79` | 0.961 | 0.854 | 13 |
| M, `-p 95 -k 311` (diagnostic) | 0.940 | 0.871 | 13 |
| M, `-p 98 -k 79` (diagnostic) | 0.967 | 0.953 | 1 |
| M, `-p 98 -k 311` | 0.965 | 0.950 | 1 |

The draft chose 17q21.31 because every caller stayed at in-SD F1 0.65-0.73 there in earlier, smaller panels.
With these 40 haplotypes that holds for `vg deconstruct` (M median 0.728) but not for path-walk, whose median
is 0.951 and whose failures are concentrated in the 13 haplotypes, so a median rule of +0.05 had little room.
On the 13 collapsed haplotypes F's median gain is +0.0019. The pre-registered diagnostic in section 5 did not name
its statistic. Read on medians, every build is within 0.05 of every other, which matches the "short matches
(seqwish)" branch. Read on means or on the count of collapsed haplotypes, `-k 311` at `-p 95` changes nothing
and `-p 98` at `-k 79` fixes 12 of 13, which is the "`-p` points at mapping" branch. We report both and lean
on the second, because the median of 40 haplotypes cannot see a failure that affects 13: this reading is ours,
made after seeing the data. Under it, wfmash at 95% identity lets the 17q21.31 copies align in ways that a
100 kb positional test does not catch: D = 25 kb drops exactly the same records as D = 100 kb, and D = 400 kb
drops fewer (median gain +0.0004).

**What F did to the alignments and the graph.**

| | 17q21.31 | 22q11.2 |
|---|---:|---:|
| aligned bp in the shared PAF | 2.217 Gb | 5.537 Gb |
| off-diagonal at D = 100 kb (CIGAR-aligned positions) | 6.6% | 1.9% |
| no projection through the minimap2 chains (kept by F) | 10.5% | 19.1% |
| dropped by F | 146.9 Mb | 107.6 Mb |
| kept by F but off-diagonal under the minigraph-cactus chains | 3.2% | 1.4% |
| dropped by R | 289.3 Mb | 504.0 Mb |

At 17q21.31, F lowers the median haplotype self-revisit share from 0.166 to 0.134 in the final graph (0.149 to
0.122 in the seqwish graph) and adds 87 kb of graph sequence. H2 haplotypes keep about twice the revisits of H1
in every arm (0.31 in M, 0.27 in F). So F removes some merging, the kind the alignment-free check sees, but not
the merging that costs the 13 collapsed haplotypes their in-SD calls.

**Secondary results (no rules).** `vg deconstruct` with `vcfbub -a 10000`: F minus M at 17q21.31 in-SD median
+0.022 [0.015, 0.036]; M's median is 0.728, and the chunked arm C reaches 0.823. Arm R: path-walk +0.0066 at
17q21.31, -0.0012 at 22q11.2. At 22q11.2, F changes nothing in SDs (+0.0020) and costs 0.0043 outside them.
At `-p 98 -k 311`, F's 17q21.31 in-SD median is 0.958 against M's 0.965.

**Arm C with path-walk did not run as intended.** The path-walk caller made no calls at all on the stitched
chunked graphs (0 true and 0 false positives, both loci), so C has no path-walk result; see "Deviations".

## Deviations

1. **Path-walk on arm C.** The design names path-walk as the primary caller for every arm, but the caller
   produced an empty call set on the stitched windows0 graphs. Path-walk had only been run on monolithic graphs
   before (E1). Arm C is a reference arm outside the rules, so the verdict does not change; C is compared with
   `vg deconstruct` only. The cause was not investigated.
2. **The section 5 diagnostic.** Its statistic was not specified; both readings are reported above, and the
   one we lean on was chosen after seeing the per-haplotype pattern.
