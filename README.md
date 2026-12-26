# Parallel Pangenome Graph Construction (Linear Scaling SV)

[![Tests](https://img.shields.io/badge/tests-888%20passed%2C%2016%20skipped-brightgreen)](tests/)
[![Website](https://img.shields.io/badge/website-live-blue)](https://web-lemon-zeta-40.vercel.app)
[![GitHub Pages](https://img.shields.io/badge/GitHub%20Pages-live-2ea44f)](https://khoivd-dot.github.io/linear-scaling-pangenome-sv/)
[![DNAnexus](https://img.shields.io/badge/DNAnexus-Group11__2026-orange)]()

This repository builds PGGB pangenome graphs in parallel chunks, stitches the chunk graphs back into one graph, and compares the result with a monolithic PGGB build of the same region and haplotypes. On HPRC release 2 assemblies, chunks cut without overlap reproduce every haplotype path of the monolithic graph, and where the cuts fall matters little. In segmental duplications the chunked graphs' `vg deconstruct` calls score closer to assembly-based truth calls than the monolithic graph's do, but calling each haplotype along its own graph path closes that gap on the monolithic graph, and in a pre-registered test on 11 held-out people PanGenie panels built from path-walk calls genotyped 22q11.2 SDs better in all 11.

> **Research question:** Can pangenome graphs be built in parallel chunks and stitched back together while preserving haplotype paths, topology, and variant representation compared to a monolithic build?

Live site: [khoivd-dot.github.io/linear-scaling-pangenome-sv](https://khoivd-dot.github.io/linear-scaling-pangenome-sv/), built from this repository. Other copies: [collaborativebioinformatics.github.io/linear-scaling-pangenome-sv](https://collaborativebioinformatics.github.io/linear-scaling-pangenome-sv/) | [Vercel mirror](https://web-lemon-zeta-40.vercel.app)

Working on this repository with a coding agent? Start with [AGENTS.md](AGENTS.md). Every write-up in `docs/` is indexed in [docs/README.md](docs/README.md).

## Contents

1. [Results at a glance](#results-at-a-glance)
2. [Results figures](#results-figures)
3. [Recent changes](#recent-changes)
4. [Key findings](#key-findings)
5. [Frontier: calling and genotyping inside segmental duplications](#frontier-calling-and-genotyping-inside-segmental-duplications)
6. [Gene benchmark: SMN1/SMN2 and CYP2D6](#gene-benchmark-smn1smn2-and-cyp2d6)
7. [Quick start](#quick-start)
8. [How it works](#how-it-works)
9. [Experiments and reproducibility](#experiments-and-reproducibility)
10. [Web explorer](#web-explorer)
11. [Configuration](#configuration)
12. [DNAnexus](#dnanexus)
13. [Repository structure](#repository-structure)
14. [Current state](#current-state)
15. [Team](#team)
16. [License](#license)

## Results at a glance

SD means segmental duplication, and in-SD F1 is the accuracy of variant calls inside one, from 0 to 1. This table is written by `python3 scripts/readme_glance.py` from the committed result files. "Pre-registered" means the pass rule was fixed before the run.

<!-- glance:start (scripts/readme_glance.py) -->
| Question | Answer | Numbers | Figure | Write-up |
|---|---|---|---|---|
| Do chunk seams add sequence? | Only when chunks overlap | +4,697 to +4,744 bp with 50 kb overlap; -93 to +163 bp over 20 random zero-overlap cut sets | [1a](#figure-1) | [Tier 1](docs/tiers/TIER1_CONTROLS.md) |
| Does chunking save memory on a 31 Mb arm? | Yes | 6 haplotypes: 0.97 GB per chunk against 12.1 GB. 40 haplotypes: 2.96 GB per chunk; the monolithic build gave no result on a 16 GB runner | [1d](#figure-1) | [Tier 4](docs/tiers/TIER4.md) |
| Are chunked graphs worse inside duplications? | No, better under `vg deconstruct` | 22q11.2, `-p 98`, in-SD F1 0.945 and 0.947 chunked, 0.869 and 0.869 monolithic (two replicates) | [2a](#figure-2) | [Tier 5](docs/tiers/TIER5.md) |
| Do path-walk panels genotype duplications better? Pre-registered, first test | Claim dropped | Better in 8 of 11 held-out people; median F1 gain +0.037, 95% interval of the mean -0.022 to +0.047 | none | [Realistic 1](docs/frontier/FRONTIER_REALISTIC.md) |
| Do path-walk panels genotype duplications better? Pre-registered, second test, region-masked index | Claim survives | Better in 11 of 11 held-out people; median F1 gain +0.060, 95% interval of the mean +0.038 to +0.080 | [2c-d](#figure-2) | [Realistic 2](docs/frontier/FRONTIER_REALISTIC2.md) |
| Can a filter on the alignments reduce paralog merging without chunking? Pre-registered | Claim dropped | Median in-SD F1 gain +0.004 at 17q21.31; the rule asked for +0.05 | [3a](#figure-3) | [E3](docs/frontier/FRONTIER_E3.md) |
| Does a map of excess copies mark the windows with most call errors? Pre-registered | Passes narrowly, adds nothing over the SD annotation | AUC 0.710 (bar 0.70); the SD annotation alone gives 0.741 | [3b](#figure-3) | [E4](docs/frontier/FRONTIER_E4.md) |
| What saves resources at 100 haplotypes? | Chunking saves memory, `-x auto` saves time | Chunks peak at 0.39 and 0.39 of the monolithic memory; `-x auto` uses 0.48 and 0.70 of its CPU time (two replicates) | [3c](#figure-3) | [E6](docs/frontier/FRONTIER_E6.md) |
| Does path-walk place CYP2D6 variants on the right gene copy more often? Pilot | Open: 4 people cannot show a gain | 166 variants on the correct copy against 165, a mean gain of 0.6 points | [4a](#figure-4) | [Pilot](docs/frontier/FRONTIER_GENE_PILOT_GATE.md#result-at-cyp2d6) |
| Can short reads place a variant on SMN1 or SMN2? | Not with this readout | No sequence of 31, 51 or 71 bases is in 90% of one gene's copies and in none of the other's (71 assembled copies) | [4b](#figure-4) | [Gene arms](docs/frontier/FRONTIER_GENE_ARMS.md#no-k-mer-inside-the-genes-tells-smn1-from-smn2) |
| Does the graph help place SMN variants when reads are long? Simulated | No, long reads name the gene without it | Molecules with N50 100 kb place 99.98% of variants with no panel; the path-walk panel places at most 0.02% that the standard panel does not (cut from the assembled copies of 20 people, no real read opened) | [5a-b](#figure-5) | [Long-read arms](docs/frontier/FRONTIER_GENE_LONG_READS_ARMS.md) |
| Do real long reads put SMN variants on the right gene, without a graph? Limits fixed before the reads were opened | Yes, in a check on people the steps had not seen | 313 of 316 checkable changes on the right gene and 0 on the wrong one in 9 people; ordinary mapping of the same reads: 238 and 23. Changes in repeats are not counted, and the people are not a random sample. In 5 of 69 assembled copies the wider surroundings name the other gene, an uncertainty that this error rate leaves out. The main run on 32 others has no result yet | [8](#figure-8) | [SMN long reads](docs/frontier/FRONTIER_SMN_LONG_READS.md#result-pass) |
| Which duplicated regions can short reads test at all? Rule fixed before the run | Most, judged by the reference alone | 226 of 273 regions have a readable share of at least 20%; all 4 places with a known answer came out as expected. It does not show whether path-walk helps there | [6](#figure-6) | [Region screen](docs/frontier/FRONTIER_DUPLICATED_REGIONS.md) |
| Which panel keeps most of what the assemblies carry in duplicated regions? 62 regions of the main test | Path-walk with `--exact` and HPRC's route keep nearly the same; the standard export loses more | Changed pieces spelled exactly: 99.6% (path-walk `--exact`), 99.1% (HPRC's route), 97.0% (standard export). Counted without reads, so this does not show which one genotypes best | [7c](#figure-7) | [Region panels](docs/frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md#result-the-62-regions-of-the-main-test) |
| Which panel genotypes duplicated regions best from short reads? Development only, three regions | Path-walk with `--exact` and HPRC's route are level; no evidence for a panel yet | Mean F1 difference over ten people: -0.1 points against HPRC's route and +1.0 against the standard export. The main test, 60 regions and 25 new people, has no result yet | [9](#figure-9) | [Region scoring](docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-ten-development-people-show) |
| At which other disease genes with a near-identical copy can the long-read method of SMN be tried? Rule fixed before the count | 8 of 10, judged by assemblies alone | *CYP2D6*, *CYP21A2*, *TNXB*, *PMS2*, *STRC*, *OTOA*, *IKBKG* and *GBA1*. *HBA2* has only 5 changes to check, and at *NCF1* the surroundings disagree about the gene's name. No read has been opened for these genes, so this does not show how well the method works there | [10](#figure-10) | [Gene pairs](docs/frontier/FRONTIER_GENE_PAIRS.md#result-of-the-count) |
<!-- glance:end -->

## Results figures

All seven figures are drawn by `python3 scripts/make_readme_figures.py` from the committed result files. Click one to enlarge it. The full legends, with every source file named, are in [docs/figures/README.md](docs/figures/README.md); the numbers behind each panel are CSV files in [docs/figures/source-data/](docs/figures/source-data/), and editable SVGs sit next to the PNGs.

<a id="figure-1"></a>

![Figure 1: chunk seams and the cost of building a chromosome arm](docs/figures/figure-1.png)

**Figure 1. Chunk seams and the cost of building a chromosome arm.** **a**, Extra node sequence in the stitched graph relative to the monolithic graph, chr21:20-21 Mb: only overlapping windows add sequence. **b**, Truvari F1 against the monolithic callset; hotspot layouts fall inside the spread of 20 random cut sets. **c**, CPU-seconds per Mb per haplotype on the 31 Mb chr21 long arm. **d**, Peak memory of the largest build; the monolithic build gave no result at 20 and 40 haplotypes on a 16 GB runner.

<a id="figure-2"></a>

![Figure 2: accuracy inside segmental duplications](docs/figures/figure-2.png)

**Figure 2. Accuracy inside segmental duplications.** **a**, In-SD truth F1 for monolithic, windows0, paralog-split (sdsplit) and control-cut (ctrl) graphs, two replicates. **b**, Path-walk calling of the monolithic graph against vg deconstruct calls of the monolithic and chunked graphs. **c**, PanGenie genotyping of 11 held-out people from whole-genome reads, standard panel vs path-walk panel. **d**, Paired gain per person with the pre-registered summary (median +0.060; 95% bootstrap CI of the mean +0.038 to +0.080).

<a id="figure-3"></a>

![Figure 3: follow-up experiments on graph building](docs/figures/figure-3.png)

**Figure 3. Follow-up experiments on graph building.** **a**, E3: filtering the alignments before the graph is built gains far less than the +0.05 the rule asked for. **b**, E4: a map of excess copies just clears its bar of 0.70 for finding the windows with most call errors, and the SD annotation alone does as well. **c**, E6: cost at 100 haplotypes relative to the monolithic build. **d**, E6: two builds of the same input differ, and different layouts differ several times more.

<a id="figure-4"></a>

![Figure 4: gene benchmark in development](docs/figures/figure-4.png)

**Figure 4. Gene benchmark in development.** Nothing here is an accuracy result. **a**, CYP2D6 pilot on four test people. Filled points follow the rules written beforehand and stay the pilot's result. The matching rule was changed after they had been seen, and open points show the new score. The y axis starts at 80%. **b**, Share of a gene's assembled copies that carry the best 51-base sequence absent from the partner gene. SMN1 and SMN2 stay below the 90% the short-read readout needs. **c**, Usable variants per person: full range, quartiles and median. **d**, Simulated power for an assumed gain of 2.9 points. The gain comes from 22q11.2, so the curves are optimistic.

<a id="figure-5"></a>

![Figure 5: SMN1 and SMN2 with long reads, simulated](docs/figures/figure-5.png)

**Figure 5. SMN1 and SMN2 with long reads: a count made before any read was opened.** **a-c** are simulated with molecules cut from the assembled gene copies of 20 development people. They show what a read can place, not how accurate a variant caller would be. **a**, Share of variants placed on the right gene when all molecules have one length. Reads without a panel catch up at 60 kb. **b**, The most that path-walk could place and the standard panel could not, at the setting that favours path-walk most. **c**, Panels also give molecules the wrong gene name; the reads alone never did. **d**, SMN candidates with public long reads that did not help build their reference assembly. The sets overlap, and nobody is confirmed as eligible yet.

<a id="figure-6"></a>

![Figure 6: which duplicated regions short reads can test](docs/figures/figure-6.png)

**Figure 6. Which duplicated regions short reads can test, and how large a study has to be.** The readable shares are counted from the reference genome alone, with a rule merged before the run. **a**, Readable share of 273 duplicated regions: the part of the duplicated bases that lies under a 31-base word found once in the genome. **b**, Four places with a known answer all came out as expected. **c**, The regions drawn for the study after a check on the panel people's assemblies: 60 at random, 3 for development, 47 spare, and a separate set of 6 with a disease gene. 31 failed the check, and one more failed on the test people's assemblies and was replaced. **d**, Smallest mean gain over another panel that the study could show with 50 people. **e**, Chance of showing the study's first step, that path-walk is at most 1 point of F1 behind HPRC's route, with 30 regions. Nobody knows yet how much regions differ from each other, and **d** and **e** both depend on it. **d** and **e** show the first plan of 30 regions and 50 people; the approved study has 60 and 25. Passing the screen means that short reads have something to count there. It does not show that path-walk would do better.

<a id="figure-7"></a>

![Figure 7: how faithful the panels of the duplicated regions are](docs/figures/figure-7.png)

**Figure 7. How faithful the panels of the duplicated regions are.** Panels of 20 people, compared with the assemblies they were made from: three development regions (**a**, **b**) and the 62 regions of the main test (**c**). No reads are used here, so this does not show how well anyone can be genotyped with them. **a**, Of the short pieces in which an assembly differs from GRCh38, the share that the panel does not spell exactly. HPRC's route (a Minigraph-Cactus graph of the same people) loses less than path-walk with its defaults in every region. Path-walk with `--exact` loses nothing, and a rule written beforehand picked it for the main test. **b**, What the panel says instead, for all compared pieces. The standard export mostly has no genotype. Path-walk's defaults give another sequence at a few pieces, from two known faults that `--exact` repairs. **c**, The same share as in **a** for each of the 62 regions, ordered by loss. Path-walk with `--exact` and HPRC's route are close, and both keep more than the standard export. The export without its 10 kb limit could not be built in three regions, and in four others it loses far more than with the limit.

<a id="figure-8"></a>

![Figure 8: SMN1 and SMN2 read with real long reads](docs/figures/figure-8.png)

**Figure 8. SMN1 and SMN2 read with real long reads.** Totals over people, compared with their assemblies. **a**, **b**, The check on nine people the steps had not seen, by limits written before their reads were opened. **a**, What became of the 316 changes that can be checked. Naming each molecule SMN1 or SMN2 first puts none on the wrong gene; ordinary mapping of the same reads puts 23 there. **b**, Calls that are not in the assemblies. Depth 30x finds as much with more false calls, 15x loses one change in six. **c**, **d**, The same for seven development people before one fault was repaired. Three of the twelve people read for the check are left out by the rule that nobody else's published genotypes may fit better. The people are not a random sample, changes in repeats are not counted, and only 25 of the 316 are insertions or deletions.

<a id="figure-9"></a>

![Figure 9: first scores of the panels in duplicated regions](docs/figures/figure-9.png)

**Figure 9. First scores of the panels in duplicated regions.** Development results: ten people already used in Test 2, three regions, ordinary 30x reads and PanGenie. They set the design of the study and are no evidence for or against a panel. **a**, Mean F1 over the ten people (the axis starts at 70%). **b**, Path-walk with `--exact` minus three other panels, by region and as a mean (line). It is level with HPRC's route and about 1 point ahead of the standard export. **c**, Changes found on the right copy in ten genes, against the share of findings that are wrong, with Locityper beside three panels. Locityper finds about as many, and twice as many of its findings are wrong. **c** uses a [slightly different truth](docs/frontier/FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md#how-much-a-score-depends-on-the-truth) from **a** and **b**.

![Figure 10: other disease genes with a near-identical copy](docs/figures/figure-10.png)

**Figure 10. Other disease genes with a near-identical copy.** A count on the assemblies of 20 people used before, without any read. It decides where the long-read method of SMN is tried next, not how well it works there. **a**, How often the 40 kb further out give a gene copy the same name as the 10 kb that the method uses. The limit is 95%; *NCF1* fails it, and so does SMN, which is read in any case as the control. **b**, Copies that hold a stretch of another copy's bases, where ordinary mapping is most likely to go wrong. **c**, Changes that a test could check in the twelve people whose reads can be used. At least 60 are needed (filled points), and *HBA2* has 5.

The pilot's August charts (single-point speed and accuracy, modelled scaling) are kept in [`docs/pilot/`](docs/pilot/) and listed under [Pilot benchmark on DNAnexus](#pilot-benchmark-on-dnanexus-aug-28-2026).

## Recent changes

Covers every pull request merged up to #188 (2026-12-26, 15:44 UTC).

| Date | What changed | Pull requests |
|---|---|---|
| 26 Dec | [Eight other disease genes](docs/frontier/FRONTIER_GENE_PAIRS.md#result-of-the-count) with a near-identical copy are chosen for the long-read method, by a count on assemblies (Figure 10). *HBA2* and *NCF1* are left out. No read of these genes has been opened | [#185](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/185) |
| 26 Dec | A limit of the SMN study is written down before its result is opened: method and reference name a copy by the same 10 kb. In 5 of 69 assembled copies the next 40 kb name the other gene, and the error rate leaves such copies out | [#185](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/185), [#186](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/186) |
| 26 Dec | All 107 cited DOIs were checked again. All exist and none is marked as retracted. Five new preprints also have a direct link, because their DOIs do not resolve yet | [#187](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/187), [#188](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/188) |
| 26 Dec | The first scoring run of the main test was stopped by the program's own check, before anybody had opened a score. The fault is repaired and all 62 regions are being scored again | [#170](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/170), [#174](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/174) |
| 26 Dec | Locityper's first start on the main test stopped before any person was run: four regions hold 50,000 unknown bases of GRCh38 each. That is repaired, and its part should now cost $3 to $5. The regions hold 211 whole genes; the 214 given before was the count before one region was replaced | [#172](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/172), [#173](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/173) |
| 26 Dec | Two small studies on people already used have their rules, and no result: whether [one standard `vg` command](docs/frontier/FRONTIER_DUPLICATED_REGIONS_CLUSTER.md) does as well as path-walk, and whether the SMN method works at [other genes with near-identical copies](docs/frontier/FRONTIER_GENE_PAIRS.md) | [#175](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/175), [#178](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/178), [#179](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/179), [#180](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/180), [#183](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/183) |
| 26 Dec | The way the totals of the SMN main run are computed is fixed, before any of its 32 people was compared with an assembly | [#171](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/171) |
| 26 Dec | The [literature page](docs/frontier/FRONTIER_LITERATURE.md#added-after-24-december) is now updated every day. Eleven new sources, read as abstracts only, and none is a reason to change the main test | [#176](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/176), [#177](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/177) |
| 26 Dec | The 25 new people are genotyped in all 62 regions, with no failed run, and nothing is scored yet. PanGenie dropped one site of path-walk for everybody, which can only hurt path-walk. The region stays in the main result | [#168](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/168) |
| 25 Dec | The panels of all 62 regions of the main test are built (Figure 7c). Path-walk with `--exact` keeps 99.6% of the changed pieces, HPRC's route 99.1%, the standard export 97.0%. In four regions the export without its 10 kb limit does far worse because of a side effect, and the result will name them | [#164](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/164), [#165](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/165), [#166](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/166) |
| 25 Dec | Locityper on ten development people: it finds 88.3% of the changes in ten genes, about as many as the panels, but 10.3% of its findings are wrong against 5.3% for path-walk (Figure 9c). Its part of the main test should cost $3 to $4.50 | [#158](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/158), [#162](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/162) |
| 25 Dec | The list of regions for the main test is final: one region was replaced after the test people's assemblies were judged, and no test person has a genotype yet. The cost estimate falls from $24 to $17 | [#160](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/160), [#161](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/161) |
| 25 Dec | The counts by gene were made again and hardly changed: 85.0% found for the standard export, 89.0% for path-walk with `--exact`, 89.2% for HPRC's route. A gene now counts if 90% of it lies in the window | [#157](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/157), [#159](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/159) |
| 25 Dec | SMN with long reads passes its check on people the steps had not seen: 313 of 316 checkable changes on the right gene, none on the wrong one (Figure 8). The main run on 32 people is approved | [#153](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/153), [#154](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/154) |
| 25 Dec | The draw has enough regions for the study: 60 random ones and, with the disease set, 62 different ones (Figure 6c). The hardest group has only two spare | [#151](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/151) |
| 25 Dec | The other tools for the main test are fixed: ctyper at about $3 and Parascopy at $14 to $17 for 25 people, both estimates. More rules for the table by gene | [#147](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/147), [#148](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/148), [#149](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/149), [#150](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/150) |
| 25 Dec | Job queue and index brought up to date; the gene matching no longer merges two changes that look the same on another copy | [#152](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/152), [#155](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/155) |
| 25 Dec | A fault in the table by gene is repaired: it missed similar copies that differ by a few percent. The development counts by gene are being made again; the F1 values stay. Each other tool will be compared with path-walk person by person | [#143](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/143), [#144](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/144) |
| 25 Dec | The study of duplicated regions is approved with 60 random regions and 25 new people. Its programs, the way the people are drawn, the order of the run and the rules for missing panels and doubtful stretches are written before any new assembly or read is opened | [#136](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/136), [#137](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/137), [#138](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/138), [#139](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/139), [#140](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/140), [#141](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/141) |
| 25 Dec | First scores of the panels, on ten development people (Figure 9): path-walk with `--exact` and HPRC's route are level, and both are about 1 point of F1 ahead of the standard export. No evidence for a panel yet | [#131](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/131), [#133](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/133) |
| 25 Dec | Locityper's second run confirms the repair of its loci. The main test should cost $3 to $4 with it, an estimate | [#142](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/142) |
| 25 Dec | Literature: a published change to the standard tool (`vg deconstruct -L 0.9`) keeps carrier sets about as well as counting from paths, on simulated panels | [#134](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/134) |
| 24 Dec | The rule written beforehand picks path-walk with `--exact` for the study of duplicated regions. The SMN check on twelve new people is running | [#130](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/130) |
| 24 Dec | SMN with long reads in eight more development people: 254 of 269 checkable changes on the right gene, none on the wrong one (Figure 8). One fault is repaired, and the repaired steps have to pass on twelve new people | [#128](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/128) |
| 24 Dec | Parascopy ran on ten development people. All 37 regions should cost about $16 for 50 people, an estimate. It needs a fit on well over 50 people outside the test. How good it is has not been tested | [#126](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/126) |
| 24 Dec | The website moved to Next.js 16 and React 19, which clears 31 security warnings, and is now published [from this repository](https://khoivd-dot.github.io/linear-scaling-pangenome-sv/). Its content is the same | [#127](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/127) |
| 24 Dec | Locityper ran on three development people. All 37 regions should cost about $3.30 for 50 people, an estimate. Its loci had to be repaired afterwards, and a second run has to confirm that. How good it is has not been tested | [#123](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/123) |
| 24 Dec | The repaired check of the scoring route passed. The step that gives all panels one spelling now works in smaller groups of changes; this was decided before the scores were opened | [#124](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/124) |
| 24 Dec | The planning numbers for the study of duplicated regions were too good and are corrected (Figure 6d-e). The advice stays 30 regions. The scoring route is repaired and has to pass its check again before any score is read | [#120](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/120) |
| 24 Dec | Check of the whole codebase for bugs. No published accuracy number changes. The website's Compare tab was wrong (GRCh38 and HG00673's paternal copy share 73% of the graph pieces on their paths, not 99%), and so were a heading and a footnote in the paper's tables. The rest are faults that could have given a wrong result without an error | [#117](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/117), [#119](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/119) |
| 24 Dec | Ten development people are genotyped with the five panels in the three development regions, and the cost is measured. No panel is scored yet: the check of the scoring route fails narrowly and has to be repaired first | [#116](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/116) |
| 24 Dec | Locityper, another tool to compare on duplicated regions, can be run with this project's own panel at the genes there. Tested on invented sequence only; no result yet | [#114](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/114) |
| 24 Dec | SMN with long reads: the steps ran on one development person. Reading all 33 candidates would take about 16 hours and $6 on one machine. Eight more development people come next | [#103](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/103), [#111](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/111) |
| 24 Dec | ctyper, one of the other tools to compare on duplicated regions, costs about $0.11 per person. How good it is has not been tested | [#112](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/112) |
| 24 Dec | The study of duplicated regions now asks first if path-walk is no worse than HPRC's route, and only then if it beats the standard export. Changed before any read was opened | [#104](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/104), [#105](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/105) |
| 24 Dec | Rules and programs for genotyping ten development people with the five panels, for large changes, for a table by gene, for PanGenie's quality limits and for the cost forecast. No result yet | [#104](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/104), [#106](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/106), [#107](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/107), [#108](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/108), [#109](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/109) |
| 24 Dec | HPRC's rules for its data are read. New test people are described by population, without continental groups | [#100](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/100), [#102](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/102) |
| 24 Dec | First panels for the study of duplicated regions, in three development regions. HPRC's route keeps more of the assemblies' own sequence than path-walk with its defaults, so it is the panel to beat. No read opened yet | [#98](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/98), [#99](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/99) |
| 24 Dec | The panel people's assemblies cross enough regions for the study of duplicated regions. 16 drawn regions failed and were replaced, 12 of them among the hardest to read | [#95](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/95) |
| 24 Dec | 137 new people from 134 families can be test people for the study of duplicated regions, counted from ID lists | [#92](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/92), [#94](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/94) |
| 24 Dec | Rules and code for the study of duplicated regions: 30 random regions instead of 9, a set of 6 with disease genes, four panels and other tools to compare. No graph or read of these regions yet | [#84](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/84), [#86](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/86), [#87](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/87), [#88](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/88), [#89](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/89), [#91](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/91) |
| 24 Dec | Path-walk is not tested at SMN, by Khoa's decision. A study of long reads alone has draft rules and a cost test on one development person | [#86](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/86), [#87](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/87), [#90](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/90) |
| 24 Dec | Independent gene-copy totals pass their check at SMN and fail at CYP2D6 | [#79](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/79) |
| 24 Dec | [Literature and data check](docs/frontier/FRONTIER_LITERATURE.md) for the two next studies | [#82](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/82), [#85](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/85) |
| 24 Dec | A guide for [running path-walk on your own graph](docs/methods/PATHWALK_GUIDE.md). The cause of the batch-size bug is found in seqwish's source | [#80](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/80) |
| 24 Dec | Screen of duplicated regions, from the reference alone: 226 of 273 can be read with short reads, and 12 are drawn for a study | [#78](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/78), [#81](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/81) |
| 24 Dec | Long reads name the SMN gene without a graph, so the write-ups advise against comparing path-walk with the standard panel there. Independent long reads exist for 33 of 55 SMN candidates, not at most 24 as first counted | [#74](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/74), [#75](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/75), [#76](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/76), [#77](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/77) |
| 24 Dec | SMN moves to long reads. Draft rules for scoring and study size are written; no long read has been opened | [#69](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/69), [#71](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/71), [#72](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/72) |
| 24 Dec | CYP2D6 pilot scored on four test people. No short sequence tells SMN1 from SMN2 | [#66](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/66), [#67](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/67), [#68](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/68), [#70](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/70) |
| 23 Dec | Pilot rules written before its first call; causes found for the gene copies the exports lose | [#48](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/48) to [#65](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/65), without #58 |
| 23 Dec | Gene benchmark code, eligibility counts, matched arms on 22q11.2, variant counts and study-size simulations | [#21](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/21) to [#47](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/47) |
| 13 Dec | E3, E4 and E6 results; paper draft with an evidence ledger | [#14](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/14) to [#20](https://github.com/khoivd-dot/linear-scaling-pangenome-sv/pull/20) |

## Key findings

### Where to cut: chunking experiments (Nov 2026)

These runs ask whether the place you cut a region changes the stitched graph. Unless noted, all ran on the 4 vCPU cloud container with the pinned PGGB image (pggb commit 4225c6c, ghcr.io build of 2026-07-24), real HPRC release 2 assemblies, and GRCh38 chr21:20-21 Mb. Full write-ups are in `docs/`.

| Step | Question | Finding | Write-up |
|------|----------|---------|----------|
| Pilot | Do cuts at recombination hotspots (haploblocks.org) beat fixed 400 kb windows? | Hotspot chunks looked closer to monolithic (+14 bp of node sequence vs +4,723 bp). | [RECOMBINATION_CHUNKS.md](docs/tiers/RECOMBINATION_CHUNKS.md) |
| Tier 1 | Was that the hotspots, or the 50 kb overlap the windows had? | The overlap. Zero-overlap cuts anywhere (fixed, shifted or 20 random sets) leave no extra sequence at the seams, and hotspot cuts score at the random median (F1 0.9985 vs 0.9984). | [TIER1_CONTROLS.md](docs/tiers/TIER1_CONTROLS.md) |
| Tier 2 | Does that hold at more haplotypes and in segmental duplications? | Seams stay clean up to 40 haplotypes. Across two replicates per N, chunked graphs differ from monolithic about as much as two monolithic builds differ from each other, and hotspot cuts never beat fixed windows by more than that noise. In 17q21.31 and 22q11.2, chunked graphs carry about 6.5% more sequence because paralogous copies land in different chunks. | [TIER2.md](docs/tiers/TIER2.md) |
| Tier 3 | Which graph is right where they disagree, do duplication-aware groups help, and what happens at 10 Mb? | Against assembly-based truth calls, chunked graphs match monolithic on chr21 (F1 0.98) and beat it in 22q11.2 (0.96 vs 0.88), because monolithic PGGB merges paralogous LCR22 copies. Grouping the chunks that share a duplication undoes that gain. PGGB's human settings (`-p 98 -s 10k -k 47`) reduce the merging, but chunked graphs still score higher (0.94-0.97 vs 0.86-0.93). Two replicates agree. At 10 Mb, 1 Mb chunks cost 1.22x the CPU and stay under 1 GB each, against 2.8 GB monolithic. | [TIER3.md](docs/tiers/TIER3.md) |
| Tier 4 | Does chunking hold at chromosome scale, and against a curated truth set? | On 31 Mb of chr21 with 6 haplotypes, 29 hotspot chunks score the same as the monolithic graph (F1 0.976; HG002 0.980 against GIAB Q100) for 1.05x the CPU, at most 3.4 min and 0.97 GB per chunk against 49 min and 12.1 GB. At 20 and 40 haplotypes the monolithic build did not finish on a 16 GB runner, while chunks needed at most 1.5 and 3.0 GB. Cost is 48 to 56 CPU-seconds per Mb per haplotype up to 20 haplotypes and 73 at 40. With HG002 added, chunked graphs still beat monolithic in 22q11.2 (0.965 vs 0.898) and 17q21.31 (0.80 vs 0.70) at `-p 90`, and at `-p 98` (0.97 vs 0.94, 0.94 vs 0.85). Against GIAB alone the 22q11.2 gap closes at `-p 98`. | [TIER4.md](docs/tiers/TIER4.md) |
| Tier 5 | Does an extra cut between two paralogous copies that share a chunk help, beyond a cut of the same size placed away from any paralog? | No. At 22q11.2 the extra cuts beat the control by at most 0.004 in-SD F1, small next to windows0's 0.08-0.14 gain over monolithic. At 17q21.31 the one extra cut dropped in-SD recall from 0.876 to 0.541 at `-p 98`, with about 110 kb more unaligned sequence in the graph; the control cut changed nothing. Keep plain zero-overlap windows. | [TIER5.md](docs/tiers/TIER5.md) |

What to take from it:

- **Cut without overlap.** Chunks that touch end to end stitch cleanly (`seam_position` joins touching intervals, and `project_chunks.py` projects each cut onto every haplotype so neighbours meet exactly). About 1 Mb per chunk is a good size. At 50-270 kb each PGGB run is mostly fixed cost, and at 10 Mb the CPU overhead falls from 1.51x with 400 kb chunks to 1.22x with 1 Mb and 1.06x with 2.5 Mb.
- **Where you cut matters less than we expected.** Recombination hotspots have not beaten fixed zero-overlap cuts in any comparison so far.
- **In segmental duplications, chunk boundaries help.** With `-p 90`, monolithic PGGB routes about 9% of each 22q11.2 haplotype through nodes it has already used (collapsed paralogs); zero-overlap chunks bring that to 2.4% and score closer to the truth set. Keeping paralogous chunks together in one job (the rule Tier 2 proposed) makes it worse. The gap is in how variants are read out of the graph, not in the graph alone: path-walk calling scores the monolithic 22q11.2 graph (`-p 98`) at in-SD F1 0.942 against 0.947 for chunked `vg deconstruct` calls ([E1](docs/frontier/FRONTIER_E1.md)), and path-walk calls on chunked and monolithic graphs differ by a median of at most 0.0023 ([E3](docs/frontier/FRONTIER_E3.md#deviations)).
- **Check monolithic VCFs in duplicated regions.** When a reference path loops through collapsed paralogs, `vg deconstruct` can put hundreds of kb of variants under one short top-level bubble, and `vcfbub -l 0 -a 100000` (the filter this project first scored with; PGGB itself sets no `-a` default) drops them all. At `-p 98` the monolithic 22q11.2 VCF lost 86% of the truth calls. `pipeline/benchmark/tier3/path_revisits.py` shows the loops; scoring with `--bub "-l 0 -a 10000"` recovers the calls.
- **Chunking pays off around 40 haplotypes.** At N = 40 three chunks use 0.98 to 1.04 times the monolithic CPU across two replicates, the longest chunk finishes in 39 to 42% of the monolithic wall time, and peak memory stays near 970 MB per chunk against 2.3 to 2.4 GB monolithic.
- **Replicate everything.** The pinned PGGB image is not deterministic: two monolithic builds of the same input differed by up to 9 nodes and 47 bp in small builds, which is the size of most effects above, and by 205 nodes and 3.2 kb at 100 haplotypes ([E6](docs/frontier/FRONTIER_E6.md)).
- **seqwish bug, fixed here.** The pinned PGGB build (commit 4225c6c) passes its default `-B 10M` to seqwish unparsed, and seqwish then falls back to 1 Mb batches without a message ([cause](docs/upstream/pggb-transclose-batch.md)), so any input sequence over about 1 Mb comes out under-collapsed (22q11.2: 12.3 Mb of node sequence instead of 4.4 Mb). `config/pipeline.yaml` now sets `transclose_batch: 100000000` and every runner passes it; set `PGGB_TRANSCLOSE_BATCH=pggb-default` to get the old behaviour. The 1 Mb chr21 results are not affected.

The paper draft (revised 2026-12-13, all tiers and frontier experiments) is [docs/paper/manuscript.md](docs/paper/manuscript.md), generated from `manuscript.src.md` by `python3 docs/paper/number_refs.py`. Every number in it comes from the ledger scripts in [docs/paper/ledger/](docs/paper/ledger/), which read the committed result files; [paper-ledger.md](docs/paper/paper-ledger.md) lists the open items and [verification-report.md](docs/paper/verification-report.md) says what is still missing before submission. The November draft and its five figures are kept in [docs/history/manuscript-2026-11-28.md](docs/history/manuscript-2026-11-28.md) and [docs/paper/figures/](docs/paper/figures/).

## Frontier: calling and genotyping inside segmental duplications

After Tier 4 the question moved from "is chunking safe" to "how should variants be called and genotyped where paralogs collapse". The plan is [FRONTIER_PLAN.md](docs/frontier/FRONTIER_PLAN.md), reviewed at [gate 1](docs/frontier/FRONTIER_GATE1_REVIEW.md).

```mermaid
flowchart LR
    T4["Tier 4/5<br/>chunked graphs beat monolithic in SDs"] --> E2["E2: released HPRC calls<br/>in clinical SDs"]
    T4 --> E1["E1: path-walk caller<br/>on the monolithic graph"]
    E2 --> V["Validation<br/>planted paralog variants"]
    E1 --> V
    V --> H["Held-out PanGenie<br/>region reads"]
    H --> R1["Realistic test 1<br/>whole-genome reads"]
    R1 -->|"claim dropped;<br/>coverage bug found"| R2["Realistic test 2<br/>region-masked index"]
    E1 --> E3["E3: orthology filter on<br/>wfmash alignments"]
    E3 --> E4["E4: excess-copy map<br/>E2b: released-graph audit"]
    E3 --> E6["E6: 100-haplotype cost,<br/>-x auto, replicate floor"]
    R2:::pass
    R1:::fail
    E3:::fail
    E4:::pass
    E6:::desc
    classDef pass fill:#d9f2e6,stroke:#009E73
    classDef fail fill:#fbe3d6,stroke:#D55E00
    classDef running fill:#e8eef7,stroke:#0072B2
    classDef desc fill:#eeeeee,stroke:#666666
```

Green: the pre-registered claim held. Orange: it was dropped. Grey: descriptive, with no pass rule.

| Experiment | Question | Result | Write-up |
|---|---|---|---|
| Validation (2026-11-29) | Do HPRC release 2's released PGGB calls hold up in clinically important SDs, and does calling each haplotype along its own graph path recover what they miss? | Released calls miss about half of the alignment-detectable variants in the 22q11.2 and SMN1/SMN2 SDs. Path-walk re-calling recovers most of them and puts planted paralog variants in the right copy far more often. | [FRONTIER_E2.md](docs/frontier/FRONTIER_E2.md), [FRONTIER_E1.md](docs/frontier/FRONTIER_E1.md), [FRONTIER_VALIDATION.md](docs/frontier/FRONTIER_VALIDATION.md), [FRONTIER_HELDOUT.md](docs/frontier/FRONTIER_HELDOUT.md) |
| Realistic test 1 (pre-registered, 2026-12-11) | With whole-genome 30x reads, 10 new held-out people plus HG002, and vcfeval genotype-match scoring, do path-walk panels genotype SDs better than the standard panel? | **No; claim dropped.** Two of three kill rules fired. A setup fault was found afterwards. | [FRONTIER_REALISTIC.md](docs/frontier/FRONTIER_REALISTIC.md), [FRONTIER_GENOTYPING_NEXT.md](docs/frontier/FRONTIER_GENOTYPING_NEXT.md) |
| Realistic test 2 (pre-registered, 2026-12-11) | Same question with a region-masked PanGenie index, on 10 new held-out people plus NA12878. | **Yes; claim survives.** Path-walk wins inside SDs for all 11 people (Figure 2c-d). | [FRONTIER_REALISTIC2.md](docs/frontier/FRONTIER_REALISTIC2.md) |
| E3 (pre-registered, frozen and run 2026-12-12) | Can a filter on the wfmash alignments reduce paralog merging in a monolithic graph, without chunking? | **Claim dropped.** At 17q21.31 (`-p 95 -k 79`, 40 haplotypes) the positional filter raised in-SD path-walk F1 by a median 0.004 (rule: 0.05). It removed cross-copy alignments and lowered self-revisits in all 40 haplotypes, but 13 H1 haplotypes stay collapsed (F1 0.60-0.68) in every monolithic `-p 95` arm, and 12 of 13 recover at `-p 98`. | [FRONTIER_E3.md](docs/frontier/FRONTIER_E3.md) |
| E4 and E2b (pre-registered, frozen and run 2026-12-13) | Does a map of excess copies, built only from HPRC release 2's GRCh38 alignments, mark the windows where graph calls go wrong? And does the released graph keep paralog copies apart? | **E4 passes, narrowly, but adds nothing over the SD annotation.** Stratified AUC 0.710 (bar 0.70, interval 0.511-0.823); SD fraction alone scores 0.741. No sign it predicts path-walk errors (0.547, reported only). E2b (descriptive): SD windows have about two thirds of their node sequence on nodes whose traversals the release's own alignments place at two or more GRCh38 loci, against under 1% outside SDs. E2c could not run. | [FRONTIER_E4.md](docs/frontier/FRONTIER_E4.md) |
| E6 (plan fixed before the runs, 2026-12-13) | What do 100-haplotype builds cost at 17q21.31 with and without `-x auto` sparsification and chunking, and how far apart are two builds of the same input? | **`-x auto` saves time, not memory; chunking saves memory; replicates differ.** `-x auto` cut CPU to 0.48-0.70 of the monolithic build with in-SD F1 within replicate noise; peak memory stayed at 0.98-1.00. Chunking cut peak memory to 0.39. Graph edit distance between replicate builds is 880 per Mb (monolithic) and 300 (chunked); monolithic vs chunked is about 6,400. | [FRONTIER_E6.md](docs/frontier/FRONTIER_E6.md) |

<details>
<summary><b>Details per experiment</b> (validation, realistic tests 1 and 2, E3, E4, E2b, E2c)</summary>

**Validation.**
- Released calls omit about half of the alignment-detectable variants inside the 22q11.2 and SMN1/SMN2 SDs: in-SD F1 0.65 and 0.64, against 0.94-0.97 outside (3 samples).
- Path-walk re-calling of the released graph, after an inversion fix, raises 22q11.2 in-SD recall from 0.51 to 0.985 and finds every SMN2 truth variant (65/65).
- On 500 planted paralog-specific variants, path-walk puts 490 in the right copy (vg deconstruct 428); wrong copy 5 vs 54.
- Held out of a 20-sample 22q11.2 graph, HG00733 genotyped with PanGenie scores in-SD F1 0.947 with a path-walk panel vs 0.914 with the standard panel. A second held-out sample, HG00673, shows the same gap (0.942 vs 0.909), and HG00733 replicates on a new graph (0.951 vs 0.917).
- Against GIAB Q100, held-out HG002 finds 382 of 399 SD variants vs 379, with half the false calls (after a post hoc read-set fix).
- All these held-out PanGenie numbers come from **region reads only**, and they did not carry over to whole-genome reads (realistic test 1). They show better detection, not better zygosity. An advisor review lists the open threats. The assembly-level results still hold.

**Realistic test 1.**
- Path-walk gains in-SD F1 in 8 of 11 people (median +0.037), but the 95% interval of the mean gain includes zero (−0.022 to +0.047) and HG002 loses 0.091 against GIAB Q100, so two of the three pre-registered kill rules fire.
- With whole-genome reads, 8 of 11 people genotype poorly even outside SDs, mostly on zygosity (truvari genotype concordance 0.58-0.79 vs 0.97-0.98 for the other three).
- A follow-up (stage `frontier-diagnose`) found PanGenie estimated their k-mer coverage as 1 on recruited reads (25-26 for the other three). Region reads fix it for all 11, and an index masked to the region fixes it on recruited reads too (all 11 development people).

**Realistic test 2.**
- NA12878 is scored against GIAB HG001 v4.2.1 truth for rule 3.
- Median in-SD vcfeval GT F1 gain +0.060 (95% interval of the mean +0.038 to +0.080); NA12878 +0.011, a thin margin on 521 small-variant SD sites, mostly from fewer false positives.
- Outside SDs path-walk is 0.004-0.022 F1 lower.
- Dedicated SD genotypers (Locityper, ctyper) were not compared.

**E3.**
- Rewritten from the plan: path-walk calling already closed the 22q11.2 chunk gap (E1), and the plan's one-mapping arm is PGGB's default (`-n 1`).
- Target: 17q21.31 at `-p 95 -k 79`, where every caller and the chunked graph stayed at pooled in-SD F1 0.65-0.73 in earlier 3-person runs (per-haplotype path-walk medians came out at 0.95 on the 40-haplotype panel). Arms: a positional orthology filter and a reciprocal-best filter on one shared PAF, 20 people, planted variants and an alignment-free revisit check. An Opus advisor review is folded in.
- Go/no-go (approved and run 2026-12-12, stage `frontier-e3-gonogo`): **6.6%** of 17q21.31 wfmash alignment joins sequence more than 100 kb apart on GRCh38 (rule: under 1% means redesign), so E3 went ahead.
- The 17q21.31 haplotypes are labelled 36 H1 / 4 H2 (MAPT strand), and the four H2 haplotypes sit in 19 of the 20 largest cross-copy pairs.
- Full run: stage `tier4-e3`, three dispatches started 2026-12-12. A second advisor review replaced a QC gate that could not fail with an independent minigraph-cactus re-projection, fixed the off-diagonal test to use CIGAR-aligned positions, and added an alignment-free revisit rule.
- Result (runs 49022966323, 49022976420, 49022986734): **claim dropped**. Median in-SD F1 gain F minus M +0.004 (rule 0.05), spot check +0.006; QC gate, planted variants (1 wrong copy in each arm), no-cost and revisit rules all held. 13 of 40 haplotypes (all H1, in-SD F1 0.60-0.68) are collapsed in every monolithic `-p 95` arm, `-k 311` included, and only 1 is at `-p 98`: a post hoc pattern; the pre-registered diagnostic is mixed, so no mechanism is claimed. The +0.004 is about the size of build noise. Path-walk first scored no calls on the chunked graphs because the stitched reference path carries no start coordinate; fixed 2026-12-13 (`--region-start`), and re-called post hoc (stage `tier4-e3c`), path-walk on chunked graphs differs from path-walk on monolithic ones by a median of at most 0.0023 in-SD F1 at both loci and settings, and the 13 collapsed haplotypes stay collapsed ([Deviation 1 addendum](docs/frontier/FRONTIER_E3.md#deviations)).

**E4, E2b, E2c.**
- E4 asks whether an excess-copy map *A* (share of 424 HPRC release 2 haplotypes with two or more copies of a 10 kb GRCh38 window, from `hprc465vsgrch38.aln.paf.gz`) ranks the windows where `vg deconstruct` calls on the E3 graphs disagree most with the truth. Two Opus advisor passes before freezing; frozen at commit c98886c with Khoa's approval.
- Result (run 49134138011): rules 1-4 pass (map QC, informative, primary AUC 0.710 with circular-shift p = 0.0005, `-p 95 -k 79` 0.708), rule 5 fails to separate the map from the SD annotation (difference −0.030, interval −0.106 to 0.034). Half of the copy-gain windows have no usable truth, so the test covers single-copy windows only.
- E2b: each traversal of a locus node in the released `p98-k311` graph is placed on GRCh38 through its contig's alignment. In SD windows about two thirds of node sequence sits on nodes placed at two or more loci; merged paralogs and misplaced alignments would both give this, and E2b cannot tell them apart.
- E2c (genome-wide `impg partition` reconstruction): `impg index` over 466 tracepoint files did not finish within a 6-hour runner job; not run.
- Draft upstream reports (not posted): [pggb `-B 10M`](docs/upstream/pggb-transclose-batch.md), [vcfbub nested sites](docs/upstream/vcfbub-nested-span.md).

</details>

## Gene benchmark: SMN1/SMN2 and CYP2D6

This benchmark asks whether a variant that path-walk recovers really belongs to the gene copy it is reported on. It is in development: nothing is registered, no final case has been opened, and neither gene has a main result yet. What exists is a pilot on four people at CYP2D6 (Figure 4a) and a check of the long-read steps on nine people at SMN (Figure 8). The protocol, job list and every change are in [FRONTIER_GENE_BENCHMARK.md](docs/frontier/FRONTIER_GENE_BENCHMARK.md).

```mermaid
flowchart LR
    S["Rules, code and<br/>eligibility counts"] --> G["Graphs of 20 people<br/>built twice per gene region"]
    G --> C["CYP2D6 pilot<br/>4 test people, scored"]
    G --> M["SMN: no short sequence<br/>names the gene"]
    M --> L["Path-walk at SMN with long reads:<br/>closed, the reads name the gene"]
    L --> A["SMN with long reads alone:<br/>check on new people passed"]
    L --> K["Duplicated regions, short reads:<br/>scored on 10 development people,<br/>main test approved"]
    C --> D["CYP2D6 final cases: need an<br/>independent copy count"]
    A --> R["SMN main run: 32 people,<br/>running, no result yet"]
    K --> T["Main test: 60 regions,<br/>25 new people, genotyped,<br/>being scored"]
    class S,G,C,A,K done
    class M,L stop
    class T,R now
    class D todo
    classDef done fill:#d9f2e6,stroke:#009E73
    classDef stop fill:#fbe3d6,stroke:#D55E00
    classDef now fill:#e8eef7,stroke:#0072B2
    classDef todo fill:#eeeeee,stroke:#666666
```

Green: done. Orange: stopped by the finding. Blue: in progress. Grey: not started or not approved.

- **CYP2D6 pilot (Figure 4a).** Every check written beforehand passed. Path-walk (B+) placed one more variant on the correct copy than the standard panel (A+). Four people are too few to call that a gain. A panel made without a graph (C+) first scored higher, because the scorer gave the two graph panels no credit for one stretch that can be written in several equal ways. The scorer was then repaired, and B+ and C+ are equal ([result](docs/frontier/FRONTIER_GENE_PILOT_GATE.md#result-at-cyp2d6)).
- **Independent copy totals.** A second count of each person's gene copies guards against errors in the assemblies. At SMN it works: 20 of 21 people with low-coverage genomes and 35 of 37 with Omni-C reads come within half a copy. At CYP2D6 both sources fail (20 of 34 and 56 of 72), so the CYP2D6 genes of most candidates cannot be opened for scoring until another source passes ([result](docs/frontier/FRONTIER_GENE_REFERENCE.md#result-usable-at-smn-not-at-cyp2d6)).
- **SMN (Figure 4b).** SMN1 and SMN2 have exchanged so much sequence that no 31, 51 or 71-base sequence marks either gene. The SMN part stopped before any person's reads were scored ([why](docs/frontier/FRONTIER_GENE_PILOT_GATE.md#smn-stopped-before-any-person-was-read)).
- **SMN with long reads (Figure 5).** In a simulation, molecules as long as the best public nanopore reads (N50 100 kb) place 99.98% of the variants on the right gene with no panel. The path-walk panel adds at most 0.02% over the standard one, or 0.8% if a panel may report only the variants it holds. Even the larger share is below the 1-point margin proposed for the study, so that comparison [is closed](docs/frontier/FRONTIER_GENE_LONG_READS_SCORING.md#recommendation-after-b07s-count). Shorter reads leave more room, but a panel made without a graph does as well there ([count and limits](docs/frontier/FRONTIER_GENE_LONG_READS_ARMS.md)).
- **Study size (Figures 4c-d and 5d).** Long reads that did not help build the reference exist for 33 of the 55 SMN candidates, or 45 with older and thinner sets ([data sets](docs/frontier/FRONTIER_GENE_LONG_READS_DATA.md)). This replaces a first count of at most 24. The number of people is no longer what stops the SMN comparison.
- **Next: duplicated regions with short reads (Figures 6, 7 and 9).** Which method genotypes duplicated regions best from ordinary 30x reads, and is a path-walk panel as good as the one from HPRC's Minigraph-Cactus route? A [screen of the reference genome](docs/frontier/FRONTIER_DUPLICATED_REGIONS.md) found that 226 of 273 regions have enough 31-base words that tell the copies apart. The study [was approved](docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#the-final-size) on 25 December 2026: 60 regions drawn at random and, reported apart, 6 with a disease gene, in 25 new people. No assembly or read of these people had been opened by then. Their assemblies have since been judged, one region was replaced, and [the list is final](docs/frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md#more-regions-if-the-study-grows). All 25 have since been [genotyped](docs/frontier/FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md#the-main-test-are-the-genotypes-complete) in all 62 regions, without a failed run, and nothing had been scored by then. The first scoring run [stopped](docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#the-first-scoring-run-stopped) on 26 December by the program's own safety check, after 50 regions. At the edge of stretches too complex to compare, the arms could end up with different truth records. Nobody had opened a score. The program is repaired, all 62 regions are scored again, and the page will say in how many of them the two runs differ. PanGenie dropped one site from path-walk's panel for everybody, with 1,080 of the 8,667 changes that panel holds in its region. That can only hurt path-walk. The region stays in the main result, and the result will also be given without it. Nine random regions [would be too few](docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#how-large-the-study-has-to-be), and more regions help more than more people. Four steps are tested, and testing ends at the first one that is not shown: path-walk is no worse than HPRC's route (at most 1 point of F1 behind), better than the standard export, better than that export without its 10 kb limit, and better than HPRC's route. The first step used to be the standard export. It [was changed](docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#why-the-main-comparison-changed) after the first panels were built and before any read was opened. The written expectation is a difference of less than 1 point from HPRC's route, in either direction. With 60 regions the chance of showing "no worse" is [96%](docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-this-means-for-the-size) if the two are equal and regions differ by 2 points, and 70% if they differ by 3. If path-walk is truly 1 point ahead of the standard export, the study will call it "better" only half the time. The 25 people are [drawn](docs/frontier/FRONTIER_DUPLICATED_REGIONS_PEOPLE.md#how-the-25-are-drawn) from 137 of HPRC Release 3 with no known relative in the panel's release. The [check on the panel people's assemblies](docs/frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md#result-of-step-1) left enough regions, but 17 of the 35 in the group with the lowest readable share failed, and only two spare ones are left there. The study will therefore not speak for the most rearranged regions. One of the check's two places with a known answer, 22q11.2, was not measured because its window was badly chosen; the other, SMN, came out as expected.
- **Panels of the duplicated regions (Figure 7).** The panels of all [62 regions of the main test](docs/frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md#result-the-62-regions-of-the-main-test) were built on 25 December 2026, before any new person had a genotype. Path-walk with `--exact` spells 99.6% of the changed pieces exactly, HPRC's route 99.1% and the standard export 97.0%. Between the first two, more than 0.05 points lie in 22 regions, in 16 of them for path-walk. Both keep only about 80% in one region where most haplotypes carry a large inversion, and the standard export keeps 92% there. The export without its 10 kb limit keeps 94.3% in the 59 regions where it finished. In four of them it drops 755 to 4,118 small sites as a side effect, so a win of path-walk over it there [will not be put down to the limit alone](docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md). Before that, the five panels of the three development regions were built. [HPRC's route is the panel to beat](docs/frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md#result-the-three-development-regions): it keeps 98.8 to 100% of what differs from GRCh38 in the assemblies, path-walk with its defaults 97.5 to 99.2%, and the standard export 92.6 to 97.8%. A win over the standard export alone would therefore prove little. Path-walk with `--exact` keeps 100%. A rule written before the reads of the ten development people were opened [picks `--exact`](docs/frontier/FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md#result-so-far) for the main test: the defaults score 1.4 points lower.
- **Ten development people with short reads (Figure 9).** [Path-walk with `--exact` and HPRC's route come out level](docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-ten-development-people-show): path-walk is 0.1 points of F1 behind on average, and the people's noise alone could give that. Both are about 1 point ahead of the standard export. In ten genes, path-walk finds [89.0% of the changes](docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-ten-development-people-show) on the right copy, HPRC's route 89.2% and the standard export 85.0%, and at most 7 of 5,456 changes land on the wrong copy. These counts were made again after a fault in the program and hardly changed. [Locityper](docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#locityper-on-the-same-people) finds 88.3% of them and path-walk 89.5% when both are held against the main test's kind of truth, but 10.3% of Locityper's findings are wrong, against 5.3% for path-walk without a quality limit. More than half of that probably comes from the panel, because it has to pick two whole haplotypes. These are development results from people used before, and no evidence for a panel. Scoring turns every genotype back into sequence, and that route first has to give the truth's own sequence an F1 of at least 99.5. It gave 99.19 to 99.95, below the bar for at least one panel in every region. The cause was a setting of `vcfeval`, which could not use two overlapping changes on different chromosomes. It [is repaired](docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#matching-one-spelling-for-all-arms), and the check [has since passed](docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#matching-one-spelling-for-all-arms) with an F1 of 100 everywhere. Test 2 ran with the old setting, so its F1 values carry this loss in both of its panels. The main test should cost [about $20](docs/frontier/FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md#what-it-cost) for its 62 different regions, an estimate without the other tools. Its truth comes from our own alignments, which [moves a region's mean F1 by up to 1.9 points](docs/frontier/FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md#how-much-a-score-depends-on-the-truth), so its F1 values should not be set beside the ones here. Locityper would add [$3 to $5](docs/frontier/FRONTIER_DUPLICATED_REGIONS_TOOLS.md#locityper). Its first start on the main test stopped before any person was run, at a stretch of unknown bases in GRCh38, and is repaired. ctyper would add [about $3](docs/frontier/FRONTIER_DUPLICATED_REGIONS_TOOLS.md#ctyper) and Parascopy [$14 to $17](docs/frontier/FRONTIER_DUPLICATED_REGIONS_TOOLS.md#parascopy), with its fit on 60 people outside the test.
- **Next: SMN with long reads alone.** This describes how many verified variants public nanopore reads find on the right gene, without a graph. The [rules](docs/frontier/FRONTIER_SMN_LONG_READS_ALONE.md) are fixed. The [steps](docs/frontier/FRONTIER_SMN_LONG_READS.md#the-first-person) were built on nine development people, where one fault was found and repaired: the caller assumes two copies of a gene, and some people have three or more. Then they were frozen and [passed their check](docs/frontier/FRONTIER_SMN_LONG_READS.md#result-pass) on people they had not seen (Figure 8): 313 of 316 changes on the right gene, none on the wrong one, 1 without a gene, 2 missed, and one false call. The three errors and the false call are all deletions of one or two bases. Three of the twelve people read are left out, because somebody else's published genotypes fit one of their runs slightly better; with them the check passes too. The rule that ties a run to its person was given a small margin afterwards, before any read of the main run was opened. The [main run](docs/frontier/FRONTIER_SMN_LONG_READS.md#the-main-run) is approved: 32 people, about $6 ([cost data](docs/results/gene_benchmark/smn_long_reads_cost.json)). It has been running since 25 December. [How its totals are computed](docs/frontier/FRONTIER_SMN_LONG_READS.md#how-the-totals-are-computed) was fixed before any of the 32 was compared with an assembly. One limit [was written down](docs/frontier/FRONTIER_SMN_LONG_READS_ALONE.md) too. The method and the reference name a copy by the same 10 kb beside it, so a copy with the wrong name in both goes unseen. In people used before, the next 40 kb name the other gene in 5 of 69 copies, and the exon 7 base that doctors use does so in 8 of 180. Neither sign is always right, so these are no error rates of the method, but both numbers will stand beside the result.
- **Two trials on people already used.** Neither has a result on reads yet. The [first](docs/frontier/FRONTIER_DUPLICATED_REGIONS_CLUSTER.md) asks whether one standard command, `vg deconstruct` with or without `-L 0.9`, makes a panel as good as path-walk's in the three development regions. If it does, users would not need a program of their own for it. The [second](docs/frontier/FRONTIER_GENE_PAIRS.md) asks whether the SMN long-read method, with one set of settings for all genes, works at other places where a disease gene has a near-identical copy. A count on assemblies [chose eight of ten](docs/frontier/FRONTIER_GENE_PAIRS.md#result-of-the-count) (Figure 10): *CYP2D6*, *CYP21A2*, *TNXB*, *PMS2*, *STRC*, *OTOA*, *IKBKG* and *GBA1*. The public files are read once for all of them, with SMN as the control. The program that names the molecules has been tried on invented ones only. Both give development figures only and support no claim about other people.

## Quick start

### Local demo (synthetic data, no DNAnexus or HPRC data needed)

```bash
git clone https://github.com/collaborativebioinformatics/linear-scaling-pangenome-sv.git
cd linear-scaling-pangenome-sv
pip install pyyaml pytest
make check           # Verify your environment
make demo            # Generate synthetic data, build GFAs, stitch, export web JSON
make test            # Run the 904 tests (pysam, mappy, samtools and minimap2 enable the optional ones)
# make demo replaces web/public/data; get the real data back with: git checkout web/public/data
make web             # Start Next.js dev server at http://localhost:3000 (needs Node.js 20.9 or newer)
```

To run the full pipeline on real HPRC data, see [DNAnexus](#dnanexus).

### Explore the real 1 Mb chr21 benchmark

The [live site](https://khoivd-dot.github.io/linear-scaling-pangenome-sv/) shows the 1 Mb region in four tabs, below the results charts:

| Tab | Content |
|-----|---------|
| Explore | Interactive Cytoscape graph with color-coded shared/unique DNA |
| Compare | How much of the graph two people's paths share, counted over the whole paths |
| Chunks | 3 chunks of 333 kb without overlap |
| Graph numbers | Built in one go: 10,400 nodes, 14,201 edges. Stitched from the 3 chunks: 10,393 nodes, 14,190 edges |

## How it works

### Background

A pangenome graph stores the variation across many haplotypes in one data structure, instead of describing every genome as a list of differences from a single linear reference such as GRCh38. Linear comparisons collapse human diversity into one path, so structural variants are often missed or misrepresented in diverse or repetitive regions. A graph encodes divergent sequence as alternate nodes and paths, which captures large insertions, deletions and rearrangements directly.

This project builds on PGGB (the PanGenome Graph Builder). PGGB runs in three stages. It aligns all input haplotypes against each other to find homologous regions, induces a variation graph from those alignments by collapsing shared sequence into common nodes, and then smooths and normalizes the graph with partial-order alignment, so that locally linear regions are represented cleanly and true structural variation stays visible as bubbles. The output is one graph plus a path for each input haplotype, usable for variant calling, alignment and comparative analysis. The all-pairs alignment grows roughly quadratically (O(n²)) with the number of haplotypes, and alignment, induction and smoothing all run over the full length of the input, so cost also grows with region size. Large builds soon exceed the runtime and memory of typical compute infrastructure. The goal here is to get around that scaling as sample count and region length increase.

### Approach

The monolithic build is split into smaller independent problems that run in parallel and are then reassembled. minimap2 maps the target interval onto each haplotype, the interval is cut into chunks with matching coordinates on every haplotype, PGGB builds a graph for each chunk in parallel, and the chunk graphs are stitched across their boundaries into one graph.

The stitched graph is validated against a monolithic PGGB graph built the standard way over the same interval and haplotypes. The checks cover topology, whether each haplotype path stays intact and contiguous across chunk boundaries, sequence content, and variant representation. For variants, both graphs are called and the callsets compared with truvari (precision, recall, F1). An assembly-based linear-reference SV callset against GRCh38 gives a second comparison point outside the graph pipeline.

### Pipeline flow

```mermaid
flowchart TD
    A["HPRC release 2 assemblies<br/>+ GRCh38"] --> B["Interval mapping<br/>pipeline/prepare/map_chromosome.py (minimap2)"]
    B --> C["Cut placement<br/>fixed windows, hotspots, random, SD-aware"]
    C --> D["Project each cut onto every haplotype<br/>pipeline/prepare/project_chunks.py"]
    B --> M["Monolithic PGGB<br/>pipeline/baseline/, scripts/run_pggb.py"]
    D --> P["Chunk PGGB, one job per chunk<br/>pipeline/parallel/, scripts/run_pggb.py"]
    P --> S["Stitch chunk graphs<br/>pipeline/merge/merge_graphs.py"]
    S --> V["Compare and score<br/>seams, paths, vg deconstruct + truvari,<br/>assembly truth, GIAB Q100"]
    M --> V
    V --> J["Result JSON<br/>docs/results/tier*.json, docs/results/tier4_runs/, docs/results/frontier_runs/"]
    J --> W["Web explorer and figures"]
```

Merge status: the overlap-aware stitch is on main (`pipeline/merge/merge_graphs.py`). `make demo` prints `Strategy: overlap_aware` and an EQUIVALENT 5-component graph. Disjoint union remains as a diagnostic strategy.

### Methods (pilot)

The pilot used four haplotype-resolved assemblies from HPRC Release 2 and GRCh38, restricted to a 1 Mb smoke-test interval on chr21 (chr21:20,000,000–21,000,000). Each haplotype assembly has its own coordinate system, so minimap2 first aligns each haplotype to GRCh38 and projects the interval boundaries onto the haplotype's own sequence, dropping mappings below MAPQ 20 or query coverage 0.90. samtools-based interval extraction and a custom multi-FASTA builder then produce the per-haplotype sequence for the interval. From this input two graphs are built. The monolithic baseline runs PGGB once over the full interval and all haplotypes in Docker (the pinned image is pggb commit 4225c6c, not the v0.6.0 release). The parallel graph cuts the same interval into overlapping 400 kb windows (50 kb pairwise overlap), extracts each haplotype's sub-sequence per chunk under a parent-locus constraint that rejects chunks spanning contig boundaries or with ambiguous strand orientation, and runs PGGB on each chunk independently with identical parameters. Local synthetic runs and real HPRC runs are orchestrated the same way: a Makefile drives local execution, and a matching set of DNAnexus applets and shell scripts stages inputs and launches the chunked and baseline jobs in the cloud.

Chunk graphs are handled with an in-house GFA data model and parser that supports the full GFA1 structure (headers, segments, links, paths, and the official W-line walk format) with round-trip parsing, serialization and file I/O. Reassembly has two strategies. A namespace-safe disjoint union concatenates chunk graphs without merging shared content and serves as a diagnostic baseline. The overlap-aware stitch, the project's core methodological contribution, finds each haplotype's common subpath in a chunk pair's overlap and welds matching segment IDs across the boundary into one continuous graph; a boundary report records per-haplotype stitch success and base-level identity at each seam. On synthetic data, `make demo` yields an EQUIVALENT 5-component graph with 2/2 boundaries passing. On HPRC release 2 data (chr21:20–21 Mb, 5 haplotypes, zero-overlap chunks), every haplotype path matches the monolithic build and truvari F1 against the monolithic callset is about 0.998 ([Tier 1](docs/tiers/TIER1_CONTROLS.md), [Tier 2](docs/tiers/TIER2.md)). Variants are called from both graphs with vg deconstruct and compared with truvari; the linear-reference SV callset for the same haplotypes is made with dipcall. A pytest suite spanning the GFA model, chunking, merging, interval mapping, pipeline orchestration and the benchmark kits covers the pipeline, and results are exported as compact JSON for a Next.js/React/TypeScript dashboard.

<img src="docs/pilot/methods-slide-1.png" width="800"><br>
<img src="docs/pilot/methods-slide-2.png" width="800">
<img src="docs/pilot/methods-slide-3.png" width="800"><br>

Full editable deck: [`docs/pilot/methods_results_slide.pptx`](docs/pilot/methods_results_slide.pptx)

## Experiments and reproducibility

### Experiment map

```mermaid
flowchart LR
    P["Pilot<br/>1 Mb, hotspots vs windows"] --> T1["Tier 1<br/>overlap vs placement"]
    T1 --> T2["Tier 2<br/>N up to 40, SD regions"]
    T2 --> T3["Tier 3<br/>truth calls, SD groups, 10 Mb"]
    T3 --> T4["Tier 4<br/>31 Mb arm, GIAB Q100"]
    T4 --> T5["Tier 5<br/>paralog-split cuts"]
    T4 --> F["Frontier<br/>E1, E2, validation,<br/>realistic tests, E3"]
    F --> F2["Frontier<br/>E4, E2b, E6"]
    F --> GB["Gene benchmark<br/>SMN1/SMN2, CYP2D6<br/>in development"]
    T5 --> PA["Paper draft<br/>docs/paper/"]
    F2 --> PA
```

### Where each experiment lives

| Step | Write-up | Scripts and workflow stage | Raw results |
|------|----------|---------|-------------|
| Pilot | [RECOMBINATION_CHUNKS.md](docs/tiers/RECOMBINATION_CHUNKS.md) | `pipeline/parallel/hotspot_chunks.py`, `pipeline/prepare/project_chunks.py`, `pipeline/benchmark/compare_chunking.py` | [docs/results/recombination_chunks_comparison.json](docs/results/recombination_chunks_comparison.json) |
| Tier 1 | [TIER1_CONTROLS.md](docs/tiers/TIER1_CONTROLS.md) | `pipeline/benchmark/run_tier1_controls.sh`, `pipeline/benchmark/seam_metrics.py` | [docs/results/tier1_controls.json](docs/results/tier1_controls.json) |
| Tier 2 | [TIER2.md](docs/tiers/TIER2.md) | [pipeline/benchmark/tier2/](pipeline/benchmark/tier2/) | [docs/results/tier2.json](docs/results/tier2.json) |
| Tier 3 | [TIER3.md](docs/tiers/TIER3.md) | [pipeline/benchmark/tier3/](pipeline/benchmark/tier3/) | [docs/results/tier3.json](docs/results/tier3.json), `docs/results/tier3_path_revisits_*.tsv` |
| Tier 4 | [TIER4.md](docs/tiers/TIER4.md) | [pipeline/benchmark/tier4/](pipeline/benchmark/tier4/); stages `tier4-arm`, `tier4-hard` | [docs/results/tier4_runs/](docs/results/tier4_runs/) |
| Tier 5 | [TIER5.md](docs/tiers/TIER5.md) | [pipeline/benchmark/tier5/paralog_cuts.py](pipeline/benchmark/tier5/paralog_cuts.py); manifests `r17/r22.{sdsplit,ctrl}.tsv` in `pipeline/benchmark/tier4/manifests/`; stage `tier4-cuts` | `docs/results/tier4_runs/tier4_cuts_*.json`, [docs/results/tier5/](docs/results/tier5/) (paralog pairs) |
| Frontier validation | [FRONTIER_PLAN.md](docs/frontier/FRONTIER_PLAN.md), [FRONTIER_E2.md](docs/frontier/FRONTIER_E2.md), [FRONTIER_E1.md](docs/frontier/FRONTIER_E1.md), [FRONTIER_VALIDATION.md](docs/frontier/FRONTIER_VALIDATION.md), [FRONTIER_HELDOUT.md](docs/frontier/FRONTIER_HELDOUT.md), [gate review](docs/frontier/FRONTIER_GATE1_REVIEW.md) | `pipeline/benchmark/frontier/`; stages `frontier-e2`, `frontier-e1b`, `frontier-plant`, `frontier-heldout`, `tier4-hard` with `pathwalk` | `docs/results/frontier_runs/`, `docs/results/tier4_runs/tier4_hard_n6_*_repe1.json` |
| Realistic test 1 | [FRONTIER_REALISTIC.md](docs/frontier/FRONTIER_REALISTIC.md); diagnosis [FRONTIER_GENOTYPING_NEXT.md](docs/frontier/FRONTIER_GENOTYPING_NEXT.md) | `pipeline/benchmark/frontier/realistic.py`, `realistic_shard.sh`; stages `frontier-realistic`, `frontier-diagnose` | `docs/results/frontier_runs/frontier_realistic_{rep1,rep2,combined}.json` |
| Realistic test 2 | [FRONTIER_REALISTIC2.md](docs/frontier/FRONTIER_REALISTIC2.md) | `pipeline/benchmark/frontier/masked_ref.sh`, `select_realistic2.py`, `tier4/haps_realistic2.tsv`; stage `frontier-realistic` with `masked_index=true` | `docs/results/frontier_runs/frontier_realistic_rept2.json` |
| E3 | [FRONTIER_E3.md](docs/frontier/FRONTIER_E3.md) | `pipeline/benchmark/frontier/select_e3.py`, `e3_offdiag.py`, `e3_paf.sh`, `e3_paf_filter.py`, `e3_labels.py`, `e3_mcproj.py`, `e3_analyse.py`, `e3c_compare.py`, `tier4/haps_e3.tsv`, `tier4/haps_e3_labels.tsv`; stages `frontier-e3-gonogo`, `tier4-e3`, `tier4-e3c` | `docs/results/frontier_runs/frontier_e3_gonogo_rep1.json`, `frontier_e3_p95k79_rep1.json`, `frontier_e3_p98k311_rep1.json`, `frontier_e3_p95k79_repspot1.json`, `frontier_e3_plant_rep1.json`, `frontier_e3c_pathwalk_*.json`; `docs/results/tier4_runs/tier4_e3_n40_*.json` |
| E4, E2b, E2c | [FRONTIER_E4.md](docs/frontier/FRONTIER_E4.md) (pre-registered, frozen 2026-12-13) | `pipeline/benchmark/frontier/e4.py`, `e4_analyse.py`, `e2b.py`, `e2c.sh`; stages `keep-artifacts`, `frontier-e4` | `docs/results/frontier_runs/frontier_e4_rep1.json` (result), `frontier_e4_dryrun.json` (pre-freeze dry run) |
| E6 | [FRONTIER_E6.md](docs/frontier/FRONTIER_E6.md) (analysis plan fixed before the runs, run 2026-12-13) | `pipeline/benchmark/frontier/select_e6.py`, `e6.py`, `tier4/haps_e6.tsv`; stages `tier4-e6`, `frontier-e6-compare` | `docs/results/frontier_runs/frontier_e6.json` (result), `docs/results/tier4_runs/tier4_e6_n100_p98k311_rep1.json`, `_rep2.json` |
| Gene benchmark (SMN1/SMN2, CYP2D6) | [FRONTIER_GENE_BENCHMARK.md](docs/frontier/FRONTIER_GENE_BENCHMARK.md) (protocol 0.1, in development, no accuracy results; the pilot ran at CYP2D6, short reads cannot tell SMN1 from SMN2, and long reads can without a graph) | [pipeline/benchmark/frontier/gene_benchmark/](pipeline/benchmark/frontier/gene_benchmark/); runs on Kaggle or Google Cloud | [docs/results/gene_benchmark/](docs/results/gene_benchmark/) (baseline replay, counts, calibration, export checks, pilot gate, long-read counts, costs; no accuracy result) |
| README figures and table | [docs/figures/README.md](docs/figures/README.md) | `scripts/make_readme_figures.py`, `scripts/readme_glance.py` | [docs/figures/source-data/](docs/figures/source-data/) |
| Paper figures | [docs/paper/manuscript.md](docs/paper/manuscript.md) | `scripts/make_paper_figures.py` | [docs/paper/figures/](docs/paper/figures/) |

Each write-up lists the commands it was run with.

### Pilot benchmark on DNAnexus (Aug 28 2026)

| Metric | Value |
|--------|-------|
| Region | GRCh38 chr21:20,000,000–21,000,000 (1,000,000 bp) |
| Haplotypes | 5 (GRCh38 + HG00673/733 paternal+maternal) |
| Baseline nodes | 10,389 |
| Baseline edges | 14,185 |
| Baseline wall time | 327s (5.5 min) on `mem3_ssd1_v2_x16` |
| Parallel wall time | 272s (4.5 min), 1.20× speedup |
| PGGB | commit 4225c6c (ghcr.io build of 2026-07-24; not the v0.6.0 release), pinned `sha256:44f3563c`, -K 19, -k 29 |
| Chunk status | ✅ Rebuilt Nov 2026 with zero-overlap chunks projected onto every haplotype ([Tier 1](docs/tiers/TIER1_CONTROLS.md)) |
| Stitch / Truvari | ✅ Every haplotype path identical to the monolithic build; truvari F1 ≈ 0.998 vs monolithic ([Tier 1](docs/tiers/TIER1_CONTROLS.md), [Tier 2](docs/tiers/TIER2.md)) |

The pilot's own charts are superseded by the [results figures](#results-figures) above and kept for the record: [results_1.png](docs/pilot/results_1.png) and [results_2.png](docs/pilot/results_2.png), plus four HTML charts.

- [Speed comparison](docs/pilot/speed_comparison.html): monolithic vs. chunked, sequential vs. parallel
- [Speed vs. accuracy](docs/pilot/speed_vs_accuracy.html): F1 against wall time
- [Scaling by sample count](docs/pilot/scaling_by_sample_count.html): projected, O(N²) model
- [Scaling by genome length](docs/pilot/scaling_by_genome_length.html): projected, linear fit to real data

### Running the long experiments on GitHub

Long runs go on GitHub Actions from a pushed branch. `.github/workflows/experiment.yml` runs them: open the Actions tab, pick **Experiment**, choose a stage and a branch.

```mermaid
flowchart LR
    D["workflow_dispatch<br/>stage, branch, inputs"] --> F["Fan-out jobs<br/>one per sample, chunk and graph"]
    F --> G["Build and score<br/>pinned PGGB image"]
    G --> S["Summary job"]
    S -->|"claude/ branch"| C["Commit summary JSON<br/>docs/results/tier4_runs/, docs/results/frontier_runs/"]
    S --> A["Artifacts<br/>JSON, TSV, logs"]
```

- **Tier 3** stages (`tier3-e1e2`, `tier3-e4`, `tier3-scaling`) take hours; their JSON, TSV and log outputs come back as an artifact.
- **Tier 4** fans out: stage `tier4-arm` (input `n` = 6, 20 or 40) or `tier4-hard`, with `pggb` = `p90` or `p98` and a replicate label, runs one job per sample, one per chunk and one per graph, and commits a summary JSON to `docs/results/tier4_runs/` when the branch is a `claude/` branch.
- **Tier 5:** stage `tier4-cuts` builds mono, windows0, sdsplit and ctrl for 17q21.31 and 22q11.2 at 6 haplotypes, with the same `pggb` and replicate inputs.
- **Frontier** stages are listed in the table above.

### haploblocks.org data and the AWS kit

[data.haploblocks.org](https://data.haploblocks.org) splits each 1000 Genomes chromosome (2,548 samples, 5,096 haplotypes) into blocks between recombination hotspots. The sequences are VCF-derived consensus, so they carry few SVs, but many haplotypes in a block are identical. `pipeline/haploblocks/prepare_block.py --dedupe` keeps one copy of each, which on a 4.6 kb chr22 block cut 5,096 haplotypes to 318 sequences and gave the same graph 3.5-5x faster. Blocks this short need `-s 1000` (`config/haploblocks.yaml`); the default `-s 5000` fails below 5 kb. `aws/` holds an AWS Batch (Spot) stack that runs one block per array task; see [aws/README.md](aws/README.md) for the steps and cost controls.

## Web explorer

The site is a Next.js 16 + React 19 + TypeScript app and needs Node.js 20.9 or newer. Since November 2026 it presents the Tier 1-4 results first: a genome-browser hero of the 31 Mb chr21 arm (29 chunks, peak memory chunked vs monolithic), Tier 4 cost and accuracy charts, the hard-region results at `-p 98`, the cut-placement controls, then the Cytoscape.js graph explorer. Design notes: `web/DESIGN.md`.

```bash
cd web
npm ci          # install dependencies
npm run dev     # start dev server at http://localhost:3000
npm run build   # production build
```

### Data architecture

The site reads two kinds of static JSON. Neither holds sequences, and both are built offline.

```mermaid
flowchart TD
    subgraph results["Results pages"]
        R1["docs/results/tier*.json<br/>docs/results/recombination_chunks_comparison.json<br/>docs/results/tier4_runs/*.json"] --> R2["scripts/build_site_results.py"]
        R2 --> R3["web/public/data/results.json"]
        R3 -.->|"stale file fails"| R4["tests/test_site_results.py"]
    end
    subgraph explorer["Graph explorer"]
        G1["DNAnexus or local GFA results<br/>(offline, never sent to the browser)"] --> G2["pipeline/export/build_web_dataset.py<br/>bounded compact JSON, no GFA/FASTA/VCF"]
        G2 --> G3["results/web/<br/>manifest.json, overview.json, graphs/"]
        G3 --> G4["scripts/sync_web_results.py<br/>genomic-content and size guards"]
        G4 --> G5["web/public/data/"]
    end
    R3 --> N["Next.js + Cytoscape.js site"]
    G5 --> N
```

- Every number on the results pages comes from `web/public/data/results.json`. Rerun `python3 scripts/build_site_results.py` after adding results; `tests/test_site_results.py` fails if the file is stale.
- `manifest.json`: sample/haplotype discovery, pipeline status, graph metrics.
- `overview.json`: chunk coordinate windows.
- `graphs/<graph>/<sample>_<hap>.json`: bounded per-haplotype subgraph (selected path + one-hop branches). It holds node ids, lengths, degree, and path/reference membership only, with no nucleotide sequences.

### Sample selection

Select a sample (GRCh38, HG00673, HG00733) and haplotype (reference / paternal / maternal). Each selection lazy-loads only its compact JSON. The explorer supports graph selection (Baseline vs Merged), zoom/pan, fit/reset, node search, a node/edge inspector, and reference/branch highlighting.

### Deploy

A push to main that changes the website publishes it on [GitHub Pages](https://khoivd-dot.github.io/linear-scaling-pangenome-sv/). For a copy on Vercel:

```bash
cd web
npx vercel --prod
```

Only static compact JSON is served; no DNAnexus credentials or raw genomics files reach the browser.

## Configuration

| Parameter | File | Default | Description |
|-----------|------|---------|-------------|
| target.chromosome | config/pipeline.yaml | chr21 | Target chromosome |
| target.start/end | config/pipeline.yaml | 20000000-21000000 | Smoke interval (0-based half-open) |
| mapping.min_query_coverage | config/pipeline.yaml | 0.90 | Minimum query coverage |
| mapping.min_mapq | config/pipeline.yaml | 20 | Minimum MAPQ |
| parallel.chunk_size_bp | config/pipeline.yaml | 400000 | Chunk size in bp |
| parallel.overlap_bp | config/pipeline.yaml | 50000 | Pairwise overlap between chunks |
| pggb.threads | config/pipeline.yaml | 8 | PGGB thread count |
| pggb.params.transclose_batch | config/pipeline.yaml | 100000000 | seqwish `-B`; must exceed the total input bp (see docs/tiers/TIER2.md) |
| pggb.params.segment_length | config/haploblocks.yaml | 1000 | `-s` for haploblocks.org blocks, which can be under 5 kb |

## DNAnexus

Real HPRC runs use two applets, `pggb_chunk` and `pggb_baseline`, on instance type `mem3_ssd1_v2_x16`. Operations details are in [docs/methods/DNANEXUS.md](docs/methods/DNANEXUS.md).

```bash
# Inside DNAnexus Cloud Workstation:
cd ~/pangenome-parallel
git pull origin main
bash dnanexus/setup_workstation.sh   # One-time setup
bash dnanexus/run_pipeline.sh --upload  # Full pipeline
```

## Repository structure

```mermaid
flowchart LR
    root(("repo")) --> cfg["config/<br/>pipeline YAML"]
    root --> pipe["pipeline/<br/>the method"]
    root --> scr["scripts/<br/>runners, figures, site data"]
    root --> docs["docs/"]
    root --> tests["tests/<br/>pytest suite"]
    root --> web["web/<br/>Next.js site"]
    root --> ops["dnanexus/, aws/,<br/>.github/workflows/"]
    pipe --> p1["prepare/ parallel/ baseline/<br/>merge/ linear/ export/"]
    pipe --> p2["benchmark/<br/>tier2-5, frontier"]
    docs --> d1["tiers/<br/>pilot and Tier 1-5 write-ups"]
    docs --> d2["frontier/<br/>SD calling and genotyping write-ups"]
    docs --> d3["results/<br/>result JSON and TSV, one JSON per GitHub run"]
    docs --> d4["figures/, paper/<br/>generated figures, manuscript"]
    docs --> d5["methods/, history/,<br/>pilot/, upstream/"]
```

| Path | What it holds |
|------|---------------|
| `config/` | Pipeline configuration (`pipeline.yaml`, `haploblocks.yaml`) |
| `pipeline/prepare/` | `map_chromosome.py` (minimap2 interval mapping), `faidx_utils.py` (samtools interval extraction), `prepare_sequences.py` (multi-FASTA builder), `project_chunks.py` (projects reference cuts onto each haplotype) |
| `pipeline/parallel/` | `make_chunks.py` (overlapping chunks), `build_all_chunks.py` (chunk FASTA builder), `hotspot_chunks.py` (zero-overlap chunks cut at recombination hotspots) |
| `pipeline/baseline/build_baseline.sh` | Monolithic PGGB via Docker |
| `pipeline/merge/` | `gfa.py` (GFA data model, core library), `merge_graphs.py` (merge strategies) |
| `pipeline/linear/` | dipcall and SVIM-asm linear-reference SV calls |
| `pipeline/benchmark/` | Stats, path comparison and reports; `compare_chunking.py` (topology, paths, variants), `seam_metrics.py` (extra sequence and errors by distance to a cut) |
| `pipeline/benchmark/tier2/` … `tier5/` | Per-tier kits: scaling and hard regions (tier2); truth set, scoring, SD groups, 10 Mb and replicates (tier3); chr21 arm and HG002/GIAB kit with manifests, projection, fan-out build and scoring (tier4); paralog-split cuts (tier5) |
| `pipeline/benchmark/frontier/` | Path-walk caller, planted variants, held-out and realistic PanGenie tests, E3 filters and analysis, E4 map and analysis, E2b locus consistency, E2c partition script |
| `pipeline/benchmark/frontier/gene_benchmark/` | SMN1/SMN2 and CYP2D6 benchmark: shared names and row contracts (`schema.py`), cost ceiling (`budget.py`), eligibility and reference rules (`eligibility.py`, `anchors.py`, `reference.py`, `release3_people.py`), arms, copy readout and pilot (`arms.py`, `copy_evidence.py`, `locus_pilot.sh`), the long-read count at SMN (`molecule_reach.py`) and SMN from long reads alone (`smn_long_reads.py`, `smn_long_reads_result.py`), the same question at other genes with near-identical copies (`gene_pairs.py`, `gene_pairs_reads.py`), specialist callers (`smn.py`, `cyp2d6.py`), scoring (`bundle.py`, `match.py`, `score.py`, `check_results.py`, `calibrate.py`) |
| `pipeline/benchmark/frontier/region_screen/`, `region_score.py`, `region_calls.py`, `region_genes.py` | Study of duplicated regions with short reads: the reference-only screen (`region_screen.py`, `unique_words.c`), the check on the panel people's assemblies (`region_people.py`), the four panels (`region_panels.sh`, `region_panels.py`), genotyping of the development people and the cost forecast (`region_genotypes.sh`, `region_genotypes.py`), the trial of one standard `vg` command (`region_cluster.py`), Locityper with this project's panel (`region_locityper.sh`, `region_locityper.py`), Parascopy (`region_parascopy.sh`, `region_parascopy.py`) and ctyper (`region_ctyper.py`), stretches that Flagger marks as doubtful (`region_flagged.py`), how much a score depends on the truth (`region_truths.py`), genotypes turned back into sequence and scored (`region_calls.py`), the table by gene (`region_genes.py`), scoring and study size (`region_score.py`) |
| `pipeline/export/` | `build_web_dataset.py` (GFA → bounded web JSON) and web-data helpers |
| `pipeline/haploblocks/prepare_block.py` | haploblocks.org block → PanSN FASTA, optional dedupe |
| `scripts/` | `run_pggb.py` (canonical PGGB runner, reads config), `fetch_hprc_index.py` (official HPRC release 2 index), `download_hprc.py` (download with gzip validation), `prepare_reference.sh` (GRCh38 chr21 from DNAnexus/NCBI), `setup_demo.py` (synthetic end-to-end demo), `check_environment.sh` (tiered environment checker), `build_site_results.py`, `make_readme_figures.py` (README figures), `readme_glance.py` (README results table), `make_paper_figures.py` |
| `.github/workflows/experiment.yml` | Long benchmark runs on GitHub runners (manual dispatch) |
| `dnanexus/` | Applets `pggb_chunk` and `pggb_baseline`; `run_pipeline.sh` (master orchestrator), `run_parallel_chunks.sh`, `stage_inputs.sh`, `setup_workstation.sh` |
| `aws/` | AWS Batch kit for haploblocks.org blocks |
| `web/` | Next.js + React + TypeScript site |
| `docs/README.md` | Index of every write-up, with its question and result files |
| `docs/tiers/` | Pilot and Tier 1-5 write-ups (`RECOMBINATION_CHUNKS.md`, `TIER1_CONTROLS.md`, `TIER2.md` … `TIER5.md`) |
| `docs/frontier/` | Frontier write-ups, pre-registrations and advisor reviews (`FRONTIER_*.md`) |
| `docs/results/` | Result data: `tier1_controls.json`, `tier2.json`, `tier3.json`, `tier3_path_revisits_*.tsv`, `recombination_chunks_comparison.json`, `tier4_runs/` and `frontier_runs/` (one JSON per GitHub run, committed by the workflow), `tier5/` (paralog pairs), `gene_benchmark/` (baseline replay, archive digests, eligibility and variant counts, scoring calibration, export checks, the CYP2D6 pilot gate, the long-read counts for SMN, the measured cost of reading SMN and of ctyper, and what long reads found at SMN in development people and in the check on new ones), `region_screen.json`, `region_people.json`, `region_people_all.json`, `region_main_regions.json`, `region_truths_compared.json`, `region_panels_development.json`, `region_panels_main.json`, `region_genotypes_development.json`, `region_genotypes_main.json`, `region_scores_development.json`, `region_tool_locityper.json`, `region_tool_parascopy.json`, `region_tool_ctyper.json` and `region_study_size.json` (duplicated regions that short reads can test, which of them assemblies cross, the final list, how far two ways of making the truth agree, how faithful and costly the panels are, what genotyping ten people cost, whether the genotypes of the main test are complete, how the panels score on them, what Locityper, Parascopy and ctyper need, and how many regions a study needs) |
| `docs/figures/` | README figures, legends and source data (generated) |
| `docs/paper/` | Manuscript source and generated draft, evidence ledger scripts, verified references, figures |
| `docs/methods/` | Methods, architecture, static-results architecture, demo walkthrough, guide to running path-walk on your own graph, DNAnexus operations |
| `docs/history/` | Hackathon plan, task breakdown, audits, zero-edge root cause, merge notes |
| `docs/pilot/` | Pilot slides, decks and charts (August 2026) |
| `docs/upstream/` | Draft bug reports for pggb and vcfbub (not posted) |
| `tests/` | 904 pytest tests |

## Current state

`python3 -m pytest -q` reports 888 passed, 16 skipped (2026-12-26, cloud container with pysam and mappy installed; two skips need samtools, six need minimap2, five need both, two need igzip and one needs rtg). Without pysam and mappy, 741 pass and 54 skip.

| Component | Status | Notes |
|-----------|--------|-------|
| GFA data model | ✅ | Header, Segment, Link, Path, Walk (official W-line, no step_count) |
| GFA parser | ✅ | Parse, dump, roundtrip, file I/O |
| Chunking | ✅ | Overlapping chunks, configurable pairwise overlap; zero-overlap hotspot chunks (`hotspot_chunks.py`) |
| Per-haplotype cut projection | ✅ | `project_chunks.py`: chained minimap2 alignment, same cut on every haplotype |
| Merge (disjoint union) | ✅ | Namespace-safe concatenation, diagnostic only |
| Overlap-aware stitch | ✅ | `overlap_aware_stitch()`; `make demo` EQUIVALENT, 5 components |
| Synthetic demo | ✅ | `make demo` generates full vertical slice |
| Tests | ✅ | GFA, chunking, merge (`tests/test_merge.py`), PGGB config, web dataset export, interval mapping, W-line, provenance, graph stats, hotspot chunks, cut projection, touching-chunk stitch, haploblocks, Tier 4 manifests and projection, site results, path-walk calling, planted variants, held-out and realistic tests, E3 filters, E4 map and tests, E2b locus consistency, E6 edit-distance parsing, gene benchmark contracts, scoring, arms, long-read reach and cost ceiling, SMN from long reads, region screen, panels, genotypes, Locityper, gene table and scoring, the local build, workflow and cloud scripts, README table and links |
| Web explorer | ✅ Interactive | Cytoscape.js graph, sample/haplotype selector, inspector, 4 tabs, real JSON loading |
| Web dataset export | ✅ | `pipeline/export/build_web_dataset.py`: GFA → bounded compact JSON (no sequences) |
| Web JSON guard | ✅ | `guard_no_genomic()` blocks GFA/FASTA/VCF/BAM/CRAM; `WEB_MAX_FILE_MB` size guard |
| DNAnexus applets | ✅ Built | `pggb_chunk` + `pggb_baseline`, instance `mem3_ssd1_v2_x16` |
| DNAnexus dry-run | ✅ | 3 chunks validated, FATAL checks verified |
| Graph statistics | ✅ | Full topology, comparison, TSV export |
| Environment checker | ✅ | Pipeline-tiered: REQUIRED / CONTAINER / WEB_OPTIONAL |
| Stitch boundary validation | ✅ | `results/merge/boundary_report.tsv`; per-haplotype PASS/FAIL |
| Equivalence validation | ✅ | `make demo` EQUIVALENT; 1 Mb HPRC windowed stitch EQUIVALENT; independent zero-overlap chunk builds on HPRC chr21:20-21 Mb keep every haplotype path identical to monolithic ([Tier 1](docs/tiers/TIER1_CONTROLS.md)) |
| Variant comparison | ✅ | `vg deconstruct` + truvari; F1 ≈ 0.998 vs monolithic ([Tier 1](docs/tiers/TIER1_CONTROLS.md), [Tier 2](docs/tiers/TIER2.md)); truth-set scoring in [Tier 3](docs/tiers/TIER3.md) and [Tier 4](docs/tiers/TIER4.md) |
| Results figures | ✅ | `scripts/make_readme_figures.py` → `docs/figures/` (Figures 1-7, legends, source data); `scripts/readme_glance.py` → results table |
| E3 | ✅ Done (negative) | Claim dropped; results and two deviations in [FRONTIER_E3.md](docs/frontier/FRONTIER_E3.md) |
| E4, E2b, E2c | ✅ Done | E4 passes narrowly (AUC 0.710) but does not separate from the SD annotation; E2b finds two thirds of SD node sequence placed at two or more GRCh38 loci; E2c not run ([FRONTIER_E4.md](docs/frontier/FRONTIER_E4.md)) |
| E6 | ✅ Done | 100 haplotypes at 17q21.31: `-x auto` halves CPU time at no F1 cost beyond noise but saves no memory; chunking cuts peak memory to 0.39; replicate builds differ by 880 (mono) and 300 (chunked) node-boundary edits per Mb, layouts by about 6,400 ([FRONTIER_E6.md](docs/frontier/FRONTIER_E6.md)) |
| Gene benchmark | 🟡 In development | CYP2D6 pilot scored on four people; path-walk at SMN closed, since long reads need no graph there; SMN with long reads passed its check on new people; both main runs have started and have no result yet; nothing registered ([FRONTIER_GENE_BENCHMARK.md](docs/frontier/FRONTIER_GENE_BENCHMARK.md)) |
| Paper | 🟡 Draft, not ready | Target: one Research article for Genome Biology, bioRxiv preprint first. Draft revised and reviewed once ([manuscript.md](docs/paper/manuscript.md)). Still owed: final figures, Additional file 1, path-walk method details, archived release DOI, venue formatting, and the authors' declarations (affiliations, funding, competing interests, contributions, AI-use wording); 12 `[MISSING]` items in all ([verification-report.md](docs/paper/verification-report.md)) |

## Team

| Person | Primary area |
|--------|-------------|
| Nhat Quang Tran | Pipeline architecture + graph merging |
| Michael Olufemi | Pangenome graph construction |
| Dang Khoi Vu | Pipeline + linear/assembly workflow |
| Ali Rizvi | Pipeline + DNAnexus + integration + web |
| Alexander W. Lehr | Documentation + presentation |
| Lex | PGGB benchmarking |

Paper authors, in order: Nhat Quang Tran, Dang Khoi Vu, Michael Olufemi, Alexander W. Lehr, Ali Rizvi ([docs/paper/manuscript.md](docs/paper/manuscript.md)). The pipeline is a shared technical responsibility; everyone implements and troubleshoots it. The original hackathon task plan (who did what, pre-submission tasks, timeline, stitch algorithm notes and submission checklist) is kept in [docs/history/HACKATHON_PLAN.md](docs/history/HACKATHON_PLAN.md), with the full task breakdown in [docs/history/TASK_BREAKDOWN.md](docs/history/TASK_BREAKDOWN.md).

## License

MIT, see [LICENSE](LICENSE). One file is not covered by it: `pipeline/benchmark/frontier/gene_benchmark/cyp2d6_pharmvar.tsv` is adapted from the [PharmVar](https://www.pharmvar.org) database and is under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). PharmVar's terms also limit the data to research use and forbid selling it.

GitHub: https://github.com/collaborativebioinformatics/linear-scaling-pangenome-sv
