# Results in detail

Every finding, figure and failed test of the project, in the order in which the questions came up. The short version is the [top-level README](../README.md), which also explains the [words used here](../README.md#words-used-here).

- [All results in one table](#all-results-in-one-table)
- [Part 1. Building a graph in pieces](#part-1-building-a-graph-in-pieces): Figure 1
- [Part 2. Reading variants inside duplicated DNA](#part-2-reading-variants-inside-duplicated-dna): Figures 2 and 3
- [Part 3. Putting a change on the right copy](#part-3-putting-a-change-on-the-right-copy): Figures 4 to 18
- [Paper draft](#paper-draft)

The figures are drawn by `python3 scripts/make_readme_figures.py` from the committed result files. Their full legends, with every source file named, are in [figures/README.md](figures/README.md), and the numbers behind each panel are CSV files in [figures/source-data/](figures/source-data/). Editable SVGs sit next to the PNGs.

## All results in one table

SD means segmental duplication, and in-SD F1 is the accuracy of variant calls inside one, from 0 to 1. This table is written by `python3 scripts/readme_glance.py` from the committed result files. "Pre-registered" means the pass rule was fixed before the run.

<!-- glance:start (scripts/readme_glance.py) -->
| Question | Answer | Numbers | Figure | Write-up |
|---|---|---|---|---|
| Do chunk seams add sequence? | Only when chunks overlap | +4,697 to +4,744 bp with 50 kb overlap; -93 to +163 bp over 20 random zero-overlap cut sets | [1a](#figure-1) | [Tier 1](tiers/TIER1_CONTROLS.md) |
| Does chunking save memory on a 31 Mb arm? | Yes | 6 haplotypes: 0.97 GB per chunk against 12.1 GB. 40 haplotypes: 2.96 GB per chunk; the monolithic build gave no result on a 16 GB runner | [1d](#figure-1) | [Tier 4](tiers/TIER4.md) |
| Are chunked graphs worse inside duplications? | No, better under `vg deconstruct` | 22q11.2, `-p 98`, in-SD F1 0.945 and 0.947 chunked, 0.869 and 0.869 monolithic (two replicates) | [2a](#figure-2) | [Tier 5](tiers/TIER5.md) |
| Do path-walk panels genotype duplications better? Pre-registered, first test | Claim dropped | Better in 8 of 11 held-out people; median F1 gain +0.037, 95% interval of the mean -0.022 to +0.047 | none | [Realistic 1](frontier/FRONTIER_REALISTIC.md) |
| Do path-walk panels genotype duplications better? Pre-registered, second test, region-masked index | Claim survives | Better in 11 of 11 held-out people; median F1 gain +0.060, 95% interval of the mean +0.038 to +0.080 | [2c-d](#figure-2) | [Realistic 2](frontier/FRONTIER_REALISTIC2.md) |
| Can a filter on the alignments reduce paralog merging without chunking? Pre-registered | Claim dropped | Median in-SD F1 gain +0.004 at 17q21.31; the rule asked for +0.05 | [3a](#figure-3) | [E3](frontier/FRONTIER_E3.md) |
| Does a map of excess copies mark the windows with most call errors? Pre-registered | Passes narrowly, adds nothing over the SD annotation | AUC 0.710 (bar 0.70); the SD annotation alone gives 0.741 | [3b](#figure-3) | [E4](frontier/FRONTIER_E4.md) |
| What saves resources at 100 haplotypes? | Chunking saves memory, `-x auto` saves time | Chunks peak at 0.39 and 0.39 of the monolithic memory; `-x auto` uses 0.48 and 0.70 of its CPU time (two replicates) | [3c](#figure-3) | [E6](frontier/FRONTIER_E6.md) |
| Does path-walk place CYP2D6 variants on the right gene copy more often? Pilot | Open: 4 people cannot show a gain | 166 variants on the correct copy against 165, a mean gain of 0.6 points | [4a](#figure-4) | [Pilot](frontier/FRONTIER_GENE_PILOT_GATE.md#result-at-cyp2d6) |
| Can short reads place a variant on SMN1 or SMN2? | Not with this readout | No sequence of 31, 51 or 71 bases is in 90% of one gene's copies and in none of the other's (71 assembled copies) | [4b](#figure-4) | [Gene arms](frontier/FRONTIER_GENE_ARMS.md#no-k-mer-inside-the-genes-tells-smn1-from-smn2) |
| Does the graph help place SMN variants when reads are long? Simulated | No, long reads name the gene without it | Molecules with N50 100 kb place 99.98% of variants with no panel; the path-walk panel places at most 0.02% that the standard panel does not (cut from the assembled copies of 20 people, no real read opened) | [5a-b](#figure-5) | [Long-read arms](frontier/FRONTIER_GENE_LONG_READS_ARMS.md) |
| Do real long reads put SMN variants on the right gene, without a graph? Main result, compared once by rules fixed before | Yes, in 32 new people | 1,230 of 1,233 checkable changes on the right gene, 0 on the wrong one, 9 false calls. Mean over people 99.8%, 95% interval 99.5 to 100%. Ordinary mapping of the same reads: 1,052 right and 70 wrong. In 5 of 69 assembled copies of other people the wider surroundings name the other gene, an uncertainty that these numbers leave out | [11](#figure-11) | [SMN long reads](frontier/FRONTIER_SMN_LONG_READS.md#result-in-32-new-people) |
| The check before it, on people the steps had not seen. Limits fixed before the reads were opened | Passed | 313 of 316 checkable changes on the right gene and 0 on the wrong one in 9 people; ordinary mapping of the same reads: 238 and 23. Changes in repeats are not counted, and the people are not a random sample | [8](#figure-8) | [SMN long reads](frontier/FRONTIER_SMN_LONG_READS.md#result-pass) |
| Which duplicated regions can short reads test at all? Rule fixed before the run | Most, judged by the reference alone | 226 of 273 regions have a readable share of at least 20%; all 4 places with a known answer came out as expected. It does not show whether path-walk helps there | [6](#figure-6) | [Region screen](frontier/FRONTIER_DUPLICATED_REGIONS.md) |
| Which panel keeps most of what the assemblies carry in duplicated regions? 62 regions of the main test | Path-walk with `--exact` and HPRC's route keep nearly the same; the standard export loses more | Changed pieces spelled exactly: 99.6% (path-walk `--exact`), 99.1% (HPRC's route), 97.0% (standard export). Counted without reads, so this does not show which one genotypes best | [7c](#figure-7) | [Region panels](frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md#result-the-62-regions-of-the-main-test) |
| Is a path-walk panel no worse than HPRC's route for short reads, across 60 random duplicated regions? Main test, rules fixed before | Not settled, so not shown | Mean F1 difference over 25 new people -0.8 points, 95% interval -2.6 to +1.0; the whole interval had to lie above -1. Path-walk is ahead in 25 regions and behind in 31. Against the standard export, described only: -0.4 (-2.5 to +1.6), so no gain may be claimed | [12](#figure-12) | [Main test](frontier/FRONTIER_DUPLICATED_REGIONS_RESULT.md) |
| Does another program, Locityper, do better than path-walk in the genes of the main test? 188 genes, 25 people | No sign that it is better | Locityper puts more changes on the right copy when each method has its own quality limit (+6.5 points, 17.0% wrong findings against 6.2%), and about as many without a limit (+0.5 points, 17.0% wrong findings against 8.7%) | [15](#figure-15) | [Other tools](frontier/FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md) |
| Does another program, ctyper, do better than path-walk in the genes that it covers? 167 genes, 25 people | No sign that it is better | ctyper puts more changes on the right copy when each method has its own quality limit (+4.6 points, 10.5% wrong findings against 6.6%), and there is no clear difference without a limit (-1.7 points, 10.5% wrong findings against 9.2%). Parascopy is still to come | [18](#figure-18) | [Other tools](frontier/FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md#ctyper) |
| Does path-walk's panel gain if rare calls over 10 kb are set aside? Development only: ten people used before, 21 regions picked for it | Yes there, and HPRC's panel gains too | Mean F1 +10.1 points for path-walk's panel (95% interval over regions +2.5 to +17.6) and +3.6 for HPRC's. One region loses 7.6 points. It does not change the main test and supports no claim about other regions or people | [14](#figure-14) | [Smaller sites](frontier/FRONTIER_DUPLICATED_REGIONS_SITES.md#result) |
| Does it help to join the two files of that step into one? Same people and regions | No, not taken | One region gains 5.9 points and another loses 6.9, where the deletions themselves were called wrongly. Mean -0.1 points | [16](#figure-16) | [Joined file](frontier/FRONTIER_DUPLICATED_REGIONS_JOINED.md#result) |
| Does the standard export lose accuracy because sites with over 20% missing genotypes are dropped? Development only: ten people used before, 19 regions | Open | Without the limit it gains 0.88 points of F1 on average (95% interval -0.05 to +1.81), but the median region gains 0.03. The limit stays | [16](#figure-16) | [Missing genotypes](frontier/FRONTIER_DUPLICATED_REGIONS_MISSING.md#result) |
| Would a panel of 100 haplotypes hold more of a person's changes than one of 40? Development only: ten people used before, 21 regions | Yes, by a count without reads | The share of true single-base changes that no panel haplotype has falls from 5.26% to 2.84%, by 2.43 points on average and 2.10 in the median region (the rules asked for 2 and 1). It does not show that genotypes get better | [17](#figure-17) | [Larger panel](frontier/FRONTIER_DUPLICATED_REGIONS_LARGER_PANEL.md#result) |
| Which panel genotypes duplicated regions best from short reads? Development only, three regions | Path-walk with `--exact` and HPRC's route were level; no evidence for a panel | Mean F1 difference over ten people: -0.1 points against HPRC's route and +1.0 against the standard export. The main test did not confirm the lead over the export | [9](#figure-9) | [Region scoring](frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-ten-development-people-show) |
| At which other disease genes with a near-identical copy can the long-read method of SMN be tried? Rule fixed before the count | 8 of 10, judged by assemblies alone | *CYP2D6*, *CYP21A2*, *TNXB*, *PMS2*, *STRC*, *OTOA*, *IKBKG* and *GBA1*. *HBA2* has only 5 changes to check, and at *NCF1* the surroundings disagree about the gene's name. This count does not show how well the method works there | [10](#figure-10) | [Gene pairs](frontier/FRONTIER_GENE_PAIRS.md#result-of-the-count) |
| Does the long-read method of SMN work at these eight genes? Development only, twelve people, before and after two repairs | At 4 yes, in these people. The other 4 are within the limits only after the repairs | Wrong claims, first: 1.0 to 2.1% at *TNXB*, *PMS2*, *OTOA*, *IKBKG*; 6.0 to 21.7% at *CYP2D6*, *CYP21A2*, *STRC*, *GBA1* (limit 5%). After the repairs: 0.3 to 4.8%, but 8.1% on *GBA1* itself. The faults were found in the same people, so new people are needed | [13](#figure-13) | [Gene pairs](frontier/FRONTIER_GENE_PAIRS.md#second-comparison-after-the-repair) |
<!-- glance:end -->

## Part 1. Building a graph in pieces

<a id="figure-1"></a>

![Figure 1: chunk seams and the cost of building a chromosome arm](figures/figure-1.png)

**Figure 1. Chunk seams and the cost of building a chromosome arm.** **a**, Extra node sequence in the stitched graph relative to the monolithic graph, chr21:20-21 Mb: only overlapping windows add sequence. **b**, Truvari F1 against the monolithic callset; hotspot layouts fall inside the spread of 20 random cut sets. **c**, CPU-seconds per Mb per haplotype on the 31 Mb chr21 long arm. **d**, Peak memory of the largest build; the monolithic build gave no result at 20 and 40 haplotypes on a 16 GB runner.

These runs ask whether the place you cut a region changes the stitched graph. Unless noted, all ran on the 4 vCPU cloud container with the pinned PGGB image (pggb commit 4225c6c, ghcr.io build of 2026-07-24), real HPRC release 2 assemblies, and GRCh38 chr21:20-21 Mb.

| Step | Question | Finding | Write-up |
|------|----------|---------|----------|
| Pilot | Do cuts at recombination hotspots (haploblocks.org) beat fixed 400 kb windows? | Hotspot chunks looked closer to monolithic (+14 bp of node sequence vs +4,723 bp). | [RECOMBINATION_CHUNKS.md](tiers/RECOMBINATION_CHUNKS.md) |
| Tier 1 | Was that the hotspots, or the 50 kb overlap the windows had? | The overlap. Zero-overlap cuts anywhere (fixed, shifted or 20 random sets) leave no extra sequence at the seams, and hotspot cuts score at the random median (F1 0.9985 vs 0.9984). | [TIER1_CONTROLS.md](tiers/TIER1_CONTROLS.md) |
| Tier 2 | Does that hold at more haplotypes and in segmental duplications? | Seams stay clean up to 40 haplotypes. Across two replicates per N, chunked graphs differ from monolithic about as much as two monolithic builds differ from each other, and hotspot cuts never beat fixed windows by more than that noise. In 17q21.31 and 22q11.2, chunked graphs carry about 6.5% more sequence because paralogous copies land in different chunks. | [TIER2.md](tiers/TIER2.md) |
| Tier 3 | Which graph is right where they disagree, do duplication-aware groups help, and what happens at 10 Mb? | Against assembly-based truth calls, chunked graphs match monolithic on chr21 (F1 0.98) and beat it in 22q11.2 (0.96 vs 0.88), because monolithic PGGB merges paralogous LCR22 copies. Grouping the chunks that share a duplication undoes that gain. PGGB's human settings (`-p 98 -s 10k -k 47`) reduce the merging, but chunked graphs still score higher (0.94-0.97 vs 0.86-0.93). Two replicates agree. At 10 Mb, 1 Mb chunks cost 1.22x the CPU and stay under 1 GB each, against 2.8 GB monolithic. | [TIER3.md](tiers/TIER3.md) |
| Tier 4 | Does chunking hold at chromosome scale, and against a curated truth set? | On 31 Mb of chr21 with 6 haplotypes, 29 hotspot chunks score the same as the monolithic graph (F1 0.976; HG002 0.980 against GIAB Q100) for 1.05x the CPU, at most 3.4 min and 0.97 GB per chunk against 49 min and 12.1 GB. At 20 and 40 haplotypes the monolithic build did not finish on a 16 GB runner, while chunks needed at most 1.5 and 3.0 GB. Cost is 48 to 56 CPU-seconds per Mb per haplotype up to 20 haplotypes and 73 at 40. With HG002 added, chunked graphs still beat monolithic in 22q11.2 (0.965 vs 0.898) and 17q21.31 (0.80 vs 0.70) at `-p 90`, and at `-p 98` (0.97 vs 0.94, 0.94 vs 0.85). Against GIAB alone the 22q11.2 gap closes at `-p 98`. | [TIER4.md](tiers/TIER4.md) |
| Tier 5 | Does an extra cut between two paralogous copies that share a chunk help, beyond a cut of the same size placed away from any paralog? | No. At 22q11.2 the extra cuts beat the control by at most 0.004 in-SD F1, small next to windows0's 0.08-0.14 gain over monolithic. At 17q21.31 the one extra cut dropped in-SD recall from 0.876 to 0.541 at `-p 98`, with about 110 kb more unaligned sequence in the graph; the control cut changed nothing. Keep plain zero-overlap windows. | [TIER5.md](tiers/TIER5.md) |

### What to take from it

- **Cut without overlap.** Chunks that touch end to end stitch cleanly (`seam_position` joins touching intervals, and `project_chunks.py` projects each cut onto every haplotype so neighbours meet exactly). About 1 Mb per chunk is a good size. At 50-270 kb each PGGB run is mostly fixed cost, and at 10 Mb the CPU overhead falls from 1.51x with 400 kb chunks to 1.22x with 1 Mb and 1.06x with 2.5 Mb.
- **Where you cut matters less than we expected.** Recombination hotspots have not beaten fixed zero-overlap cuts in any comparison so far.
- **In segmental duplications, chunk boundaries help.** With `-p 90`, monolithic PGGB routes about 9% of each 22q11.2 haplotype through nodes it has already used (collapsed paralogs); zero-overlap chunks bring that to 2.4% and score closer to the truth set. Keeping paralogous chunks together in one job (the rule Tier 2 proposed) makes it worse. The gap is in how variants are read out of the graph, not in the graph alone: path-walk calling scores the monolithic 22q11.2 graph (`-p 98`) at in-SD F1 0.942 against 0.947 for chunked `vg deconstruct` calls ([E1](frontier/FRONTIER_E1.md)), and path-walk calls on chunked and monolithic graphs differ by a median of at most 0.0023 ([E3](frontier/FRONTIER_E3.md#deviations)).
- **Check monolithic VCFs in duplicated regions.** When a reference path loops through collapsed paralogs, `vg deconstruct` can put hundreds of kb of variants under one short top-level bubble, and `vcfbub -l 0 -a 100000` (the filter this project first scored with; PGGB itself sets no `-a` default) drops them all. At `-p 98` the monolithic 22q11.2 VCF lost 86% of the truth calls. `pipeline/benchmark/tier3/path_revisits.py` shows the loops; scoring with `--bub "-l 0 -a 10000"` recovers the calls.
- **Chunking pays off around 40 haplotypes.** At N = 40 three chunks use 0.98 to 1.04 times the monolithic CPU across two replicates, the longest chunk finishes in 39 to 42% of the monolithic wall time, and peak memory stays near 970 MB per chunk against 2.3 to 2.4 GB monolithic.
- **Replicate everything.** The pinned PGGB image is not deterministic: two monolithic builds of the same input differed by up to 9 nodes and 47 bp in small builds, which is the size of most effects above, and by 205 nodes and 3.2 kb at 100 haplotypes ([E6](frontier/FRONTIER_E6.md)).
- **seqwish bug, fixed here.** The pinned PGGB build (commit 4225c6c) passes its default `-B 10M` to seqwish unparsed, and seqwish then falls back to 1 Mb batches without a message ([cause](upstream/pggb-transclose-batch.md)), so any input sequence over about 1 Mb comes out under-collapsed (22q11.2: 12.3 Mb of node sequence instead of 4.4 Mb). `config/pipeline.yaml` now sets `transclose_batch: 100000000` and every runner passes it; set `PGGB_TRANSCLOSE_BATCH=pggb-default` to get the old behaviour. The 1 Mb chr21 results are not affected.

## Part 2. Reading variants inside duplicated DNA

The genotyping gain in this part was found at one region, 22q11.2. The [main test](#main-test) over 60 random duplicated regions did not show it in general.

<a id="figure-2"></a>

![Figure 2: accuracy inside segmental duplications](figures/figure-2.png)

**Figure 2. Accuracy inside segmental duplications.** **a**, In-SD truth F1 for monolithic, windows0, paralog-split (sdsplit) and control-cut (ctrl) graphs, two replicates. **b**, Path-walk calling of the monolithic graph against vg deconstruct calls of the monolithic and chunked graphs. **c**, PanGenie genotyping of 11 held-out people from whole-genome reads, standard panel vs path-walk panel. **d**, Paired gain per person with the pre-registered summary (median +0.060; 95% bootstrap CI of the mean +0.038 to +0.080).

After Tier 4 the question moved from "is chunking safe" to "how should variants be called and genotyped where paralogs collapse". The plan is [FRONTIER_PLAN.md](frontier/FRONTIER_PLAN.md), reviewed at [gate 1](frontier/FRONTIER_GATE1_REVIEW.md).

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
| Validation (2026-11-29) | Do HPRC release 2's released PGGB calls hold up in clinically important SDs, and does calling each haplotype along its own graph path recover what they miss? | Released calls miss about half of the alignment-detectable variants in the 22q11.2 and SMN1/SMN2 SDs. Path-walk re-calling recovers most of them and puts planted paralog variants in the right copy far more often. | [FRONTIER_E2.md](frontier/FRONTIER_E2.md), [FRONTIER_E1.md](frontier/FRONTIER_E1.md), [FRONTIER_VALIDATION.md](frontier/FRONTIER_VALIDATION.md), [FRONTIER_HELDOUT.md](frontier/FRONTIER_HELDOUT.md) |
| Realistic test 1 (pre-registered, 2026-12-11) | With whole-genome 30x reads, 10 new held-out people plus HG002, and vcfeval genotype-match scoring, do path-walk panels genotype SDs better than the standard panel? | **No; claim dropped.** Two of three kill rules fired. A setup fault was found afterwards. | [FRONTIER_REALISTIC.md](frontier/FRONTIER_REALISTIC.md), [FRONTIER_GENOTYPING_NEXT.md](frontier/FRONTIER_GENOTYPING_NEXT.md) |
| Realistic test 2 (pre-registered, 2026-12-11) | Same question with a region-masked PanGenie index, on 10 new held-out people plus NA12878. | **Yes; claim survives.** Path-walk wins inside SDs for all 11 people ([Figure 2c-d](#figure-2)). | [FRONTIER_REALISTIC2.md](frontier/FRONTIER_REALISTIC2.md) |
| E3 (pre-registered, frozen and run 2026-12-12) | Can a filter on the wfmash alignments reduce paralog merging in a monolithic graph, without chunking? | **Claim dropped.** At 17q21.31 (`-p 95 -k 79`, 40 haplotypes) the positional filter raised in-SD path-walk F1 by a median 0.004 (rule: 0.05). It removed cross-copy alignments and lowered self-revisits in all 40 haplotypes, but 13 H1 haplotypes stay collapsed (F1 0.60-0.68) in every monolithic `-p 95` arm, and 12 of 13 recover at `-p 98`. | [FRONTIER_E3.md](frontier/FRONTIER_E3.md) |
| E4 and E2b (pre-registered, frozen and run 2026-12-13) | Does a map of excess copies, built only from HPRC release 2's GRCh38 alignments, mark the windows where graph calls go wrong? And does the released graph keep paralog copies apart? | **E4 passes, narrowly, but adds nothing over the SD annotation.** Stratified AUC 0.710 (bar 0.70, interval 0.511-0.823); SD fraction alone scores 0.741. No sign it predicts path-walk errors (0.547, reported only). E2b (descriptive): SD windows have about two thirds of their node sequence on nodes whose traversals the release's own alignments place at two or more GRCh38 loci, against under 1% outside SDs. E2c could not run. | [FRONTIER_E4.md](frontier/FRONTIER_E4.md) |
| E6 (plan fixed before the runs, 2026-12-13) | What do 100-haplotype builds cost at 17q21.31 with and without `-x auto` sparsification and chunking, and how far apart are two builds of the same input? | **`-x auto` saves time, not memory; chunking saves memory; replicates differ.** `-x auto` cut CPU to 0.48-0.70 of the monolithic build with in-SD F1 within replicate noise; peak memory stayed at 0.98-1.00. Chunking cut peak memory to 0.39. Graph edit distance between replicate builds is 880 per Mb (monolithic) and 300 (chunked); monolithic vs chunked is about 6,400. | [FRONTIER_E6.md](frontier/FRONTIER_E6.md) |

<a id="figure-3"></a>

![Figure 3: follow-up experiments on graph building](figures/figure-3.png)

**Figure 3. Follow-up experiments on graph building.** **a**, E3: filtering the alignments before the graph is built gains far less than the +0.05 the rule asked for. **b**, E4: a map of excess copies just clears its bar of 0.70 for finding the windows with most call errors, and the SD annotation alone does as well. **c**, E6: cost at 100 haplotypes relative to the monolithic build. **d**, E6: two builds of the same input differ, and different layouts differ several times more.

### Details per experiment

#### Validation

- Released calls omit about half of the alignment-detectable variants inside the 22q11.2 and SMN1/SMN2 SDs: in-SD F1 0.65 and 0.64, against 0.94-0.97 outside (3 samples).
- Path-walk re-calling of the released graph, after an inversion fix, raises 22q11.2 in-SD recall from 0.51 to 0.985 and finds every SMN2 truth variant (65/65).
- On 500 planted paralog-specific variants, path-walk puts 490 in the right copy (vg deconstruct 428); wrong copy 5 vs 54.
- Held out of a 20-sample 22q11.2 graph, HG00733 genotyped with PanGenie scores in-SD F1 0.947 with a path-walk panel vs 0.914 with the standard panel. A second held-out sample, HG00673, shows the same gap (0.942 vs 0.909), and HG00733 replicates on a new graph (0.951 vs 0.917).
- Against GIAB Q100, held-out HG002 finds 382 of 399 SD variants vs 379, with half the false calls (after a post hoc read-set fix).
- All these held-out PanGenie numbers come from **region reads only**, and they did not carry over to whole-genome reads (realistic test 1). They show better detection, not better zygosity. An advisor review lists the open threats. The assembly-level results still hold.

#### Realistic test 1

- Path-walk gains in-SD F1 in 8 of 11 people (median +0.037), but the 95% interval of the mean gain includes zero (−0.022 to +0.047) and HG002 loses 0.091 against GIAB Q100, so two of the three pre-registered kill rules fire.
- With whole-genome reads, 8 of 11 people genotype poorly even outside SDs, mostly on zygosity (truvari genotype concordance 0.58-0.79 vs 0.97-0.98 for the other three).
- A follow-up (stage `frontier-diagnose`) found PanGenie estimated their k-mer coverage as 1 on recruited reads (25-26 for the other three). Region reads fix it for all 11, and an index masked to the region fixes it on recruited reads too (all 11 development people).

#### Realistic test 2

- NA12878 is scored against GIAB HG001 v4.2.1 truth for rule 3.
- Median in-SD vcfeval GT F1 gain +0.060 (95% interval of the mean +0.038 to +0.080); NA12878 +0.011, a thin margin on 521 small-variant SD sites, mostly from fewer false positives.
- Outside SDs path-walk is 0.004-0.022 F1 lower.
- Dedicated SD genotypers (Locityper, ctyper) were not compared.

#### E3: a filter on the alignments

- Rewritten from the plan: path-walk calling already closed the 22q11.2 chunk gap (E1), and the plan's one-mapping arm is PGGB's default (`-n 1`).
- Target: 17q21.31 at `-p 95 -k 79`, where every caller and the chunked graph stayed at pooled in-SD F1 0.65-0.73 in earlier 3-person runs (per-haplotype path-walk medians came out at 0.95 on the 40-haplotype panel). Arms: a positional orthology filter and a reciprocal-best filter on one shared PAF, 20 people, planted variants and an alignment-free revisit check. An Opus advisor review is folded in.
- Go/no-go (approved and run 2026-12-12, stage `frontier-e3-gonogo`): **6.6%** of 17q21.31 wfmash alignment joins sequence more than 100 kb apart on GRCh38 (rule: under 1% means redesign), so E3 went ahead.
- The 17q21.31 haplotypes are labelled 36 H1 / 4 H2 (MAPT strand), and the four H2 haplotypes sit in 19 of the 20 largest cross-copy pairs.
- Full run: stage `tier4-e3`, three dispatches started 2026-12-12. A second advisor review replaced a QC gate that could not fail with an independent minigraph-cactus re-projection, fixed the off-diagonal test to use CIGAR-aligned positions, and added an alignment-free revisit rule.
- Result (runs 49022966323, 49022976420, 49022986734): **claim dropped**. Median in-SD F1 gain F minus M +0.004 (rule 0.05), spot check +0.006; QC gate, planted variants (1 wrong copy in each arm), no-cost and revisit rules all held. 13 of 40 haplotypes (all H1, in-SD F1 0.60-0.68) are collapsed in every monolithic `-p 95` arm, `-k 311` included, and only 1 is at `-p 98`: a post hoc pattern; the pre-registered diagnostic is mixed, so no mechanism is claimed. The +0.004 is about the size of build noise. Path-walk first scored no calls on the chunked graphs because the stitched reference path carries no start coordinate; fixed 2026-12-13 (`--region-start`), and re-called post hoc (stage `tier4-e3c`), path-walk on chunked graphs differs from path-walk on monolithic ones by a median of at most 0.0023 in-SD F1 at both loci and settings, and the 13 collapsed haplotypes stay collapsed ([Deviation 1 addendum](frontier/FRONTIER_E3.md#deviations)).

#### E4, E2b and E2c: a map of excess copies

- E4 asks whether an excess-copy map *A* (share of 424 HPRC release 2 haplotypes with two or more copies of a 10 kb GRCh38 window, from `hprc465vsgrch38.aln.paf.gz`) ranks the windows where `vg deconstruct` calls on the E3 graphs disagree most with the truth. Two Opus advisor passes before freezing; frozen at commit c98886c with Khoa's approval.
- Result (run 49134138011): rules 1-4 pass (map QC, informative, primary AUC 0.710 with circular-shift p = 0.0005, `-p 95 -k 79` 0.708), rule 5 fails to separate the map from the SD annotation (difference −0.030, interval −0.106 to 0.034). Half of the copy-gain windows have no usable truth, so the test covers single-copy windows only.
- E2b: each traversal of a locus node in the released `p98-k311` graph is placed on GRCh38 through its contig's alignment. In SD windows about two thirds of node sequence sits on nodes placed at two or more loci; merged paralogs and misplaced alignments would both give this, and E2b cannot tell them apart.
- E2c (genome-wide `impg partition` reconstruction): `impg index` over 466 tracepoint files did not finish within a 6-hour runner job; not run.
- Draft upstream reports (not posted): [pggb `-B 10M`](upstream/pggb-transclose-batch.md), [vcfbub nested sites](upstream/vcfbub-nested-span.md).

## Part 3. Putting a change on the right copy

This part asks whether a change that a method reports really belongs to the gene copy it is reported on. SMN has its main result, with long reads and without a graph. The duplicated regions have theirs, with short reads: whether path-walk is no worse than HPRC's route is not settled. CYP2D6 has no main result yet, and nothing is registered. The protocol, the job list and every change to the plan are in [FRONTIER_GENE_BENCHMARK.md](frontier/FRONTIER_GENE_BENCHMARK.md).

```mermaid
flowchart LR
    S["Rules, code and<br/>eligibility counts"] --> G["Graphs of 20 people<br/>built twice per gene region"]
    G --> C["CYP2D6 pilot<br/>4 test people, scored"]
    G --> M["SMN: no short sequence<br/>names the gene"]
    M --> L["Path-walk at SMN with long reads:<br/>closed, the reads name the gene"]
    L --> A["SMN with long reads alone:<br/>check on new people passed"]
    L --> K["Duplicated regions, short reads:<br/>scored on 10 development people,<br/>main test approved"]
    C --> D["CYP2D6 final cases: need an<br/>independent copy count"]
    A --> R["SMN main result, 32 people:<br/>1,230 of 1,233 changes right,<br/>none on the wrong gene"]
    K --> T["Main test, 60 regions, 25 people:<br/>not settled against HPRC's route,<br/>no gain shown"]
    T --> Z["Trial, smaller sites:<br/>better in 21 picked regions,<br/>HPRC's panel gains too"]
    class S,G,C,A,K,R,Z done
    class M,L,T stop
    class D todo
    classDef done fill:#d9f2e6,stroke:#009E73
    classDef stop fill:#fbe3d6,stroke:#D55E00
    classDef now fill:#e8eef7,stroke:#0072B2
    classDef todo fill:#eeeeee,stroke:#666666
```

Green: done. Orange: stopped or not shown. Grey: not started or not approved.

| Study | Reads | State | Section |
|---|---|---|---|
| Many duplicated regions | short | Done, not settled. Over 60 regions path-walk is 0.8 points behind HPRC's route, 95% interval 2.6 behind to 1.0 ahead | [3.1](#31-many-duplicated-regions-with-short-reads) |
| SMN1 and SMN2 | long | Done. In 32 new people 1,230 of 1,233 changes were on the right gene and none on the wrong one | [3.2](#32-smn1-and-smn2-with-long-reads) |
| Eight other disease genes | long | Twelve people used before: limits kept at four genes, and at the other four only after a repair made on the same people. A test in people who are new to these genes is approved | [3.3](#33-other-disease-genes-with-a-near-identical-copy) |
| CYP2D6 | short | A pilot on four people. The final cases wait for an independent copy count | [3.4](#34-cyp2d6-pilot) |

### 3.1 Many duplicated regions with short reads

Which method genotypes duplicated regions best from ordinary 30x reads, and is a path-walk panel as good as the one from HPRC's Minigraph-Cactus route?

#### Main test

<a id="figure-12"></a>

![Figure 12: the main test of the duplicated regions](figures/figure-12.png)

**Figure 12. The main test of the duplicated regions: not settled.** 60 duplicated regions drawn at random and 25 new people, genotyped with PanGenie from ordinary 30x short reads and scored once by rules written before. Positive numbers mean that path-walk (`--exact`) is better. **a**, **b**, The difference in mean F1 in each region, against HPRC's route and against the standard export. **c**, Mean gains with 95% intervals. For "no worse" the whole interval had to lie above -1 point (dashed line). Open points are descriptions and were not tested. **d**, Share of the changes found by kind of change, all people together. The first three kinds are matched by `vcfeval`, the last two by the study's tolerant rule. The standard export leaves out sites over 10 kb.

Four steps were to be tested in this order, and testing ends at the first one that is not shown. That was the first one ([write-up](frontier/FRONTIER_DUPLICATED_REGIONS_RESULT.md), [data](results/region_scores_main.json)).

| Step | Path-walk against | Had to be | Mean gain in F1 points (95% interval) | Regions ahead / behind | Result |
|---|---|---|---|---|---|
| 1 | HPRC's route | no worse (at most 1 point behind) | -0.78 (-2.61 to +1.04) | 25 / 31 of 60 | **not settled, so not shown** |
| 2 | the standard export | better | -0.43 (-2.45 to +1.59) | 44 / 16 of 60 | not tested |
| 3 | that export without its 10 kb limit | better | +3.43 (+1.24 to +5.63) | 49 / 8 of 57 | not tested |
| 4 | HPRC's route | better | as in step 1 | | not tested |

- **What may be said.** The study shows no gain of path-walk over HPRC's route, and none over the standard export may be claimed. The interval of step 3 lies above zero, but that is no finding, because step 1 had to hold first. "Not settled" is not "equal": a loss of up to 2.6 points fits these data.
- **Why it is not settled.** In 42 of the 60 regions path-walk and HPRC's route are within 1 point, and in a few they are far apart, from 32.7 points behind to 15.9 ahead. The spread between regions is 6.9 points; up to 3 had been planned for. More people would not have helped.
- **Against the standard export** path-walk wins by little in many regions and loses by a lot in a few.
- **A possible cause, found after the result.** The panels differ most where one of them has very large sites. In the largest loss, two of 38 haplotypes lack about 146 kb each, and these two calls join all small sites under them into one of 179 kb. HPRC's route drops calls over 100 kb, so the small sites stay apart. This is a [lead and no finding](frontier/FRONTIER_DUPLICATED_REGIONS_RESULT.md#a-possible-cause-found-after-the-result), and it does not explain every region. A [trial](#trial-of-smaller-sites) has since tested the repair.
- **Genes.** In the 190 genes of the random regions path-walk puts [83.4% of the changes](frontier/FRONTIER_DUPLICATED_REGIONS_RESULT.md#genes) on the right copy, HPRC's route 84.3% and the standard export 79.7%, without a quality limit and without a test. Between 8.6 and 8.9% of the findings are wrong. The quality limits chosen on the development people were to keep that under 5% and did not.
- **Regions with a disease gene.** The [six](frontier/FRONTIER_DUPLICATED_REGIONS_RESULT.md#regions-with-a-disease-gene) were chosen for their genes and are not averaged with the random ones. Path-walk is level with HPRC's route in three, 2.5 points ahead in one, and 8.9 and 15.0 behind in the regions of *FCGR3A* and *ATAD3A*.
- **What had been expected.** A gain of 1 to 5 points over the standard export, which was wrong, and less than 1 point of difference to HPRC's route, which the wide interval can't confirm.
- **How it was run.** The size was [approved](frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#the-final-size) on 25 December 2026, before any assembly or read of these people had been opened. All 25 people were [genotyped](frontier/FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md#the-main-test-are-the-genotypes-complete) in all 62 regions (60 random ones and two only for their disease gene) without a failed run. PanGenie dropped one site from path-walk's panel for everybody; without that region the result is the same. The first scoring run [stopped](frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#the-first-scoring-run-stopped) by its own safety check before anybody opened a score. After the repair all regions were scored again; of the 50 finished before, 6 differ, and no F1 moved by more than 0.22 points. A [second program](frontier/FRONTIER_DUPLICATED_REGIONS_RESULT.md#the-second-computation), written from the rules alone, gives the same gains and answers.
- **Still missing.** The comparison of the genes with Parascopy ([Locityper and ctyper](#other-programs-on-the-genes) are done), and the F1 with each panel's own spelling, which the rules had promised and the program did not compute.

The result speaks for duplicated regions that assemblies cross in one piece and that short reads can partly read. The first step used to be the standard export. It [was changed](frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#why-the-main-comparison-changed) after the first panels were built and before any read was opened.

#### How the regions, the people and the size were chosen

<a id="figure-6"></a>

![Figure 6: which duplicated regions short reads can test](figures/figure-6.png)

**Figure 6. Which duplicated regions short reads can test, and how large a study has to be.** The readable shares are counted from the reference genome alone, with a rule merged before the run. **a**, Readable share of 273 duplicated regions: the part of the duplicated bases that lies under a 31-base word found once in the genome. **b**, Four places with a known answer all came out as expected. **c**, The regions drawn for the study after a check on the panel people's assemblies: 60 at random, 3 for development, 47 spare, and a separate set of 6 with a disease gene. 31 failed the check, and one more failed on the test people's assemblies and was replaced. **d**, Smallest mean gain over another panel that the study could show with 50 people. **e**, Chance of showing the study's first step, that path-walk is at most 1 point of F1 behind HPRC's route, with 30 regions. When this was drawn nobody knew how much regions differ from each other, and **d** and **e** both depend on it. The main test then measured 6.9 points. **d** and **e** show the first plan of 30 regions and 50 people; the approved study has 60 and 25. Passing the screen means that short reads have something to count there. It does not show that path-walk would do better.

- **Regions.** A [screen of the reference genome](frontier/FRONTIER_DUPLICATED_REGIONS.md) found that 226 of 273 regions have enough 31-base words that tell the copies apart.
- **Assemblies.** The [check on the panel people's assemblies](frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md#result-of-step-1) left enough regions, but 17 of the 35 in the group with the lowest readable share failed, and only two spare ones are left there. The study therefore does not speak for the most rearranged regions. One of the check's two places with a known answer, 22q11.2, was not measured because its window was badly chosen; the other, SMN, came out as expected.
- **People.** The 25 are [drawn](frontier/FRONTIER_DUPLICATED_REGIONS_PEOPLE.md#how-the-25-are-drawn) from 137 of HPRC Release 3 with no known relative in the panel's release.
- **Size.** Nine random regions [would be too few](frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#how-large-the-study-has-to-be), and more regions help more than more people. With 60 regions the chance of showing "no worse" was put at [96%](frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-this-means-for-the-size) if the two are equal and regions differ by 2 points, and 70% if they differ by 3. The regions turned out to differ by 6.9.

#### How much the panels keep of the assemblies

<a id="figure-7"></a>

![Figure 7: how faithful the panels of the duplicated regions are](figures/figure-7.png)

**Figure 7. How faithful the panels of the duplicated regions are.** Panels of 20 people, compared with the assemblies they were made from: three development regions (**a**, **b**) and the 62 regions of the main test (**c**). No reads are used here, so this does not show how well anyone can be genotyped with them. **a**, Of the short pieces in which an assembly differs from GRCh38, the share that the panel does not spell exactly. HPRC's route (a Minigraph-Cactus graph of the same people) loses less than path-walk with its defaults in every region. Path-walk with `--exact` loses nothing, and a rule written beforehand picked it for the main test. **b**, What the panel says instead, for all compared pieces. The standard export mostly has no genotype. Path-walk's defaults give another sequence at a few pieces, from two known faults that `--exact` repairs. **c**, The same share as in **a** for each of the 62 regions, ordered by loss. Path-walk with `--exact` and HPRC's route are close, and both keep more than the standard export. The export without its 10 kb limit could not be built in three regions, and in four others it loses far more than with the limit.

**In the 62 regions of the main test.** The [panels](frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md#result-the-62-regions-of-the-main-test) were built on 25 December 2026, before any new person had a genotype.

- Path-walk with `--exact` spells 99.6% of the changed pieces exactly, HPRC's route 99.1% and the standard export 97.0%.
- Between the first two, more than 0.05 points lie in 22 regions, in 16 of them for path-walk. Both keep only about 80% in one region where most haplotypes carry a large inversion, and the standard export keeps 92% there.
- The export without its 10 kb limit keeps 94.3% in the 59 regions where it finished. In four of them it drops 755 to 4,118 small sites as a side effect, so a win of path-walk over it there [is not put down to the limit alone](frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md).

**In the three development regions, before that.** [HPRC's route is the panel to beat](frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md#result-the-three-development-regions). It keeps 98.8 to 100% of what differs from GRCh38 in the assemblies, path-walk with its defaults 97.5 to 99.2%, and the standard export 92.6 to 97.8%. A win over the standard export alone would therefore prove little. Path-walk with `--exact` keeps 100%. A rule written before the reads of the ten development people were opened [picks `--exact`](frontier/FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md#result-so-far) for the main test: the defaults score 1.4 points lower.

#### Trial on ten people used before

These are development results and no evidence for a panel. The main test came later and did not confirm the lead of 1 point over the standard export.

<a id="figure-9"></a>

![Figure 9: first scores of the panels in duplicated regions](figures/figure-9.png)

**Figure 9. First scores of the panels in duplicated regions.** Development results: ten people already used in Test 2, three regions, ordinary 30x reads and PanGenie. They set the design of the study and are no evidence for or against a panel. **a**, Mean F1 over the ten people (the axis starts at 70%). **b**, Path-walk with `--exact` minus three other panels, by region and as a mean (line). It is level with HPRC's route and about 1 point ahead of the standard export. **c**, Changes found on the right copy in ten genes, against the share of findings that are wrong, with Locityper beside three panels. Locityper finds about as many, and twice as many of its findings are wrong. **c** uses a [slightly different truth](frontier/FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md#how-much-a-score-depends-on-the-truth) from **a** and **b**.

- **All changes.** [Path-walk with `--exact` and HPRC's route come out level](frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-ten-development-people-show): path-walk is 0.1 points of F1 behind on average, and the people's noise alone could give that. Both are about 1 point ahead of the standard export.
- **Ten genes.** Path-walk finds [89.0% of the changes](frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-ten-development-people-show) on the right copy, HPRC's route 89.2% and the standard export 85.0%, and at most 7 of 5,456 changes land on the wrong copy. These counts were made again after a fault in the program and hardly changed.
- **Locityper.** [It finds](frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#locityper-on-the-same-people) 88.3% of the changes and path-walk 89.5% when both are held against the main test's kind of truth, but 10.3% of Locityper's findings are wrong, against 5.3% for path-walk without a quality limit. More than half of that probably comes from the panel, because it has to pick two whole haplotypes.
- **ctyper.** On nine of the ten people and the seven genes it covers, [it finds](frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#ctyper-on-the-same-people) 87.9% of the changes on the right copy, with 8.9% wrong findings. Path-walk finds 90.0% there with 5.5%, both without a quality limit. None of the limits brings ctyper to 5% wrong findings, so it runs without one in the main test, as Locityper does. This only sets the limit and says nothing about which method is better.
- **Parascopy.** On all ten people and ten genes [it gets a limit of 10](frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#parascopy-on-the-same-people). With it, 77.6% of the changes are found on the right copy and 2.1% of the findings are wrong. Path-walk, also with the limit 10, has 85.8% and 3.8%. Parascopy leaves 16.5% open as "cannot tell", and found on any copy the two are level (85.8% and 85.9%). Without one of the ten people the rule would set no limit, so the main result will also show Parascopy without it. This too only sets the limit.
- **The scoring route was checked first.** Scoring turns every genotype back into sequence, and that route first has to give the truth's own sequence an F1 of at least 99.5. It gave 99.19 to 99.95, below the bar for at least one panel in every region. The cause was a setting of `vcfeval`, which could not use two overlapping changes on different chromosomes. It is repaired, and the check [has since passed](frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#matching-one-spelling-for-all-arms) with an F1 of 100 everywhere. Test 2 of [Part 2](#part-2-reading-variants-inside-duplicated-dna) ran with the old setting, so its F1 values carry this loss in both of its panels.
- **Don't compare these F1 values with the main test's.** Its truth comes from our own alignments, which [moves a region's mean F1 by up to 1.9 points](frontier/FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md#how-much-a-score-depends-on-the-truth).

#### What the main test costs

| Part | Estimate | Note |
|---|---|---|
| Panels, genotypes and scores | [about $20](frontier/FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md#what-it-cost) | for 62 different regions, without the other tools |
| Locityper | [about $4](frontier/FRONTIER_DUPLICATED_REGIONS_TOOLS.md#the-main-run) | measured: all 25 people in 11.6 hours. It covers 200 of the 211 genes that lie whole inside a window |
| ctyper | [about $2.70](frontier/FRONTIER_DUPLICATED_REGIONS_TOOLS.md#the-main-run-of-ctyper) | measured: all 25 people in 6.8 hours. It covers 188 of the 211 genes |
| Parascopy | [$13 to $16](frontier/FRONTIER_DUPLICATED_REGIONS_TOOLS.md#parascopy) | with its fit on 60 people outside the test and a faster sum, which gave the same results on real reads |

#### Other programs on the genes

**Locityper puts 6.5 points more changes on the right copy than path-walk (+5.4 to +7.7), and 17.0% of its findings are wrong against 6.2%.** That is the main reading of the [rules](frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-can-be-compared-with-each-other-tool), with each method's own quality limit. Without any limit the difference is +0.5 points (-0.6 to +1.6), with 17.0% wrong findings against 8.7%. This is no sign that Locityper is better: it answers nearly everywhere, and more of its answers are wrong. Parascopy has not run on these people yet.

<a id="figure-15"></a>

![Figure 15: Locityper and path-walk on the genes of the main test](figures/figure-15.png)

**Figure 15. Locityper and path-walk on the genes of the main test.** 188 genes that lie whole inside a window, in 57 random regions, with 25 people. Path-walk's panel is read by PanGenie. **a**, Changes put on the right gene copy (the axis does not start at 0), and findings that are wrong. **b**, Difference on the right copy. The first row is the main reading of the rules. Lines are intervals over people at 5% divided by three tools. **c**, The same difference in each region, without a limit. The intervals speak for these regions and not for others.

- **The regions differ a lot.** Without a limit the two are within 1 point in 25 of the 57 regions. Locityper is ahead by more in 15 and behind by more in 17, from 44 points behind to 37 ahead.
- **Few usable haplotypes may be one reason for its losses, and not the only one.** At eight places under 90% of the panel's haplotypes could be cut out for Locityper. In the nine genes there it has 49.5% of the changes on the right copy, and path-walk 75.0%. This split was made after the result.
- **Part of its wrong findings come from stretches that can't be aligned base by base.** Without them 14.3% are wrong, still well above path-walk's 8.7%.
- **Regions with a disease gene.** In the three that Locityper covers it puts 77.6% on the right copy and path-walk 66.4%, with 17.7% against 13.6% wrong findings, without a limit. Three regions chosen for their genes say nothing about others. Locityper has no answer for 11 genes, all *USP17L* copies in one region.
- **What this does not say.** It compares two whole ways of working, with 32 to 40 panel haplotypes, and not how Locityper does with a larger panel. Large changes and copy numbers are not judged ([full result](frontier/FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md)).

**ctyper puts 4.6 points more changes on the right copy than path-walk (+2.7 to +6.7), and 10.5% of its findings are wrong against 6.6%.** Again only path-walk has a quality limit and gives up answers to it. Without any limit there is no clear difference: -1.7 points (-3.5 to +0.4), with 10.5% wrong findings against 9.2%. So this is no sign that ctyper is better either. It covers other genes than Locityper, and the two can't be compared with each other.

<a id="figure-18"></a>

![Figure 18: ctyper and path-walk on the genes of the main test](figures/figure-18.png)

**Figure 18. ctyper and path-walk on the genes of the main test.** The 167 genes that ctyper covers, in 49 random regions, with the same 25 people. **a**, Changes put on the right gene copy (the axis does not start at 0), and findings that are wrong. **b**, Difference on the right copy. The first row is the main reading of the rules. Lines are intervals over people at 5% divided by three tools. **c**, The same difference in each region, without a limit. The intervals speak for these regions and not for others.

- **It sees more than it can place.** Without a limit ctyper misses 7.8% of the changes and path-walk 16.0%. But for 11.0% it can't tell: on 5.0% the copy stays open, and on 6.0% it gives no answer. Found on any copy, it has 86.2% against 83.1%, a difference without an interval.
- **Part of its silence comes from the conversion.** The place of its alleles is taken from its published table. For *TRIM64* that table puts nearly all of them at a sister gene.
- **About a fifth of its wrong findings are only written differently,** nearly all in *ANKRD36B*, where its sequence is right. Without them 8.6% are wrong.
- **The regions differ even more.** Without a limit ctyper is ahead by more than 1 point in 26 of the 49 regions and behind by more in 18, from 65 points behind to 35 ahead.
- **Regions with a disease gene.** In the three that ctyper covers it puts 72.1% on the right copy and path-walk 63.3%, with 8.8% against 17.1% wrong findings, without a limit. They were chosen for their genes and say nothing about others.
- **What comes next.** The two methods work differently, so a change that both report may be more reliable. [Rules](frontier/FRONTIER_DUPLICATED_REGIONS_AGREEMENT.md) for a count in nine people already used are fixed. Nothing is counted yet ([full result](frontier/FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md#ctyper)).

#### Trial of smaller sites

**By rules written before, path-walk's panel gets better in these regions when rare calls over 10 kb are set aside.** This is a [trial](frontier/FRONTIER_DUPLICATED_REGIONS_SITES.md#result) on ten people used before, in 21 regions picked because the step changes path-walk's panel there, after their scores in the main test were known. It does not change the main test and supports no claim about other people or regions.

<a id="figure-14"></a>

![Figure 14: the trial of smaller sites](figures/figure-14.png)

**Figure 14. The trial of smaller sites.** The step sets rare calls over 10 kb aside in a second file, so that they no longer join the small sites under them. **a**, Change in F1 in each region, for path-walk's panel (bars) and for HPRC's panel with the same step (points). **b**, Mean F1 of the five panels. The axis does not start at 0. **c**, Mean differences. Thick lines are 95% intervals over people, thin lines over regions. Path-walk's gain was tested by rules written before; the other three rows are descriptions.

- **How much.** Mean F1 rises by 10.1 points (95% interval over regions 2.5 to 17.6). Seven of the 21 regions carry nearly all of it, and the median region gains 1.4. Setting aside only calls over 100 kb, which is HPRC's own limit, gains 4.9 points and brings path-walk level with HPRC's route here.
- **The gain belongs to the step.** HPRC's panel gains 3.6 points from it. With the step in both, path-walk is 1.5 points ahead, in regions that favour it. None of this says that path-walk beats HPRC's route.
- **It costs something.** At `chr3:129999066-130212775` F1 falls by 7.6 points, and HPRC's panel loses 7.8 there. In people who carry a 43 kb deletion, PanGenie reports small changes on the chromosome that lacks the stretch: 1,163 wrong small calls under it, up from 43. With ten people the rules see only very large losses.
- **It was a close call for large changes.** F1 skips changes over 1,000 bases. Of 100 changes over 10 kb, path-walk's panel finds 47, and with the step and its second file 45. One more missed change would have turned the step down.
- **What follows.** The step is an [option](methods/PATHWALK_GUIDE.md#rare-long-deletions), off by default. Its two files can contradict each other, so whoever uses it has to read both. [Joining them](#two-trials-that-change-nothing) did not help. A claim needs a new test on unused people and regions, with the step in HPRC's panel as well.
- **How many regions a new test could have.** [94](frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md#further-regions-without-a-gene) that the main test did not use: 45 left from the first draw, and 49 of 75 further ones that passed the same check on assemblies. None has a panel or a score yet, but for 11 of the 45 the truth of the 25 people was already made and judged, as spares. Only 5 of the 94 are in the hardest group, where short reads can read 20 to 40% of the region. The main test had 15 there.
- **The new test is [designed](frontier/FRONTIER_DUPLICATED_REGIONS_NEW_TEST.md), and was approved on 28 December.** On 75 of these regions and 25 unused people it asks first whether path-walk with the step is no more than 1 point worse than HPRC's route with the step. It would cost about $24 to $36. The answer would hold for regions where short reads can read at least 40%. The five hardest regions would only be described. The [regions](results/region_new_test_regions.json) and the [people](frontier/FRONTIER_DUPLICATED_REGIONS_PEOPLE.md) are drawn, and the [last rules](frontier/FRONTIER_DUPLICATED_REGIONS_NEW_TEST.md#fixed-before-the-first-panel) were fixed before the first panel. No reads are opened. The main test's answer for the old method stays "not settled".
- **Its panels [are built](frontier/FRONTIER_DUPLICATED_REGIONS_NEW_TEST.md#the-panels-before-any-read-was-opened), and no read is opened.** All 75 regions and the five hardest ones are in. In 21 of the 75 the step changes path-walk's panel, and in 22 HPRC's. Sites where more than 20% of the haplotypes have no genotype are dropped. That takes nothing from path-walk's panel. From HPRC's it takes 0.4% of the changes without the step and 0.9% with it, all in four regions. In two of the four the step itself is the cause. This can favour path-walk where both get the step. It can move the average over 75 regions only a little, and the result will have to say so. The counts by region are [here](results/region_new_test_panels.json).

#### Is one standard command enough?

**The answer is open, and this project recommends neither for nor against it.** A [trial](frontier/FRONTIER_DUPLICATED_REGIONS_CLUSTER.md#result) asked whether one standard command makes a panel as good as path-walk's. If it did, users would not need a program of their own. It used the three development regions and ten people already used, so it gives development figures and supports no claim about other regions or people.

| Panel | Changes of the assemblies kept | F1 at chr15 | chr16 | chr22 | Mean F1 of ten people |
|---|---|---|---|---|---|
| Standard export | 97.16% | 73.2 | 91.2 | 91.0 | 85.1 |
| `vg deconstruct -L 0.9`, no `vcfwave` | 98.19% | | | | not genotyped, kept too little |
| `vg deconstruct`, no `vcfwave` | 99.16% | 74.1 | 91.6 | 93.2 | 86.3 |
| Path-walk `--exact` | 100% | 75.2 | 91.5 | 93.0 | 86.5 |
| HPRC's route | not part of this count | 75.8 | 90.9 | 93.3 | 86.7 |

- **Why it is open.** The simpler command is 0.26 points behind path-walk on average (95% interval over the ten people 1.55 behind to 1.02 ahead), which would do. At chr15 it is 1.09 behind, and no region was allowed more than 1.0.
- **Seen afterwards, a lead and no finding.** At chr15 the simpler panel lacks sites at 83 places where path-walk's has one, and it finds 72.0% of the true changes there against 83.0%.
- **No advice to leave out `vcfwave`.** The simpler command was ahead of the standard export in all three regions, but the standard export also loses more sites to the limit described next.

#### Sites dropped for missing genotypes

Before genotyping, this project drops every site where more than 20% of the haplotypes have no genotype. HPRC uses the same limit. After the main result was known, we [counted](frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md#sites-that-the-last-step-drops) what that removes in the 62 regions:

| Panel | Regions with a dropped site | Sites dropped | Share of the panel's changes dropped |
|---|---|---|---|
| Standard export | 62 of 62 | 3,572 of 153,491 | 6.2% |
| The same without its 10 kb limit | 59 of 59 | 3,315 of 133,041 | 8.1% |
| HPRC's route | 7 of 62 | 3,183 of 143,562 | 2.5% |
| Path-walk `--exact` | 0 of 62 | 0 of 137,323 | 0% |

So a part of the distance between path-walk and the standard export may come from this limit. A small part of path-walk's zero is a habit of writing: it writes GRCh38 where it could not compare a haplotype, while `vg` leaves the genotype out. The count doesn't show how the scores would change. A [trial](#two-trials-that-change-nothing) has since measured that, and its answer is open.

#### Two trials that change nothing

Both used ten people from earlier work, with rules written before. They support no claim about other people or regions.

<a id="figure-16"></a>

![Figure 16: two trials that change nothing](figures/figure-16.png)

**Figure 16. Two trials that change nothing.** **a**, How much F1 the standard export gains in each of 19 regions if sites with over 20% missing genotypes are kept. Red: the mean with its 95% interval over regions. **b**, The two files of the trial of smaller sites joined into one, against the two files. Shown are the 8 of 21 regions where joining changes a genotype of path-walk's panel. The mean is over all 21, with its 95% interval over people.

- **Missing genotypes: [open](frontier/FRONTIER_DUPLICATED_REGIONS_MISSING.md#result).** Without the limit the standard export gains 0.88 points on average (-0.05 to +1.81), and the median region 0.03. Five of the 19 regions carry more than the whole gain, which was seen only afterwards. More true changes come back, 2,586, and also 2,232 more false calls. The limit stays, as a possible reason for part of the distance between the two panels.
- **Joining the two files: [not taken](frontier/FRONTIER_DUPLICATED_REGIONS_JOINED.md#result).** The step removes small changes under a deletion that the same person is called to carry. In `chr3:129999066-130212775`, the region it was made for, 5.9 points come back. In `chr16:14687148-15398378` it costs 6.9, because none of the three called deletions that can be judged there is in the truth. The rules allowed no region to lose more than 1 point.
- **What they cost.** About $2.40 for the first and under $1 for the second.

#### Would other panel haplotypes help?

Genotyping can only find a change that some haplotype of the panel has. We [counted](frontier/FRONTIER_DUPLICATED_REGIONS_HAPLOTYPES.md) single-base changes in saved genotypes of the ten people and 21 regions of the trial of smaller sites. They were used several times before, so this is a guide and no result.

| Of 152,148 true changes | Path-walk | HPRC's route |
|---|---|---|
| No panel haplotype has the change | 9.3% | 11.3% |
| A panel haplotype has it, but it was missed | 5.2% | 4.8% |
| Found with the wrong number of copies | 4.7% | 4.6% |

- **Choosing haplotypes for each person is not worth a run of its own.** It can't help with the first row, which is almost twice the second.
- **A larger panel may reach further.** In smaller panels drawn from path-walk's own, 20 haplotypes lack 12.6% of the changes and all 36 to 40 lack 9.3%. That is why we counted larger ones.
- **Some sites can't be told apart by short words.** 22% of the sites have no word of 31 bases that occurs nowhere else. Errors are about twice as common there.
<a id="figure-17"></a>

![Figure 17: what a larger panel could offer](figures/figure-17.png)

**Figure 17. What a larger panel could offer.** **a**, Share of the ten people's true single-base changes that no panel haplotype has, in each of 21 regions (grey) and on average (red). **b**, How far that share falls from 40 to 100 haplotypes. Black lines: what the rules ask for. **c**, Changes that the panel offers and none of the ten people has.

- **A panel of 100 haplotypes would hold more.** We [counted](frontier/FRONTIER_DUPLICATED_REGIONS_LARGER_PANEL.md#result) it from assembled sequence, without a graph or reads, for about $0.30. The share that no haplotype has falls from 5.26% to 2.84%. The mean falls by 2.43 points (95% interval over regions 1.8 to 3.1) and the median region by 2.10. The rules asked for 2 and 1, so larger panels are worth building.
- **Each further haplotype brings less.** The first 20 lower the share by 1.28 points and the last 20 by 0.46.
- **It does not show that genotypes get better.** The larger panel also offers almost twice as many changes that none of the ten people has, 44,169 against 23,242, and PanGenie has to choose among them. An [earlier test](frontier/FRONTIER_E6.md) of one region got slightly worse calls from 100 haplotypes than from 40. Only a trial with reads can tell, and none has started.
- **These shares can't be set beside the 9.3% in the table.** They come from aligned sequence and not from a graph, and a direct count lies lower.
- **It was the second count.** The [first](frontier/FRONTIER_DUPLICATED_REGIONS_LARGER_PANEL.md#the-first-count) stopped at its own check, because it had left out a fifth of the true changes, mostly in hard places. The new check was written after the shares at 40 haplotypes were known, but before anything above 40 was computed. What decides did not change.

### 3.2 SMN1 and SMN2 with long reads

SMN1 and SMN2 are near-identical genes, and losing SMN1 causes spinal muscular atrophy. The study describes how many verified variants public nanopore reads find on the right gene, without a graph. Its [rules](frontier/FRONTIER_SMN_LONG_READS_ALONE.md) were fixed before.

#### Main result: 32 new people

<a id="figure-11"></a>

![Figure 11: SMN1 and SMN2 read with long reads in 32 new people](figures/figure-11.png)

**Figure 11. SMN1 and SMN2 read with long reads in 32 new people.** Totals over people, read once and compared once with their assemblies, by rules and settings fixed before. **a**, What became of the 1,233 changes that can be checked. Naming each molecule SMN1 or SMN2 first puts none on the wrong gene; ordinary mapping of the same reads puts 70 there. **b**, Calls that are not in the assemblies. **c**, Share on the right gene as a mean over people, with 95% intervals (the axis starts at 80%). **d**, Counting copies works less well: how often the number of SMN1 or SMN2 copies, and the number of copies that carry a change, are the same as in the assembly. Ordinary mapping is described beside the method and not tested against it.

- **The result.** Long reads alone [found 1,230 of 1,233 changes](frontier/FRONTIER_SMN_LONG_READS.md#result-in-32-new-people) on the right gene and missed 3. As a mean over people that is 99.8% (95% interval 99.5 to 100%). All 1,131 changed bases were found. The three missed changes are insertions or deletions in a gene that the person has three or more times.
- **False calls.** There were 9, or 0.28 per person. 24 of the 32 people have every change right and no false call; with ordinary mapping it is 13.
- **Less sequencing.** The full reading has a median depth of 59x. At 30x almost as many changes are found, with four times as many false calls. At 15x about one change in 13 is lost.
- **Counting copies.** The number of SMN1 or SMN2 copies agrees with the assembly in 56 of 64 cases, and the other eight are off by one. A laboratory that needs the copy number should not take it from this method.
- **A second count.** [Another program](frontier/FRONTIER_SMN_LONG_READS.md#a-second-count), written without this repository's code, was run after the result was known. It gives the same mean of 99.8%, and 7 false calls instead of 9.

What the result [does not show](frontier/FRONTIER_SMN_LONG_READS.md#what-the-result-does-not-show):

- **Whether the naming rule is right.** The method and the reference name a copy by the same 10 kb beside it, so a copy with the wrong name in both goes unseen. This was [written down](frontier/FRONTIER_SMN_LONG_READS_ALONE.md) before the result was opened. In other people the next 40 kb name the other gene in 5 of 69 copies, and the exon 7 base that doctors use does so in 8 of 180. Neither sign is always right, so these are no error rates of the method.
- **Rare errors.** An error seen in none of 32 people could still occur in up to 11% of people.
- **Changes in difficult places.** 931 more differences from GRCh38 lie in places that are not judged, such as repeats. The 1,233 changes are 221 different ones, so they are not 1,233 independent tests.
- **Patients, or other methods.** These people are not patients, and the detection of spinal muscular atrophy was not tested. Programs made for SMN were not run.

32 of 33 confirmed people were read. One was left out before any read was opened, because of an earlier test in this project. Three of the 76 runs were left out by the rule that a run has to belong to its person. The run was approved after the check below had passed and was planned at about $6 ([cost data](results/gene_benchmark/smn_long_reads_cost.json)).

#### The check before it, on nine other people

<a id="figure-8"></a>

![Figure 8: SMN1 and SMN2 read with real long reads](figures/figure-8.png)

**Figure 8. SMN1 and SMN2 read with real long reads.** Totals over people, compared with their assemblies. **a**, **b**, The check on nine people the steps had not seen, by limits written before their reads were opened. **a**, What became of the 316 changes that can be checked. Naming each molecule SMN1 or SMN2 first puts none on the wrong gene; ordinary mapping of the same reads puts 23 there. **b**, Calls that are not in the assemblies. Depth 30x finds as much with more false calls, 15x loses one change in six. **c**, **d**, The same for seven development people before one fault was repaired. Three of the twelve people read for the check are left out by the rule that nobody else's published genotypes may fit better. The people are not a random sample, changes in repeats are not counted, and only 25 of the 316 are insertions or deletions.

- The [steps](frontier/FRONTIER_SMN_LONG_READS.md#the-first-person) were built on nine development people, where one fault was found and repaired: the caller assumes two copies of a gene, and some people have three or more.
- Then they were frozen and [passed their check](frontier/FRONTIER_SMN_LONG_READS.md#result-pass) on people they had not seen: 313 of 316 changes on the right gene, none on the wrong one, 1 without a gene, 2 missed, and one false call. The three errors and the false call are all deletions of one or two bases.
- Three of the twelve people read are left out, because somebody else's published genotypes fit one of their runs slightly better; with them the check passes too. The rule that ties a run to its person was given a small margin afterwards, before any read of the main run was opened.

#### Why no short reads, and why no graph

<a id="figure-5"></a>

![Figure 5: SMN1 and SMN2 with long reads, simulated](figures/figure-5.png)

**Figure 5. SMN1 and SMN2 with long reads: a count made before any read was opened.** **a-c** are simulated with molecules cut from the assembled gene copies of 20 development people. They show what a read can place, not how accurate a variant caller would be. **a**, Share of variants placed on the right gene when all molecules have one length. Reads without a panel catch up at 60 kb. **b**, The most that path-walk could place and the standard panel could not, at the setting that favours path-walk most. **c**, Panels also give molecules the wrong gene name; the reads alone never did. **d**, SMN candidates with public long reads that did not help build their reference assembly. The sets overlap, and nobody is confirmed as eligible yet.

- **Short reads cannot do it.** SMN1 and SMN2 have exchanged so much sequence that no 31, 51 or 71-base sequence marks either gene ([Figure 4b](#figure-4)). The SMN part of the short-read pilot stopped before any person's reads were scored ([why](frontier/FRONTIER_GENE_PILOT_GATE.md#smn-stopped-before-any-person-was-read)).
- **Long reads need no graph.** In a simulation, molecules as long as the best public nanopore reads (N50 100 kb) place 99.98% of the variants on the right gene with no panel. The path-walk panel adds at most 0.02% over the standard one, or 0.8% if a panel may report only the variants it holds. Even the larger share is below the 1-point margin proposed for the study, so that comparison [is closed](frontier/FRONTIER_GENE_LONG_READS_SCORING.md#recommendation-after-b07s-count). Shorter reads leave more room, but a panel made without a graph does as well there ([count and limits](frontier/FRONTIER_GENE_LONG_READS_ARMS.md)).
- **There are enough people.** Long reads that did not help build the reference exist for 33 of the 55 SMN candidates, or 45 with older and thinner sets ([data sets](frontier/FRONTIER_GENE_LONG_READS_DATA.md)). This replaces a first count of at most 24. The number of people is no longer what stops the SMN comparison.

### 3.3 Other disease genes with a near-identical copy

This [trial](frontier/FRONTIER_GENE_PAIRS.md) asks whether the SMN long-read method, with one set of settings for all genes, works at other places where a disease gene has a near-identical copy. It uses people already used, so it gives development figures only and supports no claim about other people.

#### Which genes were chosen

<a id="figure-10"></a>

![Figure 10: other disease genes with a near-identical copy](figures/figure-10.png)

**Figure 10. Other disease genes with a near-identical copy.** A count on the assemblies of 20 people used before, without any read. It decided where the long-read method of SMN was tried next. It does not show how well the method works there. **a**, How often the 40 kb further out give a gene copy the same name as the 10 kb that the method uses. The limit is 95%; *NCF1* fails it, and so does SMN, which is read in any case as the control. **b**, Copies that hold a stretch of another copy's bases, where ordinary mapping is most likely to go wrong. **c**, Changes that a test could check in the twelve people whose reads can be used. At least 60 are needed (filled points), and *HBA2* has 5.

A count on assemblies [chose eight of ten](frontier/FRONTIER_GENE_PAIRS.md#result-of-the-count): *CYP2D6*, *CYP21A2*, *TNXB*, *PMS2*, *STRC*, *OTOA*, *IKBKG* and *GBA1*.

**Corrected on 27 December 2026.** The first count missed *CYP2D7* and *CYP2D8P* in three haplotypes that have *CYP2D6* twice. The repeated count changes only the numbers of *CYP2D6*, and Figure 10 shows the new ones. The choice of genes is the same.

#### Two comparisons on reads

The public long reads of twelve people were read once for all eight genes, with SMN as the control, and compared with the assemblies. The first comparison showed two faults in our programs. After their repair the same calls were compared once more.

<a id="figure-13"></a>

![Figure 13: long reads at eight other disease genes, before and after two repairs](figures/figure-13.png)

**Figure 13. Long reads at eight other disease genes, before and after two repairs.** Twelve people used before (11 at *OTOA* and *IKBKG*), by limits set before. Open points are the first comparison, as run. Filled points are the same calls after the repair of faults that were found in these same people. **a**, Wrong claims on the disease gene and its copies together: changes on the wrong gene, on both genes when one has it, and changes that no copy has. The limits were set for these. **b**, The same on the disease gene alone. Lines are 95% intervals over people. An error seen in none of 12 people could still occur in up to 26% of people.

- **Four genes kept the limits at once:** *TNXB*, *PMS2*, *OTOA* and *IKBKG*, with at most 5% wrong claims and at least 80% of the changes found. They still keep them after the repair. The method works there in these people.
- **Four genes missed the limit first:** *CYP2D6*, *CYP21A2*, *STRC* and *GBA1*, with 6.0 to 21.7% wrong claims. After the repair they have 0.5 to 4.8%. That doesn't show that the method works there, because the same people can't confirm a repair made on them.
- ***GBA1* stays doubtful.** On the disease gene itself 8 of 99 claims are still wrong, which is 8.1% (95% interval 2.9 to 14.8%). All eight come from molecules without a gene name. Without such calls no wrong claim is left on *GBA1*, and all its changes are still found.
- **[The two faults](frontier/FRONTIER_GENE_PAIRS.md#two-faults-in-my-programs).** Molecules without a gene name are placed on the disease gene, and bases that only show where the two genes differ were not always dropped. At *CYP2D6* the reference missed copies.
- **Finding the changes is not the problem.** At all eight genes 98 to 100% of them were found on the right gene, both times.
- **The repair could have a price that this test hardly measures.** Where a disease gene really carries its copy's bases, and only molecules without a name show it, the repaired program drops the call. No change on a disease gene was lost that way here. But such conversions cause disease at *GBA1* and *CYP21A2*, and none of the 39 *GBA1* copies in the count has one.
- **What comes next.** [Rules](frontier/FRONTIER_GENE_PAIRS_NEW_PEOPLE.md) are written for a test of seven of these genes, without *CYP2D6*, in the 32 people of the SMN study. They played no part at these genes. The test was approved on 28 December. When 21 of the 32 people were read, one step had run out of memory in fewer than 5 of them. A [rule](frontier/FRONTIER_GENE_PAIRS_NEW_PEOPLE.md#a-step-after-the-reading-that-fails) for running such a step once more was added before any comparison. *GBA1* is not expected to pass its main verdict.
- **The SMN result does not change.** That study keeps its program and its numbers.

### 3.4 CYP2D6 pilot

<a id="figure-4"></a>

![Figure 4: gene benchmark in development](figures/figure-4.png)

**Figure 4. Gene benchmark in development.** Nothing here is an accuracy result. **a**, CYP2D6 pilot on four test people. Filled points follow the rules written beforehand and stay the pilot's result. The matching rule was changed after they had been seen, and open points show the new score. The y axis starts at 80%. **b**, Share of a gene's assembled copies that carry the best 51-base sequence absent from the partner gene. SMN1 and SMN2 stay below the 90% the short-read readout needs. **c**, Usable variants per person: full range, quartiles and median. **d**, Simulated power for an assumed gain of 2.9 points. The gain comes from 22q11.2, so the curves are optimistic.

- **Result.** Every check written beforehand passed. Path-walk (B+) placed one more variant on the correct copy than the standard panel (A+). Four people are too few to call that a gain. A panel made without a graph (C+) first scored higher, because the scorer gave the two graph panels no credit for one stretch that can be written in several equal ways. The scorer was then repaired, and B+ and C+ are equal ([result](frontier/FRONTIER_GENE_PILOT_GATE.md#result-at-cyp2d6)).
- **What holds it up.** A second count of each person's gene copies guards against errors in the assemblies. At SMN it works: 20 of 21 people with low-coverage genomes and 35 of 37 with Omni-C reads come within half a copy. At CYP2D6 both sources fail (20 of 34 and 56 of 72), so the CYP2D6 genes of most candidates cannot be opened for scoring until another source passes ([result](frontier/FRONTIER_GENE_REFERENCE.md#result-usable-at-smn-not-at-cyp2d6)).

## Paper draft

The paper draft (revised 2026-12-13, all tiers and frontier experiments) is [docs/paper/manuscript.md](paper/manuscript.md), generated from `manuscript.src.md` by `python3 docs/paper/number_refs.py`. Every number in it comes from the ledger scripts in [docs/paper/ledger/](paper/ledger/), which read the committed result files; [paper-ledger.md](paper/paper-ledger.md) lists the open items and [verification-report.md](paper/verification-report.md) says what is still missing before submission. The November draft and its five figures are kept in [docs/history/manuscript-2026-11-28.md](history/manuscript-2026-11-28.md) and [docs/paper/figures/](paper/figures/).
