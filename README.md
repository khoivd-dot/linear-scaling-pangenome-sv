# Pangenome graphs in pieces, and the right gene copy

[![Tests](https://img.shields.io/badge/tests-938%20passed%2C%2016%20skipped-brightgreen)](tests/)
[![Website](https://img.shields.io/badge/website-live-blue)](https://web-lemon-zeta-40.vercel.app)
[![GitHub Pages](https://img.shields.io/badge/GitHub%20Pages-live-2ea44f)](https://khoivd-dot.github.io/linear-scaling-pangenome-sv/)
[![DNAnexus](https://img.shields.io/badge/DNAnexus-Group11__2026-orange)]()

A **pangenome graph** holds the DNA of many people in one structure, so that differences between them are not lost. Building one takes a lot of memory, and the DNA that exists in several near-identical copies is easily misread. This project works on both problems:

1. **Build** the graph in pieces, in parallel, and join the pieces without losing accuracy.
2. **Read** the differences between people correctly where DNA is duplicated.
3. **Place** each difference on the right copy of a gene, which matters when one copy causes a disease and the other doesn't.

![Two drawings. First: genomes are cut at the same places, one small graph is built per piece, and the pieces are joined. Second: a short read fits both of two near-identical copies, while a long read also covers the sequence beside its copy.](docs/figures/overview.png)

**Where to go next:** [what we found](#what-we-found) · [what is running now](#what-is-running-now) · [try it](#try-it) · [find your way](#find-your-way) · [words used here](#words-used-here) · [website](https://khoivd-dot.github.io/linear-scaling-pangenome-sv/)

This is research software in development. It is not validated for clinical use.

## What we found

<!-- glance:start (scripts/readme_glance.py) -->
| Question | Answer so far | What it rests on | Part |
|---|---|---|---|
| Can a graph be built in pieces? | **Yes** | On an arm of chromosome 21, accuracy is 0.976 in one go and 0.976 in pieces. Peak memory falls from 12.1 to 1.0 GB | [1](#part-1-a-graph-can-be-built-in-pieces) |
| How are variants in duplicated DNA read best? | **From a graph built in pieces, or with path-walk** | Accuracy 0.87 in one go with the standard export, 0.95 in pieces, 0.94 in one go with path-walk (one region) | [2](#part-2-path-walk-better-at-one-duplicated-region-no-gain-shown-across-60) |
| Does path-walk also help to genotype new people? | **At one region, in the second of two tests** | Better in 11 of 11 people. The first test, with 8 of 11, had missed its rule | [2](#part-2-path-walk-better-at-one-duplicated-region-no-gain-shown-across-60) |
| Does path-walk help across many duplicated regions? | **Not shown** | In 60 random regions and 25 new people it is 0.8 points behind the route of the Human Pangenome Reference Consortium on average. The 95% interval, 2.6 behind to 1.0 ahead, is too wide to call it "no worse" | [2](#part-2-path-walk-better-at-one-duplicated-region-no-gain-shown-across-60) |
| Can long reads put a change on the right one of two near-identical genes? | **Yes at *SMN1* and *SMN2*** | 1,230 of 1,233 changes on the right gene, none on the wrong one, in 32 new people | [3](#part-3-long-reads-find-the-right-gene-copy-at-smn) |
<!-- glance:end -->

"Accuracy" is the F1 score, from 0 (nothing right) to 1 (everything right). [All results in one table](docs/RESULTS.md#all-results-in-one-table) includes the experiments that failed.

### Part 1. A graph can be built in pieces

The tool we build on, [PGGB](https://github.com/pangenome/pggb), builds a graph in one go and compares all genomes with each other. That needs more memory and time with every genome added. We cut the region at the same places in every genome, build one graph per piece, and join them.

![Two bar charts. Memory: a graph built in one go needs 12.1 GB for 6 genome copies and gives no result for 20 or 40, while the largest piece needs 1.0, 1.5 and 3.0 GB. Accuracy: 0.976 both ways.](docs/figures/part-1.png)

*31 million bases of chromosome 21. **a**, Peak memory. Hatched: the build in one go gave no result on a machine with 16 GB. **b**, Accuracy with 6 genome copies.*

- **Cut without overlap.** Where you cut matters little. Overlapping pieces add extra sequence at the seams.
- **It saves memory first.** Computing time is about the same, but the pieces run side by side.
- **Limit:** on this chromosome arm the two ways could be compared with 6 genome copies only, because the build in one go gave no result with more.

[Part 1 in detail](docs/RESULTS.md#part-1-building-a-graph-in-pieces)

### Part 2. Path-walk: better at one duplicated region, no gain shown across 60

Some long stretches of the human genome exist in two or more near-identical copies. A graph can merge such copies, and the standard way to export variants (`vg deconstruct`) then loses or misplaces some of them. Our program **path-walk** follows each genome's own path through the graph instead.

![Four charts. At one region, accuracy is 0.87 for a graph built in one go with the standard export, 0.95 built in pieces, 0.94 built in one go and read with path-walk, and genotyping accuracy rises for all 11 people. Across 60 regions path-walk is on average 0.4 points behind the standard export and 0.8 points behind HPRC's route: most regions hardly differ, and a few differ by up to 33 points.](docs/figures/part-2.png)

*Upper row: one region, 22q11.2. **a**, Accuracy of the variants read from the graph. **b**, Accuracy when 11 people who are not in the graph are genotyped from ordinary short reads (one line per person; the axis does not start at 0). Lower row: the main test, 60 random regions and 25 new people. **c**, **d**, Difference in genotyping accuracy in each region. Above 0, path-walk is better.*

- **At one region it helped.** Building in pieces and path-walk reach about the same accuracy there. Genotyping improved for all 11 people in the second of two tests. The first test had missed the rule set beforehand; we found a setup fault, repaired it and tested again on other people.
- **Across 60 regions no gain is shown.** The first question was whether path-walk is no worse than the route of the Human Pangenome Reference Consortium (HPRC). It is 0.8 points behind on average, and the 95% interval, from 2.6 behind to 1.0 ahead, is too wide to say so. We don't claim a gain over the standard export either.
- **A few regions decide it.** In 42 of the 60, path-walk and HPRC's route are within 1 point. Its large losses shrink when rare long deletions, which join many small variants into one, are set aside. In a trial on ten people already used this raised accuracy by 10.1 points on average in 21 regions picked for it. HPRC's panel gains from the step too, so a new test on unused people and regions is needed ([details](docs/RESULTS.md#trial-of-smaller-sites)).
- **Another program, Locityper, shows no clear lead.** In 188 genes of the main test it puts 6.5 points more changes on the right copy than path-walk with its quality limit, but 17.0% of its findings are wrong against 6.2%. Without a limit the two find about the same, and Locityper is still wrong more often ([details](docs/RESULTS.md#other-programs-on-the-genes)).
- **Outside duplicated DNA** path-walk is slightly worse, so keep the standard export there.

[Part 2 in detail](docs/RESULTS.md#part-2-reading-variants-inside-duplicated-dna) · [the main test in detail](docs/RESULTS.md#main-test) · [use path-walk on your own graph](docs/methods/PATHWALK_GUIDE.md)

### Part 3. Long reads find the right gene copy at SMN

*SMN1* and *SMN2* are almost the same gene, but only the loss of *SMN1* causes spinal muscular atrophy. We found no short sequence that tells them apart. Long reads also cover the sequence beside the gene, and that names the copy.

![Two bar charts for 1,233 changes in SMN1 and SMN2. Usual mapping puts 1,052 on the right gene and 70 on the wrong one, and reports 136 changes that are not there. Naming the copy first puts 1,230 on the right gene and none on the wrong one, and reports 9 that are not there.](docs/figures/part-3.png)

*Long reads at SMN1 and SMN2, in 32 people the method had not seen. **a**, Where the changes end up. **b**, False calls.*

- **At SMN it works.** In 32 new people 1,230 of 1,233 changes were found on the right gene, none on the wrong one, with 9 false calls. No graph is needed for it.
- **Limits at SMN:** if the sequence beside a gene names the wrong copy, this test can't see it. Changes in repeats are not counted. The number of gene copies was right in 56 of 64 cases, so don't take it from this method.
- **At eight other disease genes it is still open.** In twelve people already used, the method kept its limits at four genes. The other four came within them only after we repaired two faults in our programs, and *GBA1* stays doubtful. Because the faults were found in the same people, only new people can show whether it works ([details](docs/RESULTS.md#33-other-disease-genes-with-a-near-identical-copy)).

[Part 3 in detail](docs/RESULTS.md#part-3-putting-a-change-on-the-right-copy)

## What is running now

| Study | Question | State |
|---|---|---|
| Smaller sites, short reads | Setting rare long deletions aside gives two files that can contradict each other. Does joining them help? | Rules and program written, nothing scored |
| Other tools, short reads | How do ctyper and Parascopy compare in the genes of the main test? | Locityper is compared. The other two have not run on these people yet |
| Missing genotypes, short reads | How much accuracy does the standard export lose because we drop sites with many missing genotypes? | Running since 27 December |
| Eight other disease genes, long reads | Does the SMN method work at genes such as *PMS2* and *GBA1*? | Rules for a test of seven genes in 32 new people are written. It needs approval, and nothing is opened |

The rules of each study are written down before its results are opened, and results that miss their rule are reported too. [How each one works](docs/RESULTS.md#part-3-putting-a-change-on-the-right-copy)

### Latest changes

Covers every pull request merged up to #232 (2026-12-27, 17:59 UTC).

| Date | What changed |
|---|---|
| 27 Dec | **Locityper against path-walk on 188 genes of the main test.** With each method's own quality limit, Locityper puts 6.5 points more changes on the right copy, but 17.0% of its findings are wrong against 6.2%. Without a limit the two are about level (+0.5 points; 17.0% wrong against 8.7%). That is no sign that Locityper is better ([Figure 15](docs/RESULTS.md#figure-15)). ctyper and Parascopy are still to come |
| 27 Dec | [Rules](docs/frontier/FRONTIER_GENE_PAIRS_NEW_PEOPLE.md) and program for a test of the long-read method at seven more disease genes, in 32 people who played no part there. Nothing is opened, and the test runs only if it is approved |
| 27 Dec | **Eight other disease genes, after the repair of two program faults:** all eight are now within the limits in the same twelve people, with 0.3 to 4.8% wrong claims. On *GBA1* itself 8.1% are still wrong, over the limit of 5%. The faults were found in these people, so this doesn't show that the method works in others ([Figure 13](docs/RESULTS.md#figure-13)). A count of gene copies was corrected at *CYP2D6*; the choice of genes stays the same |
| 27 Dec | Two steps for the duplicated regions, nothing scored yet: the [program](pipeline/benchmark/frontier/region_screen/region_joined.py) that joins the two files of the trial of smaller sites, and a [list of 75 more regions](docs/frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md#further-regions-without-a-gene) to check, in case a new test on unused people and regions is approved |
| 27 Dec | **Setting rare long deletions aside repairs most of path-walk's large losses.** In a trial on ten people already used, F1 rose by 10.1 points on average in 21 regions picked for it, and one region lost 7.6. HPRC's panel gains 3.6 from the same step ([Figure 14](docs/RESULTS.md#figure-14)). The step is an [option](docs/methods/PATHWALK_GUIDE.md#rare-long-deletions), and the main test stays not settled. [Rules](docs/frontier/FRONTIER_DUPLICATED_REGIONS_JOINED.md) for joining its two files are written |

[All changes](docs/CHANGES.md)

## Try it

The demo runs on invented data. It builds pieces, joins them and compares the result, with no download and no account.

```bash
git clone https://github.com/khoivd-dot/linear-scaling-pangenome-sv.git
cd linear-scaling-pangenome-sv
pip install pyyaml pytest
make demo     # build, join and compare small invented graphs
make test     # run the tests, about a minute
```

`make demo` replaces the website's data in `web/public/data`. To get the real data back, run `git checkout web/public/data`.

| Next step | How |
|---|---|
| Look at a real graph in the browser | Open the [website](https://khoivd-dot.github.io/linear-scaling-pangenome-sv/) (copies: [collaborativebioinformatics](https://collaborativebioinformatics.github.io/linear-scaling-pangenome-sv/), [Vercel](https://web-lemon-zeta-40.vercel.app)), or run `make web` (needs Node.js 20.9 or newer) |
| Read variants from your own graph | [Path-walk guide](docs/methods/PATHWALK_GUIDE.md) |
| Run the pipeline on real human genomes | [Reproduce the experiments](docs/REPRODUCE.md). `make check` lists the programs that are still missing |

## Find your way

| You want to | Go to |
|---|---|
| Understand the method | [How it works](docs/HOW_IT_WORKS.md) |
| See every result, figure and failed test | [Results in detail](docs/RESULTS.md) |
| Check a number | [Figure legends and data](docs/figures/README.md), [result files](docs/results/) |
| Repeat an experiment | [Reproduce the experiments](docs/REPRODUCE.md) |
| Find a file or a program | [Repository guide](docs/REPOSITORY.md) |
| Read the write-up of one experiment | [Index of all write-ups](docs/README.md) |
| Read the paper draft | [Manuscript](docs/paper/manuscript.md) (not ready for submission) |
| See recent papers and data in this field | [Literature page](docs/frontier/FRONTIER_LITERATURE.md) |
| Work on the code | [Contributing](CONTRIBUTING.md); coding agents start with [AGENTS.md](AGENTS.md) |

## Words used here

| Word | Meaning |
|---|---|
| Haplotype, genome copy | One of the two sets of chromosomes a person has. 20 people give 40 haplotypes |
| Assembly | A genome put together from reads, one sequence per haplotype |
| Pangenome graph | Many genomes in one graph. Shared DNA is stored once, and every genome is a path through it |
| PGGB | The PanGenome Graph Builder, the tool that this project builds on |
| Monolithic, chunked | A graph built in one go, and one built in pieces ("chunks") and joined ("stitched") |
| Segmental duplication (SD) | A long stretch of DNA that exists in two or more near-identical copies |
| Variant, change | A place where a genome differs from the reference genome, GRCh38 |
| F1 | Accuracy from 0 to 1. It falls with every variant that is missed and every one that is wrong. "1 point" is 0.01 |
| Genotyping | Finding out which known variants a person has, from their reads |
| Panel | The list of known variants and haplotypes that genotyping starts from |
| Standard export | `vg deconstruct`, the usual way to write a graph's variants to a file |
| Path-walk | This project's way to do it, along each haplotype's own path. `--exact` is the setting used in the main test |
| HPRC's route | The panel made with Minigraph-Cactus, as the Human Pangenome Reference Consortium does |
| Short reads, long reads | Pieces of sequence of about 150 bases, and of tens of thousands of bases or more |
| Pre-registered | The rule for success was fixed before the run |

<a id="figure-1"></a><a id="figure-2"></a><a id="figure-3"></a><a id="figure-4"></a><a id="figure-5"></a><a id="figure-6"></a><a id="figure-7"></a><a id="figure-8"></a><a id="figure-9"></a><a id="figure-10"></a><a id="figure-11"></a><a id="figure-12"></a><a id="figure-13"></a><a id="figure-14"></a><a id="figure-15"></a>
*Looking for Figure 1 to 15? They are now in [Results in detail](docs/RESULTS.md).*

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

This project is also at [collaborativebioinformatics/linear-scaling-pangenome-sv](https://github.com/collaborativebioinformatics/linear-scaling-pangenome-sv).
