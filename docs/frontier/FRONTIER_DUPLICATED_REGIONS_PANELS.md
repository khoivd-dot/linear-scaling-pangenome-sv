# Duplicated regions: the four panels

Status: **rules written on 24 December 2026, before any assembly was opened at these regions. Both steps ran the same day: [which regions the assemblies cross](#result-of-step-1), and [the panels of the three development regions](#result-the-three-development-regions). No reads have been opened.** This page belongs to the [study of duplicated regions with short reads](FRONTIER_DUPLICATED_REGIONS.md), which is [scored](FRONTIER_DUPLICATED_REGIONS_SCORING.md) under rules of its own. It covers two things: which of the drawn regions the panel people's assemblies can carry, and how the four panels that PanGenie reads are made.

The panel people are the 20 donors of [Test 2](FRONTIER_REALISTIC2.md), 40 haplotypes from HPRC Release 2 ([list](../../pipeline/benchmark/tier4/haps_heldout.tsv)). No Release 3 assembly is opened. No reads are used here.

## Step 1: do the assemblies cross the regions?

The screen looked at the reference genome alone. A region is only usable if the panel's own assemblies run through it, and if short reads can still tell its copies apart in those assemblies.

1. **Window.** The region plus, on each side, the nearest 45 kb of GRCh38 without a listed duplication and without N. If there is none within 500 kb, the region fails. 45 kb placed 80 of 80 haplotypes at *SMN* and *CYP2D6*.
2. **Crosses.** Both 45 kb ends lie on one contig of the haplotype, each once, on the same strand, half to twice as far apart as in GRCh38, with no N between them.
3. **Readable share.** The haplotype's own duplicated bases in the window (HPRC's list for that assembly, alignments of 10 kb or more), and how many of them lie under a 31-base word that occurs once in that whole assembly, on either strand.
4. **A region passes** when both haplotypes cross it in at least 16 of the 20 people, and the median readable share over those haplotypes is at least 20%, the screen's cutoff.
5. **A region that fails is replaced** by the next one of its group, in the order that seed 42 gave. The first 24 of each group are looked at. In each group the first that passes is for development, and the next ten are for the [30 random regions](FRONTIER_DUPLICATED_REGIONS_SCORING.md#how-large-the-study-has-to-be) of the main test. The disease set takes its first two that pass and are not among the first four drawn of the random set, because that set had four when both were drawn. So a region can be in both sets, as *HYDIN* is. It is then run once.

A person who does not cross a region is left out of that region's panels in every arm, so all arms always hold the same people.

Two places with a known answer are measured with the regions: 22q11.2 should come out at 20% or more, *SMN* below. They choose nothing. If one of them comes out the other way, this page says so.

16 of 20 is a choice. It keeps at least 32 haplotypes, and PanGenie's result depends on whether the panel holds a person's allele.

### Result of step 1

**There are enough regions for the whole study, and the three development regions stay as drawn.** All 40 haplotypes cross each of those three. The random set is full with 30 regions, and all six published disease regions pass. *HYDIN* and *ATAD3A* lie in both sets, so 37 different regions are left, 19.6 Mb of GRCh38 with their ends. They hold 16 to 20 of the 20 people. All counts are in [`region_people.json`](../results/region_people.json); they name nobody.

| Readable share on GRCh38 | Regions looked at until 11 passed | Failed and replaced |
|---|---|---|
| 20 to 40% | 23 | 12 |
| 40 to 60% | 15 | 4 |
| 60% or more | 11 | 0 |

**Half of the hardest regions had to be replaced, and that limits what the study can say.** Of the 16 that failed, six have no clear end in GRCh38, most of them at a chromosome end or a gap. Nine are crossed by fewer than 16 people. In three of those the two ends lie on opposite strands in most haplotypes, as an inversion against GRCh38 would leave them. One is crossed by 18 people, but its median share is 19%. The random set therefore stands for duplicated regions that assemblies of today cross in one piece and in GRCh38's orientation. It does not stand for the regions with the most rearrangement.

**One of the two places with a known answer was not measured.** *SMN* came out as expected: a median share of 8%. For 22q11.2 I used Test 2's window as it was, and its two ends lie in duplications themselves (100% and 93% of their bases). No haplotype could be placed, so there is no share for it. That is a mistake in the choice of the window. It says nothing about the rule, but it leaves the rule with one check where two were planned.

**One correction to the program after the run.** The disease set has to avoid the first four *drawn* regions of the random set. The program avoided the first four that *passed*, and so gave *HYDIN*'s place to another region. The rule above and the [scoring rules](FRONTIER_DUPLICATED_REGIONS_SCORING.md#the-set-with-disease-genes) both say that *HYDIN* belongs to both sets, and they were written before the run. The program now follows them, a test covers it, and the published six stay as they were. No count changed.

The check took 43 minutes on 4 processors with 32 GB for all 40 assemblies.

### More regions, if the study grows

Written on 25 December 2026, before any further region was looked at. Khoa decides between 30 random regions and 60 (15, 20 and 25 by group). So that the answer can be used at once, the rest of the draw is checked now, by the rule above and on the same 40 haplotypes.

- **All drawn regions are looked at**, in place of the first 24 of each group: 9, 16 and 28 more. Most of the time goes into fetching and reading the assemblies, whatever the number of regions.
- **The order of the draw decides, as before.** Each group's list holds every region that passes, first the one for development. A study of 30 uses the next ten of each list, which are the regions already named, and a study of 60 the next 15, 20 and 25. The rest are spare. Looking at more regions cannot change them.
- **Nothing fills a gap from another group.** If the hardest group runs out before 15, it keeps what it has.
- The regions measured before are not measured again. No Release 3 assembly is opened, and no reads.

**Khoa chose 60 regions and 25 people on 25 December 2026, and the draw has enough regions for it.** The rest of the draw was checked the same day, in 38 minutes on 4 processors:

| Readable share on GRCh38 | Drawn | Pass | For development | In the study | Spare |
|---|---|---|---|---|---|
| 20 to 40% | 35 | 18 | 1 | 15 | 2 |
| 40 to 60% | 44 | 34 | 1 | 20 | 13 |
| 60% or more | 63 | 59 | 1 | 25 | 33 |

- **The hardest group has only two spare regions.** Of its 17 that failed, eight have no clear end in GRCh38, eight are crossed by fewer than 16 people, and one is not readable enough. If more than two of the study's regions fall short in the new people, this group ends below 15.
- The regions named before have the same counts as before and stay in.
- Four of the six disease regions now lie in the random set as well, so the study has 62 different regions, 30.4 Mb of GRCh38 with their ends. They hold 16 to 20 of the 20 people, and 40 of them all 20.
- 22q11.2 was measured with the same unsuitable window as before, so it is still a check that was not made. *SMN* came out at 8% again.

Every region's counts are in [`region_people_all.json`](../results/region_people_all.json).

**The final list has 15, 20 and 25 random regions, as planned.** The truth of the 25 new people was made on 25 December 2026, before any panel was built for these regions and before any of their short reads were opened. 74 regions were judged by [the rule](FRONTIER_DUPLICATED_REGIONS_SCORING.md): at least 15 people who count, and half of the duplicated bases judged.

- **One region failed and was replaced.** In `chr1:248420939-248670880` only 47% of the duplicated bases can be judged. The next of its group (40 to 60%), `chr7:76433861-77179654`, took its place.
- In the 62 regions of the study, 20 to 25 of the 25 people count, and all 25 in 46 of them. At least 54.6% of the duplicated bases are judged in each. With the replacement they come to 30.9 Mb.
- Two of the disease regions, `chr4:8941476-9800170` and `chr3:93808617-93932902`, are not among the 60 random ones.
- HMM-Flagger's files exist for 6 of the 25 people. In their truth, marked stretches occur in only 3 of the 74 regions and cover at most 1.3% of a region's truth. The repeat without them can therefore say little about the other 19 people.

The list and the counts: [`region_main_regions.json`](../results/region_main_regions.json).

### Further regions, without a gene

Written on 27 December 2026, before any of these regions was looked at in an assembly. A [test on unused people and regions](FRONTIER_DUPLICATED_REGIONS_SITES.md#what-follows) may follow, and the first draw has only 45 passing regions left for it (corrected on 27 December 2026 after the check: this page first said 44, an error in B06's count; the table below has the count by group). Khoa has not decided on that test. This check only shows how many regions there would be.

- **The first draw asked for a protein-coding gene that is at least half duplicated.** Without that condition 75 more regions of the [screen](../results/region_screen.json) can be used: all that pass the screen, are at most 1.5 Mb long and are in neither draw.
- Two more would fit the rule and are left out, because this project has worked on these places: `chr22:20141037-20377695` (22q11.2) and `chr17:45414927-45627799` (beside 17q21.31).
- **The check and its rule are the same as for the drawn regions**, on the same 40 haplotypes. No Release 3 assembly is opened, and no reads.
- The two controls are measured again and must come out as before.

| Readable share on GRCh38 | Regions |
|---|---|
| 20 to 40% | 15 |
| 40 to 60% | 26 |
| 60% or more | 34 |

The list is in [`region_further_regions.json`](../results/region_further_regions.json), in order of position. It is no draw.

**49 of the 75 pass, but only 3 of them in the hardest group.** The check ran the same day, in 38 minutes on 4 processors:

| Readable share on GRCh38 | Looked at | Pass | No clear end in GRCh38 | Fewer than 16 people cross | Left in the first draw | Together |
|---|---|---|---|---|---|---|
| 20 to 40% | 15 | 3 | 8 | 4 | 2 | 5 |
| 40 to 60% | 26 | 19 | 1 | 6 | 12 | 31 |
| 60% or more | 34 | 27 | 1 | 6 | 31 | 58 |

- **A new test cannot have 15 regions in the hardest group, as the main test had.** Five is the most, whatever the size of the test. Its design has to say what it does with so few.
- "Left in the first draw" are the regions that passed there and are neither a development region nor in the main test, 45 in all. The region that failed in the 25 people is not counted. For 11 of the 45 the truth of those 25 people was made and judged, as spares. None of the 45 has a panel, a genotype or a score.
- No region failed on its readable share. Of the 16 that too few people cross, 13 are crossed by nobody with both haplotypes. In 10 of these, no haplotype has both ends in its alignment chains to GRCh38.
- The 49 have 18 to 20 of the 20 people, and 37 have all 20. With their ends they come to 16.4 Mb of GRCh38.
- Both controls came out exactly as before: *SMN* at 8%, and 22q11.2 without a value.

Every region's counts are in [`region_people_further.json`](../results/region_people_further.json); they name nobody.

### How the main regions are built

Written on 25 December 2026, before any panel of a main region existed.

- **Four panels:** `standard`, `standard_keep`, `pathwalk_exact` and `mc`. Path-walk's defaults were [not chosen](FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md#result-so-far) and are not built.
- **`standard_keep` gets one hour a region.** It took up to 6 minutes in the development regions, and its time grows with the size of the largest sites. If it does not end in time or in memory, the region goes on without it, and the results say for how many regions this happened.
- **The new people's assemblies come before their reads.** The [scoring rules](FRONTIER_DUPLICATED_REGIONS_SCORING.md#who-is-in-it) ask for a least number of people who can be judged in a region, and a region can fall short: in the regions chosen so far, 16 to 20 of the 20 panel people cross with both haplotypes. So the truth is made first, for the chosen regions and the next five of each group. Only the number of people per region and the share of duplicated bases that can be judged are read from it. A region that falls short is replaced by the next of its group, and the list is final before any panel is built or any read is opened.
- **Release 3 has no chain files.** The ends of a window are therefore looked for in the whole assembly with minimap2 (`region_people.py person --no-chains`). Everything after that is the same as for the panel people. On the ten development people this has to give the windows that are already there.
- **A region without its other three panels** is tried a second time. If that fails too, the next region of its group that passes takes its place, before any read of the new people is opened. Every such exchange is reported with its reason.

## Step 2: the panels

| Panel | Graph | From graph to records |
|---|---|---|
| `standard` | PGGB, `-p 98 -s 10000 -k 47`, as in Test 2 | `vg deconstruct -a`, `vcfbub -l 0 -a 10000`, `vcfwave -I 1000` |
| `standard_keep` | the same graph | `vg deconstruct -a`, `vcfbub -l 0 -r 100000`, `vcfwave -I 1000` |
| `pathwalk` | the same graph | [path-walk](../methods/PATHWALK_GUIDE.md) with its defaults |
| `mc` | Minigraph-Cactus v4.0.0, default settings, same people | its own VCF (`vcfbub -l 0 -r 100000`), no vcfwave; alleles are split where their path meets GRCh38's again |
| `pathwalk_exact`, exploratory | the PGGB graph | path-walk with `--exact`. It costs almost nothing more and decides nothing |

- **"Without the 10 kb limit" still has a limit.** With none at all, one site could cover a whole region and nothing could be genotyped inside it. The arm uses the limit that Minigraph-Cactus uses itself, 100 kb of GRCh38. The difference between `standard_keep` and `mc` is then the graph and vcfwave.
- **`mc` follows the idea of HPRC's published PanGenie route** ([genotyping-pipelines](https://github.com/eblerjana/genotyping-pipelines)): no vcfwave, and large sites taken apart at the nodes that the allele and GRCh38 share. That repository has no licence file, so its code is not copied. Ours is a new program, and it stops if the records of any allele do not give back that allele. It is not HPRC's own panel, which holds other people.
- **After the export nothing differs.** The same converter as in Test 2 (`heldout.py bubbles`) turns each panel into sites for PanGenie: records less than 31 bases apart are joined, and a site missing in more than 20% of haplotypes is dropped. The second is also HPRC's rule.
- **Every panel is checked against the assemblies** it came from: the records are put back into GRCh38, and the result is compared with each haplotype (`arms.py reconstruct`).

Then the script runs on the three development regions. Seconds, processor seconds and the highest memory of every step are recorded, because the cost estimate for Khoa needs them. The development regions may change the settings above. Any change is written here before the other regions are built.

## Result: the three development regions

**HPRC's route is the panel to beat.** It keeps the assemblies' own sequence better than path-walk with its defaults in all three regions, and much better than our standard export. The numbers say how faithful each panel is. They do not say how well PanGenie genotypes with it, because no reads have been opened.

All 40 haplotypes are in every panel. Each haplotype was cut into pieces of about 25 bases and compared with what the panel says about it. The table counts only pieces in which the assembly differs from GRCh38, and gives the share that the panel spells exactly as the assembly does.

| Panel | chr15:43.6 Mb | chr16:20.4 Mb | chr22:23.3 Mb |
|---|---|---|---|
| `standard` | 92.6% | 97.1% | 97.8% |
| `standard_keep` | 92.4% | 97.2% | 98.2% |
| `pathwalk` | 97.5% | 98.2% | 99.2% |
| `mc` | 98.8% | 100% | 100% |
| `pathwalk_exact` | 100% | 100% | 100% |
| Changed pieces | 5,929 | 11,851 | 28,630 |

`standard_keep` rests on slightly different pieces (5,942, 11,768 and 28,687), because its larger sites leave other places to compare. "100%" for `mc` on chr22 is 28,628 of 28,630.

- **The 10 kb limit hardly matters here.** Taking it away changes the standard export by at most 0.4 points. At *SMN* it was the main cause of loss.
- **What the standard export loses is mostly genotypes set to missing**, not wrong sequence.
- **Path-walk's own losses are its two known record faults.** The converter had to skip 178 to 269 of its overlapping calls in each region. `--exact` repairs both faults and loses nothing.

**What follows for the main test:**

1. **A win over `standard` alone would prove little.** The comparison that counts is path-walk against `mc`. `mc` misses at most 1.2% of the changed pieces, so I do not expect a gain over it as large as Test 2's 5.9 points over the standard export. Only reads can show whether there is one.
2. **I propose `--exact` as the path-walk arm of the main test.** It is not decided by this page. Both versions are built, so the development people's reads can compare them, and the choice has to be written down before any other region is built. Test 2 used the defaults, and its result stands as it is.

All numbers: [`region_panels_development.json`](../results/region_panels_development.json).

### Time, memory and cost

Measured one region at a time on a machine with 4 processors and 32 GB:

| Step | chr15 (281 kb) | chr16 (286 kb) | chr22 (505 kb) |
|---|---|---|---|
| PGGB graph | 251 s | 261 s | 468 s |
| Minigraph-Cactus graph and VCF | 149 s | 153 s | 158 s |
| `standard_keep`, mostly vcfwave | 4 s | 42 s | 358 s |
| Everything else together | 21 s | 18 s | 39 s |
| Whole region | 425 s | 474 s | 1,023 s |
| Most memory added by a step | 0.7 GB | 1.4 GB | 2.5 GB |

Lengths include the ends. Together with its setup the machine ran for 36 minutes.

**The other 34 regions should cost about $3 to $5 to build, an estimate.** They hold 18.5 Mb. PGGB took about 3,000 to 3,300 processor seconds per Mb here, and 7,600 for Test 2's one region of 2.9 Mb, so 17 to 39 processor hours. With the other steps, and with processors that are not always busy, that is about 40 to 70 processor hours at $0.07, or 5 to 9 hours on 8 processors. The least certain step is `standard_keep`: vcfwave's time grows with the size of a site and not only of the region, and three of the regions are longer than 1 Mb. The script for the other regions therefore gives it [a time limit](#how-the-main-regions-are-built).

## Result: the 62 regions of the main test

**All 62 regions have their panels, and path-walk `--exact` and HPRC's route say nearly the same about the assemblies.** The panels were built on 25 December 2026, before any new person had a genotype. The table gives the share of changed pieces that a panel spells exactly as the assembly does, of 1.28 million pieces.

| Panel | Regions | All pieces | Median region | Lowest region | Regions with 99% or more |
|---|---|---|---|---|---|
| `standard` | 62 | 97.0% | 97.8% | 83.6% | 4 |
| `standard_keep` | 59 | 94.3% | 97.6% | 18.4% | 5 |
| `mc` | 62 | 99.1% | 100.0% | 80.2% | 50 |
| `pathwalk_exact` | 62 | 99.6% | 100.0% | 80.8% | 57 |

- **Path-walk and `mc` differ by more than 0.05 points in 22 regions:** path-walk keeps more in 16 and less in 6. This says how faithful the panels are, and not how well PanGenie genotypes with them.
- **Both keep only 80% in `chr16:14687148-15398378`.** Most haplotypes there carry a large inversion against GRCh38, and nearly all losses are on pieces that lie on the other strand. The standard export keeps 92% there, because it still writes some of the small changes inside the inversion.
- **Three regions have no `standard_keep`:** `chr2:86708834-87995626`, `chr16:74328242-74556263` and `chr1:161442834-161677104`. It did not finish within its hour. They leave [that comparison only](FRONTIER_DUPLICATED_REGIONS_SCORING.md).

**In four regions the export without the 10 kb limit is far worse than the one with it.** All four are in the hardest group:

| Region | `standard` | `standard_keep` |
|---|---|---|
| `chr16:14687148-15398378` | 91.8% | 18.4% |
| `chr11:4217830-4341822` | 83.8% | 60.8% |
| `chr15:30076789-30844901` | 97.2% | 66.1% |
| `chr15:84045983-84596420` | 95.1% | 72.4% |

I ran the steps again for all four, and the cause is the same. PGGB folds copies of GRCh38 that resemble each other onto one another. A long site around one copy, with 20 to 68 kb of GRCh38, passes the limit of 100 kb, and `vcfbub` then drops every small site that belongs to it. The same small sites also describe the other copies, elsewhere in the window, and there nothing takes their place. In each region 755 to 4,118 small sites are lost in this way. With the limit of 10 kb the long site is opened, and its small sites stay. In the other 55 regions the two exports are within 3 points of each other.

The setting was fixed beforehand and stays. A gain over `standard_keep` in these four regions can come from this side effect, so it should not be put down to the 10 kb limit alone.

**Time and cost.** The three machines ran for 18.9 hours in all, about $6.60. PGGB took 9.2 hours of that, Minigraph-Cactus 3.2 and `standard_keep` 2.0, without its three failed attempts of an hour each. The estimate was $4.30.

All numbers: [`region_panels_main.json`](../results/region_panels_main.json).

### Sites that the last step drops

*Counted on 27 December 2026, after the main result was known, from the saved reports of these panels. It describes the panels and tests nothing.*

The [trial of one `vg` command](FRONTIER_DUPLICATED_REGIONS_CLUSTER.md#seen-after-the-result) pointed to the rule that drops a site when more than 20% of the haplotypes have no genotype there. This is how often it acted in the 62 regions:

| Panel | Regions | Regions with a dropped site | Sites dropped | Share of sites | Share of the panel's changes dropped with them |
|---|---|---|---|---|---|
| `standard` | 62 | 62 | 3,572 of 153,491 | 2.3% | 6.2% |
| `standard_keep` | 59 | 59 | 3,315 of 133,041 | 2.5% | 8.1% |
| `mc` | 62 | 7 | 3,183 of 143,562 | 2.2% | 2.5% |
| `pathwalk_exact` | 62 | 0 | 0 of 137,323 | 0% | 0% |

- **The last column counts what the panel itself still had.** Each change counts once for every haplotype that carries it. Haplotypes without a genotype are not in it, and a dropped site has more than 20% of them. So the 6.2% is too low as a measure of what the haplotypes lose.
- **The rule never touches path-walk's panel. A small part of that is a habit of writing.** Path-walk writes a genotype for every haplotype. Where it could not compare a haplotype with GRCh38, it writes GRCh38, while `vg` leaves the genotype out. That hides 2,521 real changes, 0.2% of the 1.28 million changed pieces, and 2,383 of them are in one region, `chr16:14687148-15398378`. The 99.6% above already counts them as lost.
- The rule takes something out of the standard export in every region.
- **In `mc` the losses sit in few places.** Four regions hold 2,941 of its 3,183 dropped sites: `chr4:68504931-69457722`, `chr4:8941476-9800170`, `chr15:84045983-84596420` and `chr16:14687148-15398378`.
- **Does it go with the scores?** Over the random regions I compared the share of changes dropped from a panel with path-walk's lead over that panel. The two go together clearly for `standard_keep` (rank correlation 0.56, 57 regions) and weakly for `standard` (0.19, 60 regions). For `mc` it is 0.28, but only 6 of the 60 regions have any loss, too few to say. The cause is open, because hard regions may both lose sites and score worse. None of this shows how much the scores would change without the rule.
- **That was tested directly once, in one person at 22q11.2.** [Without the rule](FRONTIER_HELDOUT.md#fairness-rerun-without-the-missing-haplotype-filter-run-46350486301), the standard export rose from 0.854 to 0.914 F1 inside duplications, about two thirds of its gap to path-walk (0.947). That run used reads of the region only, which make genotyping easier.

**It was then tried in 19 regions with ten people used before, and the answer is open.** Without the rule the standard export gains 0.88 points of F1 on average (-0.05 to +1.81). [Result](FRONTIER_DUPLICATED_REGIONS_MISSING.md#result).

The rule is HPRC's as well and was fixed before any panel was built. It stays as it is for the main test. Numbers of each region: [`region_panels_dropped_sites.json`](../results/region_panels_dropped_sites.json).

**An option of path-walk for these stretches.** Since 27 December 2026 `--missing-outside` writes a missing genotype, and not GRCh38, where a haplotype was not compared. It is off by default, so path-walk's output stays the same. In any case path-walk now prints how many haplotypes and bases it did not compare. I ran it on the three regions that have such stretches inside the region itself, from the saved graphs and without reads:

| Region | Haplotypes with such a stretch | Bases not compared, region alone | Sites of the panel | Sites that the 20% limit would then drop |
|---|---|---|---|---|
| `chr16:14687148-15398378` | 23 of 36 | 6.4% | 1,918 | 311, of them 60 in the region and the rest beside it |
| `chr1:12780115-13393767` | 1 of 40 | 0.9% | 2,350 | 1, beside the region |
| `chr7:128464296-128659852` | 1 of 40 | 0.06% | 1,427 | 0 |

- **Without the option each output is the file of the main test, byte for byte.** With it, the only edit is that a 0 becomes a missing genotype. No change that the export spells right is lost at this step.
- **It hides less, but it also takes back genotypes that were right.** In chr16 6,908 pieces of the haplotypes become missing. Of these 2,205 were real changes given as GRCh38, 4,682 were GRCh38 and given correctly, and 21 were spelled wrongly. Path-walk can't tell these apart, because it did not look. In that export 168 real changes stay given as GRCh38, because there is no record to mark. These counts are of path-walk's own output, before sites are joined, so they differ a little from the 2,383 above.
- **The 20% limit then makes it cost more.** The 60 sites in `chr16:14687148-15398378` would go for everybody. They hold 184 of the 16,908 non-GRCh38 genotypes that the panel has in the region (1.1%, counted once per haplotype). The 251 sites beside the region hold 1,081 more.
- **There is no test with reads.** Only one region could change by more than a little, and one region says nothing about others. The option is for an honest file and not for a better score.

## Running it

`region_people.py` does step 1 and writes each region's input. `region_panels.sh IN.fa WORK RESULTS` does step 2 for one region. Both are in [`region_screen/`](../../pipeline/benchmark/frontier/region_screen/). Sequences and calls of single people stay in private storage. Only totals are published.
