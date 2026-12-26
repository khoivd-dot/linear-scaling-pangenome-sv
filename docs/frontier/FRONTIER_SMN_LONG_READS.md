# SMN with long reads alone (B02)

Status: **finished (26 December 2026). In 32 new people, long reads alone found 1,230 of 1,233 small changes on the right gene, none on the wrong one, and missed 3. As a mean over people that is 99.8% (95% interval 99.5 to 100%). There were 9 false calls.** The people were read once and [compared once](#result-in-32-new-people), with settings fixed before. An error seen in none of 32 people could still occur in up to 11% of people. Copies where the naming rule itself is wrong are not in these numbers. This direction was chosen on 24 December, next to the study of [duplicated regions with short reads](FRONTIER_DUPLICATED_REGIONS.md).

## The question

How many verified small changes in SMN1 and SMN2 do HPRC's new nanopore reads find on the right gene, without a graph and without a panel? There is one arm and no comparison, so the result says nothing about path-walk. [B07's count](FRONTIER_GENE_LONG_READS_ARMS.md) showed that molecules of this length name the gene by themselves in 99.98% of cases, with invented molecules and evenly spread errors. This study tests that with real reads.

## What published work already shows

Long reads on SMN are not new. The papers were found through PubMed; for CASMA2 only the abstract could be read.

| Work | Reads and people | What was checked |
|---|---|---|
| Paraphase, [Chen et al. 2023](https://doi.org/10.1016/j.ajhg.2023.01.001) | PacBio HiFi, 438 people | Copy numbers: 99.2% (SMN1) and 100% (SMN2) agree with other methods. Haplotypes and variants are called per copy |
| HapSMA, [Zwartkruis et al. 2025](https://doi.org/10.1186/s13073-025-01448-2) | Nanopore, 29 people from HPRC and 31 patients | Single-base changes against Paraphase on HiFi reads of the same HPRC people: median 98.0% found, 97.9% of the calls shared. In 29 patients against long-range PCR with Illumina: 93.0% and 92.9% |
| CASMA2, [Li et al. 2026](https://doi.org/10.1016/j.jmoldx.2025.10.009) | Long reads for the clinic, 414 blood and 303 dried blood samples | Copy numbers (100% correct). Small changes are reported as found |
| [Berzal-Serrano et al. 2026](https://doi.org/10.1038/s41525-026-00579-8) | Long reads for 10 of 78 patients | Copy numbers with three other methods. Six new hybrid structures of SMN1 and SMN2 |

So copy numbers, carrier screening and hybrid genes are covered, with patients and with more people than we have. HapSMA has also measured single-base changes on HPRC people. This study can add four things:

1. **A stricter reference.** HapSMA was compared with another program that reads the same two genes. Here the reference is the person's assembled sequence, with a mask, an independent count of gene copies and two reviewers.
2. **The wrong gene as an error of its own.** The comparisons above count a change as shared or not. We count separately how often a true change is put on the other gene, and how often the reads cannot say.
3. **Insertions and deletions.** HapSMA's comparison leaves them out. Nanopore reads are weakest there.
4. **Reads that had no part in the reference**, for people chosen by a rule before anything was called.

If the results for single-base changes come out near HapSMA's 98%, that confirms known work. It should be written up that way.

## The development person

The rule, written before it was applied:

- The person is one of the 38 development people whose SMN haplotypes are both anchored in the Release 2 assembly.
- They have no role in the pilot: not in the panel, not a thresholds person, not a test person. The test people's SMN reference stays sealed.
- HPRC sequenced them again with R10.4.1 in one of the four rerun sets, and all their nanopore runs in the Release 2 index are R9.4.1.
- They are in the 1000 Genomes high-coverage set, so that each run can be checked against published genotypes.
- The first by keyed digest is taken. Nothing about their genes, read depth or file size plays a part.

Applied on 24 December after the rule was committed (`52f2442`): 25 of the 38 have new runs, and 9 of these have no role in the pilot and meet the other points. The ID stays with the custodian. A person who fails the check of the runs is replaced by the next one.

**Runs.** All R10.4.1 ultra-long runs of the person in the rerun sets and in the 2026 top-up. If a run was base-called twice, the newer version counts. The program stops if one of the names is in the [Release 2 index](https://github.com/human-pangenomics/hprc_intermediate_assembly/blob/main/data_tables/sequencing_data/data_ont_release2_v1.0.index.csv). The list holds each file's address, size and Amazon tag. Its keyed checksum was recorded before a read was opened: `0d0a72082a16981ff21726fdaa837b77177fdd21b6d182e5f9f0d6d4d7946372`. (A plain checksum could be undone by trying all 157 people.) The download stops if a file no longer has that tag.

## The steps

[`smn_long_reads.py`](../../pipeline/benchmark/frontier/gene_benchmark/smn_long_reads.py) does everything except mapping (minimap2 2.31), file handling (samtools) and calling (longcallD 0.0.12). Both programs have the MIT licence, and longcallD has no separate model file. Clair3 is left out because the licence of its models is not stated.

1. **Find.** Each file is streamed once and never stored. Every molecule is mapped to four pieces of GRCh38: SMN1 and SMN2, each with 10 kb on both sides, and two single-copy stretches of 100 kb beside the duplicated block. A molecule is kept if at least 5 kb of it match one piece with 95% identity. Its mapping quality is not looked at, because a molecule that fits both genes has a quality of zero.
2. **Name.** The molecule is mapped to each gene alone. Over the part of the 10 kb after the gene that it covers, the gene with at least 10 fewer differences gives the name. This is the reference's own rule. A molecule that holds two copies of the gene is treated as two.
3. **Call.** longcallD runs three times with its nanopore settings: on the molecules named SMN1, on those named SMN2, and on those without a name. A change that only the last group shows is "gene unknown". Two rules were added after the eight development people ([why](#what-was-repaired)). A changed base that the caller leaves out is added if at least 15% of the molecules there, and at least five, show it. An insertion or deletion, or an added base, is dropped if it sits on the molecules of one strand more than chance explains (Fisher's exact test, 5%).
4. **Report.** One row per change inside a gene, with its gene, the number of molecules that show it and the number that cover it. Insertions and deletions are written the way the reference writes them.

Step 1 differs from B07's plan, which mapped to all of GRCh38. Mapping to the four pieces needs far less memory and time. Molecules from elsewhere in the genome are kept out by the 5 kb and 95% limits. The depth beside SMN shows whether too many or too few came through.

Uncorrected reads only, [for the reasons B07 gives](FRONTIER_GENE_LONG_READS_ARMS.md#uncorrected-reads-only).

Two limits are known already. longcallD expects two copies of a sequence, and a person can have three or four of one gene; a change on one of four copies is then near its lower limit of 20% of the molecules. And a molecule that ends inside the gene has no name, so depth with a name is lower at the start of the gene than at its end.

### Checks

- **Invented reads.** On 30x of invented molecules with 1% errors from GRCh38's SMN block, with 48 planted changes on four gene copies, the steps found all 48 on the right gene and nothing else inside the genes.
- **Right person.** At common single-base sites beside SMN the bases of each run are compared with the published genotypes of all 3,202 people of the 1000 Genomes high-coverage set. The person's own genotypes have to be the closest, or as close as those of people who are the same there. Otherwise the run is left out. For the main run this rule has a [margin](#each-run-has-to-belong-to-its-person).
- **Against the person's assembly.** This tests the program, on a person whose reference is known to us. The settings may change afterwards. They are then fixed, and this person is never counted in a result.

## The first person

Read twice on 24 December with the commit `445a0df`, once with each of minimap2's settings for step 1. Both runs of this person fit the published genotypes better than any other of the 3,202 people do, and the depth agrees with the number of copies in the assembly to within half a copy.

- **Inside the mask every change was found on the right gene**, single bases as well as the few insertions and deletions, and nothing else was called there. These are fewer than 30 changes in one person. A method that misses one change in ten could still give this result by luck, so it shows that the steps work and gives no error rate.
- **Outside the mask** the assembly itself is not certain. Where assembly and calls differ, it is nearly always the length of a run of one base.
- **Four in ten molecules got no name**, most of them because they end before the 10 kb after the gene. At least 40 named molecules still covered every checked change. People with thinner reads have less room.
- **The third point above is hardly tested by this reference.** Most insertions and deletions lie in repeats, and the mask leaves repeats out. A statement about them needs more people or a second look at the runs of one base, where HiFi reads support the assembly.

## Eight more development people

One person can't show what goes wrong. The rule above allows nine people, and the other eight are read next, with the same steps and the faster setting. They are not among the main people, and none of them is a thresholds or test person of the pilot. Written before their reads are opened:

- `smn_long_reads.py compare` matches the calls with each person's assembly by the [rules of the gene benchmark](FRONTIER_GENE_SCORING.md) (`match.py`). It counts changes found on the right gene, on the wrong gene, without a gene, and missed, and false calls inside the mask. Single bases are counted apart from insertions and deletions. A change on unnamed molecules counts only if no named molecule shows it and both genes have the same base there.
- Some of the eight lack one of the two genes in their assembly. Any molecule named for the missing gene is a naming error. This shows how often real reads get the 10 kb wrong. It does not show that the 10 kb rule itself is right, because the assembly's copies are named by it too.
- A person whose assembly has no complete mask gives depth and names only.
- The same molecules are read in three more ways, at no extra cost for streaming. The named molecules are thinned at random to 30x and to 15x, measured beside SMN, which tells a laboratory how much sequencing it needs. And all kept molecules are mapped to the whole of chromosome 5 and called without the naming step, with longcallD's normal limit on mapping quality (30). This is what a laboratory gets that does nothing special at SMN ([B06's proposal](FRONTIER_SMN_LONG_READS_ALONE.md#people-and-reads)). These readings describe; they do not decide anything.
- Every error is looked at. The steps may change if the cause is a fault in them, and each change is written down here with its reason. After that the settings are fixed for the [thresholds and test people](FRONTIER_SMN_LONG_READS_ALONE.md#what-stops-it).
- Results are published for all together, never for one person.

### What came out

Totals over the seven people with a complete mask, by the rules above and before any repair ([data](../results/gene_benchmark/smn_long_reads_development.json)):

| Reading | Right gene | Wrong gene | Gene unknown | Missed | False calls |
|---|---|---|---|---|---|
| **Molecules named first** | **254 of 269** | **0** | 11 | 4 | 4 |
| The same, thinned to 30x | 253 | 0 | 8 | 8 | 9 |
| The same, thinned to 15x | 222 | 0 | 20 | 27 | 17 |
| Ordinary mapping, no names | 212 | 22 | 0 | 35 | 65 |

- As a mean over people 95.6% were found on the right gene. Resampling people gives an interval of 91% to 100%, which is rough with seven of them. The 269 changes are 114 different ones.
- **Naming the molecules is what prevents wrong genes.** The ordinary mapping puts 22 changes on the wrong gene and reports 65 that are not there, from the same molecules.
- No change on the wrong gene in 269 would mean at most 1.4% if the changes were independent. They are not, so the true limit is higher. None of the 224 molecules named in people who lack SMN2 was named SMN2.
- **30x is nearly enough, 15x is not.**
- **What was not tested.** The mask covers 78% of the bases of both genes in these seven people. Of their 475 small differences from GRCh38, 203 lie in repeats, mostly runs of one base, and are not counted. Only 20 of the 269 are insertions or deletions.

### What was repaired

1. **The caller assumes two copies.** All 15 changes that were missed or had no gene lie in two people with three or more copies of SMN1. The named molecules show them, on 21% to 46% of the reads there. longcallD looks for two sequences and leaves out what belongs to a third. Changed bases are therefore also counted directly.
2. **Errors of one strand.** Two false deletions of one base came almost only from molecules read in one direction. The base-caller makes such errors, and the new strand test drops one of the two.
3. **A fault in the comparison, not in the calls.** The other two "false" calls came from molecules without a name and were SMN2's own sequence, five bases that SMN1 lacks. `compare` now recognises this for insertions too.

With the repair the same molecules give 269 of 269 on the right gene and one false call. **This is not an error rate**, because the repair was made for these people.

## Twelve people the repair has not seen

The repaired steps are frozen with this page and then read once in new people. The [plan](FRONTIER_SMN_LONG_READS_ALONE.md#what-stops-it) names the thresholds and test people of the old pilot for this. Too few of them have new R10.4.1 runs, so I propose the people of the old pilot's graph panel instead. This study uses no panel, their SMN has not been read with long reads, and 12 of them meet the other points of the rule above. All 12 have a complete mask. The test people's reference stays sealed.

Written before their reads are opened:

- **Pass:** at least 60 judged claims, at most 5% of them wrong (wrong gene or false call), at least 80% of the checkable changes on the right gene as a mean over people, and an answer for everyone. These are B06's limits, with the stricter of the two for wrong claims. A judged claim is a change found on the right or the wrong gene, or a false call.
- **Open, not passed:** fewer than 8 of the 12 have a usable run, or there are fewer than 60 judged claims. Otherwise two or three people with many changes could decide the result.
- The shares are given with 95% intervals that resample people. The limits apply to the shares themselves.
- The repair is about people with three or more copies of one gene. The result says how many of the 12 have them if it is five or more, and otherwise only "too few to say".
- A run that does not fit the person's genotypes is left out. A person without a usable run is not replaced.
- The readings at 30x, at 15x and with ordinary mapping are repeated and only described.
- If the steps pass, they stay as they are for the candidates. If they fail, or the result is open, no candidate is read, and these 12 become development people. `smn_long_reads.py compare` works out the result.

### Result: pass

The reads were opened once, on 24 and 25 December ([data](../results/gene_benchmark/smn_long_reads_check.json)). Every person was read without a failure.

| | Limit | **Rule as written: nine people** | All twelve |
|---|---|---|---|
| Usable people | at least 8 | **9** | 12 |
| Judged claims | at least 60 | **314** | 433 |
| Wrong claims | at most 5% | **0.3%** (0 to 1.0%) | 0.2% (0 to 0.8%) |
| Found on the right gene, mean over people | at least 80% | **99.1%** (98.0 to 100%) | 99.4% (98.5 to 100%) |
| An answer for everyone | yes | **yes** | yes |

**Three of the twelve people are left out by the rule on genotypes.** In 4 of the 30 runs somebody else's published genotypes fit slightly better than the person's own, by 0.024 at most. The machine had already pooled each person's runs, so I could not take single runs out again. I left these three people out whole, after the calls had been made.

The nine people are the result. Five of them have three or more copies of one gene. These are the people the repair was made for.

| Reading | Right gene | Wrong gene | Gene unknown | Missed | False calls |
|---|---|---|---|---|---|
| **Molecules named first** | **313 of 316** | **0** | 1 | 2 | 1 |
| The same, thinned to 30x | 313 | 0 | 1 | 2 | 9 |
| The same, thinned to 15x | 265 | 0 | 21 | 30 | 10 |
| Ordinary mapping, no names | 238 | 23 | 0 | 55 | 29 |

- **The remaining errors are all deletions of one or two bases**, in the named reading. Every changed base was found on the right gene.
- **30x finds as much, but with more false calls** (9 instead of 1). 15x loses one change in six.
- None of the 318 molecules named in people who lack one gene was named for it.
- The 316 changes are 122 different ones, and one of the nine people has none that can be checked. Only 25 of the 316 are insertions or deletions. Of the 614 small differences from GRCh38 in these assemblies, 264 lie in repeats and are not counted.
- These people were chosen for the old pilot's panel, so they are not a random sample. The method and the reference name a gene by the same 10 kb ([what that means](FRONTIER_SMN_LONG_READS_ALONE.md#what-is-counted)).

## The main run

Written on 25 December, before any read of these people is opened.

**Who.** 32 people: both haplotypes anchored at SMN with 20 kb, new R10.4.1 runs that did not build their Release 2 assembly, and never used in this project. The count was 33 until the lists were built. One of the 33 occurs in an earlier test of this project on another chromosome and is left out. The keyed checksum of the list of people and files is `9eaec2d05a1b550b37cf61d6468f5b454fa16e6502a439a5cd7a92da29d84101`.

**How.** The steps, programs and settings are those of the check. A person whose run fails is read once more. Everyone is compared once, after the last person has been read, and the settings don't change afterwards. What is reported is written on [B06's page](FRONTIER_SMN_LONG_READS_ALONE.md#what-is-counted).

### Each run has to belong to its person

**This changes a written rule, on 25 December 2026, after the twelve people were seen and before any read of the 32 was opened.** The first rule asked that nobody else fits a run better. It is too strict here. The comparison uses 277 places beside SMN, where people share long stretches, so a stranger can be as near as the person, and a few wrong bases then decide. The main run uses this rule instead:

- A run is used if at least 50 places can be compared and nobody's published genotypes are closer than the person's own by more than 0.03. The distance is the mean difference between the share of the second base in the reads and in the genotype.
- **Runs that fail are taken out before anything is called.**
- **The result says how many runs and how many people were taken out.** A person without a usable run has no reads that are known to be theirs, so the main numbers leave this person out. Beside them stands the share found if all changes of such people count as "cannot tell". A person whose reading fails twice stays in, and all their changes count as "cannot tell".

Of 20,000 random pairs of the 3,202 people, 0.8% are within 0.03 of each other, so the rule still catches about 99 of 100 mix-ups between strangers. Of the 54 development runs it keeps 53. The other one had only 35 places. All 30 runs of the twelve people stay in, so the last column of the [result](#result-pass) is also the check under the new rule. It passes with the old rule and with the new one.

### How the totals are computed

`smn_long_reads_result.py` prints every number that will be published. It was written on 26 December 2026, while the last people were still being read and before any call of the 32 was compared with an assembly. Tried on the twelve people of the check, it gives the numbers above again. Some things had not been fixed before:

- **Copies of each gene.** The depth over both genes, against the 200 kb beside them, gives the total. The named molecules split it between SMN1 and SMN2, and the result is rounded. It is compared with the assembly for each gene.
- **Copies that carry a change.** The share of molecules with the change, times the copies of the gene, rounded and at least one. It is counted only for changes found on the right gene whose number of copies is known.
- **A run of one base** is four or more equal bases in a row. Longer runs, which the reference's repeat list contains, are already outside the comparison. An insertion or deletion belongs to a run if it only makes it longer or shorter.
- **People with everything right** need at least one change that can be checked, all of them on the right gene, and no false call.
- **People without an answer** can't have a false call. The false calls per person and per 10 kb, and the upper limit for an error that is seen in nobody, therefore count only people with an answer.
- **A change that the person carries on the other gene** counts as "wrong gene", and not as a false call as well.
- **Changes the reference does not settle**, most of them in repeats, count neither for nor against the method. Beside the result stands how many there are of each kind.

**What the result can't contain, written before it was opened (26 December 2026).** The method and the reference use the same naming rule, so the error rate doesn't contain copies where that rule names the wrong gene. In other people already used, the exon 7 base points to the other gene in [8 of 180 copies](FRONTIER_GENE_REFERENCE.md#why-the-rule-changed-on-23-december-2026) (4%), and the 40 kb beyond the 10 kb do so in [5 of 69](FRONTIER_GENE_PAIRS.md#result-of-the-count) (7%). The two genes exchange sequence, so neither sign is always right, and neither number is an error rate of the method.

## Result in 32 new people

All 32 people were read without a failure and compared once, on 26 December 2026 ([data](../results/gene_benchmark/smn_long_reads_main.json)). Just before, the same program gave the numbers of the twelve people of the check again.

**Who was left out.** One of 33 confirmed people, before any read was opened, because this person occurs in an earlier test of the project. Of the 76 runs 3 were left out, because somebody else's genotypes fit them better by more than the margin or too few places could be compared. Every person still had a usable run, and every person has an answer.

| Reading | Right gene, mean over people | Right gene | Wrong gene | Gene unknown | Missed | False calls |
|---|---|---|---|---|---|---|
| **Molecules named first** | **99.8%** (99.5 to 100%) | **1,230 of 1,233** | **0** | 0 | 3 | 9 |
| The same, thinned to 30x | 99.3% (98.3 to 99.9%) | 1,224 | 0 | 3 | 6 | 35 |
| The same, thinned to 15x | 93.2% (87.7 to 97.4%) | 1,137 | 0 | 27 | 69 | 37 |
| Ordinary mapping, no names | 88.5% (82.3 to 94.0%) | 1,052 | 70 | 2 | 109 | 136 |

- **All 1,131 changed bases were found on the right gene.** The three missed changes are insertions or deletions outside runs of one base, where 38 of 41 were found. All three lie in a gene that the person has three or more times. In runs of one base all 61 were found.
- **Nine false calls**, 2 changed bases and 7 insertions or deletions. That is 0.28 per person, or 0.06 per 10 kb that could be judged.
- **24 of the 32 people have every change right and no false call.** With ordinary mapping it is 13.
- **At 30x almost as many changes are found, but with four times as many false calls.** At 15x about one change in 13 is lost. The full reading has a median depth of 59x.
- The 1,233 changes are 221 different ones, so they are not 1,233 independent tests. The assemblies hold 931 more differences from GRCh38 in places that are not judged, such as repeats, and 41 that the method also found but the reference could not confirm. None of these count for or against the method. Neither do 409 other calls, because they lie where the reference can't show that the change is absent.
- None of the 150 molecules named in people who lack one gene was named for it.
- **The method's own tables hold 1,617 more rows with the gene "unknown", about 50 per person.** They come from molecules without a name. A row is dropped if a named call shows the same change, or if it only shows a base where the two genes differ. This leaves 102. They make up three of the nine false calls, and the rest can't be judged. No checkable change was found only in such rows, so "gene unknown" is 0 in the first line of the table. The rule has been in the program since 24 December. The version of that day keeps the same calls here.

**Counting copies works less well.** The number of SMN1 or SMN2 copies agrees with the assembly in 56 of 64 cases. The other eight are off by one copy, most of them one too many. The method takes the number from the depth of the reads, and that is uneven. The independent count from short reads can't tell the genes apart, but it agrees with the assembly's total of both genes in all 32 people. That was no condition for being among the 32: they were chosen before their short reads were counted, and nobody was closed for a wrong total. The correction of the short-read count was fitted on the same people. In all eight cases the method's total of both genes differs from the short-read count too, so the method is the likelier one to be wrong. The number of copies that carry a change is right for 1,094 of 1,176 changes (93%). A laboratory that needs the copy number should not take it from this step.

### A second count

B06 wrote a second program that uses none of the repository's code and compares changes letter for letter. I ran it once on the same files, after the result was known. It counts the changed bases the same: 1,131 of 1,131 on the right gene. Of the insertions and deletions it also finds 99 of 102, and the mean over people is again 99.8%.

It counts 7 false calls instead of 9. I looked at each difference:

- Three of the nine are calls that the method gives to neither gene, although neither gene has the change. The second program looks only at calls with a gene.
- One of its seven is an insertion or deletion in a repeated stretch that can also be written at places outside the judged area. The first program doesn't judge such calls.

The numbers above stay as they are.

### What the result does not show

- **Whether the naming rule is right.** The method and the reference use the same naming rule, so this error rate does not contain copies where the rule names the wrong gene. In other people the exon 7 base points to the other gene in 8 of 180 copies (4%, 95% interval 2 to 9%), and the next 40 kb do so in 5 of 69 (7%, 2 to 16%). Neither is an error rate of the method ([why](#how-the-totals-are-computed)).
- **Rare errors.** If an error is seen in none of 32 people, up to 11% of people could still have it.
- **Patients.** These people are not patients, and the study doesn't test the detection of spinal muscular atrophy. It says nothing about HiFi reads, older nanopore reads or other callers.
- **An advantage over other methods.** Ordinary mapping is described beside the method and not tested against it. Programs made for SMN were not run.

## Cost

| Setting of step 1 | Minutes per 100 GB | Cost per 100 GB | 32 people, 4.5 TB |
|---|---|---|---|
| `map-ont` | 82 | $0.49 | 62 hours, $22 |
| `lr:hq` | 21 | $0.13 | **16 hours, $6** |

This is one machine with 8 processors in Oregon, where the files are, at about $0.36 an hour ([data](../results/gene_benchmark/smn_long_reads_cost.json)). Both settings kept exactly the same molecules, gave them the same names and led to the same calls, so `lr:hq` is used from now on. The later steps take seconds, and no program needed more than 1.3 GB of memory. Starting the machine adds a few minutes. With 4 processors 100 GB took 41 minutes, at half the price per hour, so the cost is the same. The twelve people confirmed the first figure: 21 minutes per 100 GB with 8 processors.

On invented reads `lr:hq` had also kept the same molecules at 1% and 3% errors, and lost 13 of 383 at 5%. Sizes and times of single people stay private, because file sizes are public and would give away who it is.
