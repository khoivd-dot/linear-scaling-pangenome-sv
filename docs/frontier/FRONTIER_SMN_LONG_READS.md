# SMN with long reads alone (B02)

Status: **draft of 24 December 2026, written before any read was opened.** Khoa chose this direction on 24 December, next to the study of [duplicated regions with short reads](FRONTIER_DUPLICATED_REGIONS.md). First comes one development person, to test the steps and measure the cost. No candidate's reads may be opened before Khoa has seen that cost and the rules are fixed.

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
3. **Call.** longcallD runs three times with its nanopore settings: on the molecules named SMN1, on those named SMN2, and on those without a name. A change that only the last group shows is "gene unknown".
4. **Report.** One row per change inside a gene, with its gene, the number of molecules that show it and the number that cover it. Insertions and deletions are written the way the reference writes them.

Step 1 differs from B07's plan, which mapped to all of GRCh38. Mapping to the four pieces needs far less memory and time. Molecules from elsewhere in the genome are kept out by the 5 kb and 95% limits. The depth beside SMN shows whether too many or too few came through.

Uncorrected reads only, [for the reasons B07 gives](FRONTIER_GENE_LONG_READS_ARMS.md#uncorrected-reads-only).

Two limits are known already. longcallD expects two copies of a sequence, and a person can have three or four of one gene; a change on one of four copies is then near its lower limit of 20% of the molecules. And a molecule that ends inside the gene has no name, so depth with a name is lower at the start of the gene than at its end.

### Checks

- **Invented reads.** On 30x of invented molecules with 1% errors from GRCh38's SMN block, with 48 planted changes on four gene copies, the steps found all 48 on the right gene and nothing else inside the genes.
- **Right person.** At common single-base sites beside SMN the bases of each run are compared with the published genotypes of all 3,202 people of the 1000 Genomes high-coverage set. The person's own genotypes have to be the closest, or as close as those of people who are the same there. Otherwise the run is left out.
- **Against the person's assembly.** This tests the program, on a person whose reference is known to us. The settings may change afterwards. They are then fixed, and this person is never counted in a result.

## Cost

**The first run is slower than planned, and mapping is what takes the time.** After four minutes the machine was reading about 27 million bases per second with all processors busy. One person then takes about 2.5 hours, and 33 people more than three days on the one machine our quota allows. On invented reads minimap2's setting for accurate nanopore reads (`lr:hq`) needed a ninth of the processor time of the older `map-ont`. It kept the same SMN molecules at 1% and 3% errors and lost 13 of 383 at 5%. The same person is therefore read a second time with `lr:hq`. If both runs keep the same molecules, the faster setting is used from then on.

One machine with 8 processors in Oregon, where the files are, costs about $0.36 an hour. I expect 1 to 2 hours for one person and stop it after 4. Time, processor time and memory are recorded per step. Sizes and times of the person stay private, because file sizes are public and would give away who it is. What gets published is the cost per 100 GB, and from that the cost of the 33 candidates with 4.5 TB.
