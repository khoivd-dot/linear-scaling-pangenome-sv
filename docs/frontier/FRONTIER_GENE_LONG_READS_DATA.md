# Gene benchmark: which long reads can test the SMN question (B01, B02)

Status: **draft of 24 December 2026.** It rests on public file listings, file headers, ID lists and published read statistics. No read was opened, and no variant or copy number of a candidate was looked at. The counts are in [`long_read_sets.json`](../results/gene_benchmark/long_read_sets.json).

**Independent long reads exist for 33 of the 55 SMN candidates, and for 39 or 45 if older sets of lower quality are added.** The reads for the 33 come from HPRC itself. Release 2 was assembled in 2024 with nanopore reads of the older R9.4.1 type for 159 people. HPRC later sequenced 157 of them again with the newer R10.4.1 type, and these runs are public but went into no Release 2 assembly.

This replaces the first count of the same day (at most 24 people), which looked only at the 1000 Genomes sets.

## What built the Release 2 assemblies

The [preprint](https://doi.org/10.64898/2026.07.21.739710) (found through PubMed) describes hifiasm 0.19.7 or 0.19.9 with PacBio HiFi and nanopore ultra-long reads, phased with the parents' Illumina reads (126 people) or Hi-C (104). DeepPolisher then used the HiFi reads, with help from the ultra-long reads. The [assembly workflow](https://github.com/human-pangenomics/hpp_production_workflows/blob/master/assembly/wdl/tasks/hifiasm_cutadapt_multistep.wdl) gives hifiasm only nanopore reads of at least 50 kb, unless another limit is set.

Three groups of HPRC reads follow from this:

| HPRC reads | Independent of the assembly? |
|---|---|
| HiFi and nanopore runs in the [Release 2 read index](https://github.com/human-pangenomics/hprc_intermediate_assembly/blob/main/data_tables/sequencing_data/data_ont_release2_v1.0.index.csv), which HPRC calls the assembly sequencing data | No. The nanopore reads under 50 kb are from the same libraries and are treated the same |
| R10.4.1 runs of people whose Release 2 reads were R9.4.1 | Yes. None of these runs is in the index, and Table S6 of the preprint lists only R9.4.1 depth for all 157 |
| Fiber-seq, HiFi or nanopore, made to study open chromatin | Yes, a separate library. The preprint names it as an assembly input nowhere |

Dates alone would not have settled the second group. For 34 of the 157 the first new run is from the same month as the assembly or slightly earlier (August to December 2024). The index and Table S6 decide. The files also fit: they were base-called with Dorado 0.9.0 or later, and the preprint used 0.6.0 for its R10.4.1 reads.

## The sets

Depth and length are the median, with the lowest and highest person in brackets. N50 is the length above which half of the bases lie.

| Set | Technology | Depth | Read N50 | DNA | Files |
|---|---|---|---|---|---|
| HPRC, new R10.4.1 runs (157 people) | Nanopore ultra-long, Dorado 0.9 to 1.1 "sup" | 58x (35 to 97) | 105 kb per run (43 to 160) | High molecular weight, from cell lines | Unaligned BAM, no region can be fetched |
| HPRC Fiber-seq, nanopore (52) | R10.4.1, Dorado up to 1.1.1 | about 107 Gb, 23 people | 64 kb | Treated nuclei from cell lines | Unaligned BAM. For 23 people also CRAM on GRCh38 with index |
| HPRC Fiber-seq, HiFi (58) | PacBio HiFi | about 108 Gb, 20 people | 23 kb | Treated nuclei from cell lines | The same, CRAM for 22 people |
| 1000 Genomes ONT consortium (500) | R9.4.1 (253) or R10.4.1 (247) | 37x (23 to 100) | 37 kb (8 to 73) | High molecular weight, from cell lines | BAM on GRCh38 and CHM13 with index |
| 1000 Genomes ONT Vienna (1,019) | R9.4.1, Guppy 6.2.1 "sup" | 17x (1 to 141) | 21 kb (6 to 54) | Purified DNA from Coriell, fragments under 25 kb reduced | CRAM on GRCh38 and CHM13 with index |
| 1000 Genomes PacBio (140) | HiFi | not looked up | not looked up | not looked up | Raw and aligned BAM |
| HGSVC3 (65) | HiFi, and R9.4.1 ultra-long | 41x and 55x | 18 kb and 136 kb | Cell lines | European Nucleotide Archive, which this environment cannot reach |

Sources: HPRC's run statistics (complete for 144 of the 157), the preprint for Fiber-seq, the consortium's Cramino files, supplementary table 1 of the [Vienna paper](https://doi.org/10.1038/s41586-025-09290-7) and table 2 of the [HGSVC3 paper](https://doi.org/10.1038/s41586-025-09140-6). The consortium's first 100 people had 37x and an N50 of 54 kb in [its paper](https://doi.org/10.1101/gr.279273.124); the 400 added since are shorter. The papers were found through PubMed.

### Length and quality for the arms

| | HPRC R10.4.1, SMN candidates | Consortium, SMN candidates | Vienna, SMN candidates |
|---|---|---|---|
| People | 33 with full statistics | 8 | 16 |
| Depth | 59x (38 to 84) | 39x (29 to 70) | 18x (5 to 32) |
| Read N50 | 107 kb per run | 29 kb (12 to 52) | 20 kb (8 to 35) |
| Depth in reads of 50 kb or more | 46x (31 to 68) | not published | not published |
| Depth in reads of 100 kb or more | 30x (22 to 46) | not published | not published |
| Bases in reads of 30, 60 and 100 kb or more | 92%, 77% and 55% * | not published | not published |

\* From HPRC's corrected reads of the same people, read off a table with steps of 10%. In the raw reads 53% of the bases are in reads of 100 kb or more.

- **Errors.** In the consortium's files the mean identity to GRCh38 is 97.5% for R10.4.1 and 96.4% for R9.4.1 (medians over people). HPRC gives no identity. In its new runs 84% of the depth is in reads of mean quality 20 or more.
- **Reads that fit both genes.** None of the aligned files' recorded commands removes reads with mapping quality 0. This was read from one file header per set. The consortium aligned to a masked GRCh38, so B07 should look up what the mask covers near SMN and CYP2D6.
- **Vienna has no base qualities.** The reads were converted to FASTA before alignment. A caller that needs qualities cannot use them.
- **Corrected reads should not go into an arm.** HPRC also publishes these R10.4.1 reads after hifiasm's own correction. Correction compares similar reads with each other, and SMN1 and SMN2 are similar enough that a rare change on one could be overwritten by the other. Use the raw reads.

### Size

The new HPRC runs have to be read whole: 137 GB per person (87 to 196), about 4.5 TB for the 33. The files are public on Amazon and only the reads that touch the two regions have to be kept. The other aligned sets allow single regions.

### Terms of use

| Set | Terms found |
|---|---|
| HPRC | [CC0](https://github.com/awslabs/open-data-registry/blob/main/datasets/hpgp-data.yaml) in Amazon's registry. HPRC also has a data use protocol on humanpangenome.org, which this environment cannot open. The new runs belong to Release 3, whose paper is not out. **Someone has to read that page before a result is published** |
| Vienna | [No restrictions](https://github.com/awslabs/open-data-registry/blob/main/datasets/1kg-ont-vienna.yaml), cite the paper. The wait for the first main paper ended with its publication in 2025 |
| Consortium | "Publicly available" in its paper. No licence text was found |

## How many people

SMN candidates are people with both haplotypes anchored at 100, 20 and 5 kb. Of the 78 development people, HG002 is left out here because it is a control. Of the other 77, 38 are anchored at SMN, and 18 of these are outside the pilot panel.

| Set | Candidates (of 144) | SMN candidates (of 52 / 55 / 59) | Development people (of 77) | At SMN (of 38) | Outside the panel (of 18) |
|---|---|---|---|---|---|
| HPRC, new R10.4.1 runs | 98 | 31 / 33 / 36 | 54 | 25 | 12 |
| Consortium | 8 | 7 / 8 / 8 | 4 | 1 | 1 |
| Vienna | 28 | 13 / 14 / 16 | 14 | 7 | 4 |
| Fiber-seq, nanopore | 30 | 11 / 11 / 11 | 20 | 8 | 2 |
| Fiber-seq, HiFi | 32 | 8 / 9 / 10 | 15 | 10 | 6 |
| PacBio HiFi, 1000 Genomes | 2 | 2 / 2 / 2 | 0 | 0 | 0 |
| **New runs or consortium** | 104 | **36 / 39 / 42** | not counted | 26 | 13 |
| **New runs, consortium, Vienna or Fiber-seq nanopore** | 118 | **42 / 45 / 49** | 66 | 29 | 15 |

For 12 more people Release 2 already used R10.4.1 reads and HPRC added runs in 2026 (4 of the 55 SMN candidates). Only the added runs are independent there, and their depth has to be checked before anyone is counted. HGSVC3 covers 2 candidates. For one of them its PacBio runs are the ones that HPRC used, so only the nanopore reads are new.

**Proposal.** The main analysis uses only the new HPRC runs, one technology and one laboratory, with 33 people at the 20 kb rule. The consortium's 6 further people can be added if B07's length limit lets them in. Vienna's reads are too short and too thin for the main result.

**A way to more people.** HGSVC3 assembled 65 people from its own HiFi and R9.4.1 reads, and HPRC sequenced 47 of them with R10.4.1 in 2025. 46 of the 47 are not in Release 2. They would need the relatives and identity screen (B01) and the anchoring check first. The paper reports both SMN haplotypes resolved in 31 of the 65, so the gain is at most 31 people. Their SMN copy numbers have been published and compared with two callers, which would have to be stated.

## Is the assembly still a fair reference?

**Yes, if the arms read only runs outside the Release 2 index.** The assembly and the arms then share no molecule. For the 33 people the nanopore chemistry differs too. An error in one molecule can no longer appear on both sides and count as a correct call.

Four links between the two remain:

1. **Both use nanopore reads.** HiFi reads give most of the assembly's bases, but where HiFi has a gap the sequence comes from nanopore reads alone. Nanopore errors in runs of one base could then be on both sides.
2. **The DNA is from the same cell line, not from the same batch of cells.** A change that arose in culture may be in one and not in the other. It would look like an error of the arm.
3. **HPRC runs both.** A swapped sample would affect everything at once.
4. **Release 3 assemblies use the new runs.** They can never be the reference, a second witness or a tie-breaker in this study, and neither can panel sequences taken from them.

### What changes in the evidence rules

- The class `independent_phased` stays for a candidate's Release 2 assembly. The assembly, its HiFi reads and its R9.4.1 reads are one evidence group. The runs an arm reads are `shared_molecules` and may not help to grade, to choose sites or to settle a vote.
- Each person gets a written list of the runs the arms may read. A run in the Release 2 index stops the grading of that person. The list is made and its checksum recorded before a read is opened.
- An insertion or deletion inside a run of one base counts only if HiFi reads cover it. Otherwise the position is masked. The count of 23 December found HiFi and nanopore support over 90% of the gene in 28 to 32 of the 52 to 59 people, so this mask will cost positions and has to be counted before the study size is fixed.
- Before scoring, each new run is compared with the person's 1000 Genomes genotypes at sites away from SMN and CYP2D6. A run that does not match is left out.
- The [independent copy total](FRONTIER_GENE_REFERENCE.md#an-independent-copy-total) is still needed. Low-coverage genomes and Omni-C are independent of the new runs as well.

### What changes for the two reviewers

- A packet shows the assembly with HiFi and R9.4.1 reads and says that they are one evidence group. Reads from the arms' runs are never in a packet, also not when the arms and the reference disagree.
- 14 of the 33 people have a second independent set besides the new runs (consortium, Vienna or Fiber-seq HiFi). If no arm reads it, it can go into the packet as a real second witness. This is worth most for changes that HiFi alone supports.
- The instructions get one question more: is the position covered by HiFi, or by nanopore reads alone? With nanopore alone, an insertion or deletion in a run of one base is "cannot tell".
- Both agents practised on HG002 HiFi and nanopore tables of the same form, so no new practice is needed for the reads. The added question needs a few practice cases.

## Still open

- The shortest molecule that places a change (B07). It decides who can take part.
- Whether power is enough with 33 to 45 people (B06). [Its table](FRONTIER_GENE_LONG_READS_SCORING.md#what-a-study-could-show) says a gain of 5 points needs 27 or 33 people, depending on whether changes that only match the other gene count.
- How many positions the HiFi rule masks.
- HPRC's data use protocol for reads whose paper is not out.
- The new runs of 13 of the 157 people have no complete statistics, and the run list still needs a check for duplicates of one run with two base-callings.
