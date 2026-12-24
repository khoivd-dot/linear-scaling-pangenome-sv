# Gene benchmark: reference rules for SMN1/SMN2 and CYP2D6 (B02)

Draft 0.1, 2026-12-23. These rules were written before any evaluation label was opened. No donor has been graded, and most thresholds in the table near the end are blank. The rules become binding when B00 registers them.

The code is [`reference.py`](../../pipeline/benchmark/frontier/gene_benchmark/reference.py), tested on invented records in [`test_gene_reference.py`](../../tests/test_gene_reference.py). [`anchors.py`](../../pipeline/benchmark/frontier/gene_benchmark/anchors.py) counts how many assemblies could meet the anchoring rule. Coordinates are GRCh38, 0-based and half-open.

## What counts as independent evidence

Each piece of evidence is checked against five facts: whether it is synthetic, whether the donor or a relative is in the graph panel, whether it reuses the reads given to the tested methods, whether it reuses a tested method, and whether it measures sequence or only copy number. An unchecked fact stops the grading.

| Class in the schema | Example | May support |
|---|---|---|
| `independent_phased` | Long-read assembly or spanning molecules of a held-out donor | Sequence, copy and phase, to the level the evidence resolves |
| `independent_dosage` | MLPA | Copy counts or dosage of the regions the assay measures |
| `source_assembly` | Assembly of a panel donor or of a panel donor's relative | Debugging and source fidelity only |
| `shared_molecules` | Another caller on the same reads, or a callset made with a tested method | Discrepancy detection only |
| `synthetic` | Engineered reads | Software tests only |

A held-out donor's long-read assembly shares no molecules with that donor's Illumina reads, so it can be independent. Its own HiFi and ONT reads cannot then confirm it as a second witness: the assembly and its reads form one evidence group.

Arm C aligns assemblies directly. If the reference variants come from the same aligner with the same settings, an alignment error could appear on both sides and be scored as agreement. The reference should therefore be built by a different aligner, as an end-to-end alignment of each named gene copy to its GRCh38 gene span.

## Which gene a copy belongs to

### SMN

In GRCh38, SMN2 (chr5:70,049,668-70,077,595) and SMN1 (chr5:70,925,086-70,953,015) lie inside one duplicated block, chr5:69,533,889-71,009,585, in the GIAB v3.6 segmental duplication file.

| Gene | Distance to the left edge of the block | Distance to the right edge |
|---|---|---|
| SMN2 | 515,779 bp | 931,990 bp |
| SMN1 | 1,391,197 bp | 56,570 bp |

The sequence beyond the right edge is 5,639 bp long, and then another duplicated block begins. A single long read will therefore rarely reach sequence that settles which copy it came from. SMN copies are named from an assembled contig that crosses the whole block, reaches non-duplicated sequence on both sides and has no flagged error in between.

1. A copy is named by the sequence that follows its 3' end. It gets the gene whose GRCh38 sequence fits the next 10 kb with at least 10 fewer differences. GRCh38's two copies differ there at 39 places.
2. A copy with fewer than 10 differences between the two fits stays unnamed, and so does every copy on a contig that is not anchored.
3. Three things are recorded and never decide: the copy's place on the chromosome (GRCh38 has SMN2 towards the centromere and SMN1 towards the telomere), its strand, and its exon 7 base (c.840). A named copy whose place or exon 7 base points to the other gene keeps its name and gets a flag. Flagged copies are reported as their own stratum.

#### Why the rule changed on 23 December 2026

The first draft named two forward copies by their order and asked every other copy to match one gene on both flanks. A first run on people the project had already used left 51 of 91 copies unnamed. A second look at 184 copies on 103 anchored haplotypes from the same people showed why. No candidate donor was read, and the new rule was written before the variants were counted again.

- The upstream flank says nothing about the gene. In its 10 kb, 92 of the 113 copies with an SMN1 downstream flank resemble GRCh38's SMN2 and only 8 resemble its SMN1. GRCh38's own SMN1 carries an uncommon upstream sequence.
- Order does not settle it. On the 80 two-copy haplotypes with a known direction, 24 copies nearer the centromere have an SMN1 downstream flank and 11 nearer the telomere have an SMN2 one, so chromosomes with two SMN1 or two SMN2 copies, or the reverse order, are common. Most copies nearer the centromere are also inverted, which GRCh38 does not show.
- The downstream flank separates the copies into two groups. It decides 183 of 184 copies, and its answer agrees with the exon 7 base in 172 of the 180 copies where both can be read.

Zwartkruis et al. (2025) reached the same result with another method, on public HPRC reads that may include some of the same people. They report 27 single-base differences downstream of the genes that separate SMN1 from SMN2 and place the gene's typical surroundings there.

The rule has a known weakness. Gene conversion can replace the exon 7 base, the downstream flank or both. In the same study, 6 of 51 SMN1 haplotypes in healthy controls had some SMN2 sequence downstream. In people with SMA, 15 of 39 SMN2 haplotypes without a hybrid gene had a full or partial SMN1 downstream sequence, and this rule could name such a copy SMN1. In a person with no SMN1 by marker, the reviewers must therefore look at every flagged copy. When conversion has replaced the gene and its downstream flank together, no sequence rule can tell what the copy used to be.

This has a consequence for `smn.gene_cn`. MLPA and the specialist callers count SMN1 by its marker bases, while the rule above counts it by its surroundings. The two can differ in a person with a converted copy, so each reference count must say which definition it uses (`counted_by_marker` or `counted_by_location`, in the `uncertainty` field), and a count under one definition must not be scored against a call under the other.

### CYP2D6

CYP2D6 (chr22:42,126,498-42,130,810) sits in a duplicated block with 3,307 bp to its left and 1,383 bp to its right. CYP2D7 (chr22:42,139,575-42,144,483) has 4,232 bp and 1,390 bp, and 3,150 bp of non-duplicated sequence separates the two blocks. A long molecule can cross a whole copy and reach that sequence, so here either a molecule or a contig may name a copy.

A copy is named from the gene of origin of its two ends, 5' first. Different ends give a hybrid, `CYP2D6::CYP2D7` or `CYP2D7::CYP2D6`. A copy that is not spanned, or has an undecided end, stays unnamed.

An end is the last 500 bases of the gene and the 500 bases beside it. It belongs to the gene whose GRCh38 sequence fits it with at least 10 fewer differences. GRCh38's two genes differ at 37 places at the 5' end and 23 at the 3' end.

These limits were set on 23 December 2026 from how the copies look in people the project had already used, before any CYP2D6 variant was counted. On 148 anchored haplotypes with 316 copies, every end is decided. At the 3' end the better gene leads by at least 15 places, at the 5' end by at least 21. 149 copies have both ends from CYP2D6 and 148 both from CYP2D7. The other 19 start as CYP2D6 and end as CYP2D7, and all of them are annotated as CYP2D6. The flanks separate the genes here, unlike the upstream flank of SMN.

A small variant is counted on a copy with both ends from one gene, against that gene. A hybrid is reported as a hybrid and adds no small variants, because its differences follow from its structure. A copy that has only its last exon from CYP2D7 but a CYP2D6 flank can leave the 3' end undecided, and none was seen.

Unnamed copies remain in the results as unresolved. Removing them would make the hardest donors disappear.

## Where a change can be called absent

The scored windows are the GRCh38 gene spans above. Masks have two layers, and neither uses the output of an arm, a specialist or a graph.

The first layer is the same for everyone: tandem repeats and homopolymers from the GIAB v3.6 low-complexity files are left out. Regions that are difficult for short reads stay in and are reported as a stratum. Excluding them would remove the regions this benchmark is about.

The second layer is specific to a donor. A position is callable when all of these hold:

- the contig meets the anchoring rule for its gene;
- HMM-Flagger (HiFi and ONT) and NucFlag do not flag it;
- it lies in the regions Flagger could judge, which HPRC publishes as separate "mappable" files (mapping quality of at least 10 and at least 4 reads);
- the donor's long reads support the assembled base at the depth to be set below;
- every copy of that gene in the donor is callable there;
- the total number of copies agrees with a measurement that the assembly did not contribute to.

An unflagged position outside the mappable regions was never checked, so a missing flag there says nothing. This matters most in long duplicated blocks, where reads often map with low quality. A donor without these files needs an equivalent check or is left out.

One unread copy closes a position for its gene, because the change could lie on that copy. If a copy has no name, or the total is missing or disagrees, the whole locus is closed for that donor. This will cost donors, and how many is not yet known.

A row may say `absent` only inside the mask. Anywhere else the state is unknown, and `check_reference` refuses a row that says otherwise. It also refuses a dosage assay as support for a variant.

## Review by two AI agents

The plan of 18 December asks for two qualified, independent people. On 23 December 2026 Khoa decided that two Opus agents review the evidence instead. Every result that rests on their votes must therefore be labelled "AI-reviewed", and it may not be described as expert or human review. No clinical reading of a result can rest on it.

Each reviewer is a new agent that gets the instructions and the packets, in its own order, and nothing else. It has not seen this project's results or the other reviewer's votes. Two agents of one model can make the same mistake for the same reason, so their agreement is weaker evidence than agreement between two people, and that has to be said wherever the agreement is reported. If they differ and no third reviewer is named, the event stays unresolved.

A packet holds the event and its sequence, the evidence class and group, the reads or contig over the event and over the anchors, the assembly flags, and the copy count with its source and definition. The custodian shuffles the packets and gives each a random number. The method's name, its claimed copy, support rank, confidence, whether other methods agree and the cohort status are all left out.

Each reviewer answers three questions.

| Question | Answers | Rule |
|---|---|---|
| Is the evidence adequate? | yes, no | Answer this first, using the checklist |
| Is the change in this person? | present, absent, cannot tell | `absent` needs every copy to be readable at the position |
| Which gene copy carries it? | a copy key, or none | Only for `present`, and only if the evidence links the change to the anchor |

The adequacy checklist is answered yes, no or not assessable:

1. The evidence is independent of the tested reads, methods and panel.
2. The sequence spans the event without a flagged assembly error.
3. The support reaches the depth set below.
4. The copy was named by the rules above, without relying on the marker base.
5. Nothing suggests a collapsed copy, a mixed or mosaic sample, or a strand error.

A "no" on items 1, 2, 3 or 5 makes the evidence inadequate for any claim. A "no" on item 4 still allows a vote on presence, without a copy. The reviewer explains each "not assessable" in one line and decides whether the evidence is adequate without it.

A vote on inadequate evidence counts as "cannot tell". Two matching votes settle the event. If they differ in presence or copy, a third reviewer sees the same packet without the earlier votes, and any answer given by two of the three stands. When two say `present` and no copy has two votes, the event is present with its copy unsettled. Everything else is unresolved, which is a valid result and stays in the tables. All original votes are kept.

### Practice before real packets

[`review.py`](../../pipeline/benchmark/frontier/gene_benchmark/review.py) holds the instructions, builds the packets and refuses one that names a sample, a method or a cohort. It also makes 12 invented SMN cases with known answers: five plain or misleading ones that can be decided, two where the change is present but its copy cannot be named, and five where the evidence does not allow an answer. A reviewer passes with at least 10 exact answers and no answer that claims more than the evidence shows. The instructions, the cases and this pass rule were committed before either agent answered.

On 23 December 2026 both Opus agents gave 12 exact answers out of 12. This is a low bar. The cases follow the written rules closely, and the tables already count the sites that name a copy. Before any real donor is reviewed, both agents must also pass on packets built from real reads of a control sample such as HG002, including cases where the evidence is messy.

### Practice on real reads

[`control_packets.py`](../../pipeline/benchmark/frontier/gene_benchmark/control_packets.py) makes 12 cases for SMN and 12 for CYP2D6 from public HiFi and ONT reads of HG002, aligned to its own assembly (v1.2). A CYP2D6 packet counts the naming sites at both ends of each copy. Each packet has one technology, up to 15 molecules for each copy, and a column that says whether the molecule's place is certain (mapping quality of at least 20). The reviewers are told to leave out molecules without a certain place.

Half of each set can be decided at least in part: a change on each gene, no change, no change with a stray read, a copy that cannot be named, and a contig that is not anchored (SMN) or a hybrid (CYP2D6). In the other half the right answer is "cannot tell": too few molecules, molecules without a certain place, a change on one strand only, two copies merged into one row, a missing copy, and a flagged assembly error. The reads and bases are real. The damage is made on purpose, except for the stray reads and, at SMN, the uncertain places, which are taken as they occur. If a kind cannot be made, another case with a stray read or no change takes its place.

The answer key is worked out from the finished tables by the written rules. Tables between two answers are not used, for example a copy where between 15% and 30% of the molecules show a second base. The copy total in these packets is the assembly's own, because HG002 has no other here. A packet of a final person needs an independent one.

The key was corrected once, after the first tables were made and before any reviewer saw a packet. The only strand error found in HG002 was three wrong molecules of five, with two different bases, which does not support "the change is seen on one strand". A flagged copy had been treated as decisive although two other copies carried the same change. Strand errors must now show one base, and a case with a good second carrier is not used. Strand errors are made on purpose at both loci, and uncertain places at CYP2D6, because HG002 has no clear example.

The pass rule is the same for each gene pair as before: at least 10 exact answers of 12, and no answer that claims more than the evidence shows. Both reviewers must pass on both sets before a real packet is opened. A reviewer who fails is not asked again with the same cases.

Result of 23 December 2026: both Opus agents passed. Each gave the exact answer in 12 of 12 SMN cases and 12 of 12 CYP2D6 cases, without a claim that went too far ([`reviewer_practice.json`](../results/gene_benchmark/reviewer_practice.json)). The key was committed (`fee21e1`) before they started. Each agent was fresh, had its own order and got a folder with only the instructions and the packets.

A full score says that both can apply the written rules to real tables. It does not measure how they do on evidence near the limits, because tables between two answers were left out. Two agents of one model can also make the same mistake, so their agreement is weaker evidence than that of two independent people. They were told to stay in their folder, but the key was on the same machine and no log of their steps was kept, so this could not be checked. For a real packet, no provisional answer may be on a machine that a reviewer can use.

## Still to be set

These values must be chosen on control samples before the blind run.

| Setting | Value |
|---|---|
| Minimum supporting HiFi and ONT molecules per copy and position | 4 in the practice cases, not set for real donors |
| Minimum aligned length and identity to accept an anchor | not set |
| Differences by which one gene's downstream flank must fit better | 10, provisional, chosen before the first count |
| How much of a gene may be masked before the donor is dropped for that endpoint | not set |
| Practice result required before real packets are opened | invented cases and real control reads (SMN and CYP2D6 apart): 10 of 12 exact and no overclaim |

HG002 (the Q100 assembly) and CHM13 can be the controls. The project has already used HG002, which rules it out of the evaluation and makes it suitable for this. CHM13 is effectively haploid, so it can test naming and masking but not phase.

## How many donors are left

The roster screen and `anchors.py` ran on Google Cloud on 2026-12-23. The counts are in [`eligibility.json`](../results/gene_benchmark/eligibility.json), and the roster part equals the kit's `roster_counts.json`. Of 232 people with HPRC Release 2 assemblies, 223 are in the short-read index and 144 of those are not used by, or related to someone used by, this project.

`anchors.py` gives an upper limit before anyone downloads reads. For each haplotype it takes the gene copies from the CAT annotation and asks whether they lie on one contig that crosses the duplicated block, reaches non-duplicated sequence on both sides, and has no gap, Flagger flag, or NucFlag misjoin or collapse in between. The length of non-duplicated sequence to require is not set, so three were tried.

| People of 144 | SMN, 5 kb | SMN, 20 kb | SMN, 100 kb | CYP2D6, 5 kb | CYP2D6, 20 kb | CYP2D6, 100 kb |
|---|---|---|---|---|---|---|
| Both haplotypes pass | 59 | 55 | 52 | 132 | 131 | 97 |
| and Flagger could judge at least 90% of the gene copies with HiFi or ONT | 52 | 48 | 46 | 115 | 114 | 89 |
| and with both HiFi and ONT | 32 | 30 | 28 | 104 | 104 | 85 |

The 90% line is only for description. It is not a chosen threshold.

SMN haplotypes at 20 kb failed first on a NucFlag mark (66 of 288), copies on several contigs (16), a gap (15), a Flagger flag (6), or too little non-duplicated sequence (2). Another 20 haplotypes, from 10 people, could not be judged because a file was missing at the expected path. Three of those people have a newer assembly version (v1.1.0), which the script does not read. The totals could rise by up to 10 people.

These are not eligible donors. Permission, sample identity, kinship and label review are open for all of them. The annotation can miss a copy, and the copy total has not been checked against an independent measurement.

## An independent copy total

A gene is opened for scoring only when the number of copies in the assembly agrees with a measurement that used other data. In the pilot that measurement comes from the short reads the arms are tested on, so it cannot serve the final people. On 23 December 2026 the ID lists of public sources were compared with the people whose haplotypes are both anchored. Only membership was counted. No copy number, call or variant of a candidate was read.

| Source | SMN, of 52 / 55 / 59 | CYP2D6, of 97 / 131 / 132 |
|---|---|---|
| MLPA workbook (exons 1-6 and 7-8) | 14 / 15 / 16 | does not cover it |
| GeT-RM consensus | 0 | 3 / 5 / 5 |
| 1000 Genomes phase 3 low-coverage genomes | 29 / 30 / 32 | 37 / 56 / 57 |
| HPRC Omni-C reads, at least 20x, assembly phased by the parents | 21 / 23 / 24 | 52 / 66 / 66 |
| One of the last two | 50 / 53 / 56 | 89 / 122 / 123 |
| HPRC optical maps | 8 / 8 / 9 | 13 / 16 / 16 |
| 1000 Genomes ONT from Vienna | 13 / 14 / 16 | 16 / 27 / 27 |

The three numbers are for 100, 20 and 5 kb of non-duplicated sequence beside the genes. Sources: [phase 3 alignment index](https://1000genomes.s3.amazonaws.com/alignment_indices/20130502.low_coverage.alignment.index), [HPRC sequencing tables](https://github.com/human-pangenomics/hprc_intermediate_assembly/tree/main/data_tables/sequencing_data), [MLPA](https://pmc.ncbi.nlm.nih.gov/articles/PMC6655720/), [Vienna ONT](https://1kg-ont-vienna.s3.amazonaws.com/README_1KG_ONT_VIENNA.md).

SMNCopyNumberCaller and Parascopy totals were made from the same 30x reads, so they are not independent. Single optical-map molecules cannot cross the 1.48 Mb block: their N50 was 262 kb in [a study of 154 people](https://pmc.ncbi.nlm.nih.gov/articles/PMC6399254/).

The two large sources share no reads with the arms. They do share the cell lines, so a copy gained or lost in culture would go unnoticed. In people whose assembly was phased with Hi-C, the Omni-C reads did the phasing, so those people have to use the low-coverage genomes. No final candidate has both a parent-phased assembly and a low-coverage genome. Before the test below, no source was found that shows gene copies can be counted from Omni-C depth.

### The test on development people

[`copy_total.py`](../../pipeline/benchmark/frontier/gene_benchmark/copy_total.py) counts 31-base words that both genes of a locus share and that occur nowhere else in GRCh38 or GRCh37. It compares them with control words from 200 random autosomal windows of 1,000 bases with the same share of G and C, within 2 points. The low-coverage genomes are read where those words lie in GRCh37, including the decoy sequence. From Omni-C it takes the first 12.4 billion bases of each mate, about 8x in total.

At SMN, 21 development people have low-coverage genomes and 37 have Omni-C, 13 of them parent-phased. At CYP2D6 the numbers are 34, 72 and 34. All people with a low-coverage genome also have Omni-C.

The phase 3 genomes have a [mean depth of 7.4x](https://pmc.ncbi.nlm.nih.gov/articles/PMC4750478/). If reads fell at random, the standard deviation of one total in a person with four copies would be as follows (`copy_total.py expect`). Uneven amplification and G and C content come on top.

| Reads | SMN | CYP2D6 |
|---|---|---|
| Low coverage, 7.4x, reads of 76 to 100 bases | 0.06 copies | 0.18 to 0.20 copies |
| Omni-C, 8x, reads of 150 bases | 0.08 copies | 0.23 copies |

By chance alone, 97% to 99% of the CYP2D6 totals and nearly all SMN totals would fall within half a copy. Words that also occur elsewhere are dropped later, which raises these errors. The `words` step prints them for the final list.

The rule was committed before any of these totals was measured. It is applied to each source at each locus. The limit is half a copy from the assembly's number, and it does not change afterwards.

| Outcome | Condition |
|---|---|
| Too few | fewer than 20 people, or fewer than 5 whose assembly does not have four copies |
| Passes | at least 90% of totals are within half a copy, at least 80% in people without four copies, and the spread (1.4826 times the median distance from the median) is at most 0.25 copies |
| Fails | fewer than 80% are within half a copy |
| In between | everything else |

For Omni-C to pass, there must also be at least 10 parent-phased people with 80% of their totals within half a copy, and their median distance may differ from that of the others by at most 0.25 copies. The final people who would use Omni-C are all parent-phased.

A source that passes at a locus may give the copy total of the final people there. A source in between may not open a gene by itself. The next step would be more depth or a second source, tested again under this rule and reported beside this result. A source that fails is dropped at that locus. The 90% line sits below what the 30x reads reached (37 of 37 at SMN, 69 of 73 at CYP2D6), because some assemblies may be wrong. The report counts how many people outside the limit were also outside it, on the same side, with the 30x reads.

The correction is one number for each source and locus: the median of raw total divided by assembly copies over the development people. In the test, each person's total is corrected by the median of the other people. The correction and the word list are then fixed, before any candidate is measured.

The two sources would serve different final people, so they are also compared in the development people who have both, 21 at SMN and 34 at CYP2D6. They count as interchangeable at a locus when at least 80% of the pairs lie within half a copy of each other. That line is lower because the errors of both sources add up. None of these people is parent-phased. The comparison of parent-phased with other people inside Omni-C covers that gap in part.

#### Result: usable at SMN, not at CYP2D6

The totals were measured on 23 and 24 December 2026 at commit 85465d0 on Google Cloud ([`copy_total.json`](../results/gene_benchmark/copy_total.json)). All 37 low-coverage genomes and all 152 Omni-C files were read. The two machines that shared the Omni-C files both read one of them and got the same counts. The two SMN rows and the two CYP2D6 rows were also worked out a second time with separate code, which gave the same number of people within the limit.

| | SMN, low coverage | SMN, Omni-C | CYP2D6, low coverage | CYP2D6, Omni-C |
|---|---|---|---|---|
| Within half a copy | 20 of 21 | 35 of 37 | 20 of 34 | 56 of 72 |
| The same, in people without four copies | 9 of 10 | 13 of 13 | 3 of 11 | 15 of 20 |
| The same, parent-phased people | none | 13 of 13 | none | 25 of 34 |
| Spread, in copies | 0.22 | 0.21 | 0.58 | 0.49 |
| Lowest and highest distance | -0.71 to 0.39 | -0.34 to 0.60 | -1.08 to 2.34 | -0.85 to 1.03 |
| Outcome by the rule | **passes** | **passes** | **fails** | **fails** |

**SMN.** Both sources pass, and in the 21 people who have both they agree within half a copy in 19. A final person may therefore use either one: 50, 53 or 56 of the 52, 55 or 59 SMN candidates have one that is allowed for them. The corrections are now fixed at 0.919 for low coverage and 0.9294 for Omni-C, together with the word list (SHA-256 `cfc38890…af30`). No candidate has been measured.

About 1 in 20 totals was off by half a copy or more. A final person whose total disagrees with the assembly is not opened, so this will cost a few people whose assembly is right.

**CYP2D6.** Both sources are dropped. Omni-C missed the 80% line with 78%, and its totals are 0.34 copies higher in parent-phased people than in the others, which alone would have ruled it out. The two sources agree in only 12 of 34 people. Their errors are not related (correlation 0.1), so they come from the reads and not from wrong assemblies. The list has only 357 words at CYP2D6, against 5,233 at SMN. The spread is more than twice what chance alone would give with this list (0.22 copies for low coverage and 0.24 for Omni-C), so more reads of the same kind are unlikely to be enough.

CYP2D6 is left without an independent copy total, except for the 3 to 5 candidates in GeT-RM. Until another source passes this rule, the CYP2D6 genes of the other candidates cannot be opened for scoring. The [long nanopore runs](FRONTIER_GENE_LONG_READS_DATA.md) that did not build the assemblies cover 93 of the 131 CYP2D6 candidates, and one molecule can span the whole locus. They could be tested next, as long as the arms at CYP2D6 stay with short reads.

## How many variants one person has

[`variant_count.py`](../../pipeline/benchmark/frontier/gene_benchmark/variant_count.py) counts this in people the project has already used, because counting it in the candidates would open their labels. It reads every annotated copy of an anchored haplotype, names it by the rules above, and compares it with the GRCh38 sequence of the named gene. The comparison is written for this purpose and shares no code with arm C's aligner.

A variant is usable when it is shorter than 50 bases, lies outside the repeat mask, has no Flagger or NucFlag mark (including NucFlag's HET mark), and lies where Flagger could judge with HiFi or ONT. The count has two known gaps. It does not check read depth, whose threshold is not set, or the copy total against an independent measurement. (The totals were later compared with the people's short reads, see [First run](#first-run).)

Run on 23 December 2026 at commit 2dd49eb, on Google Cloud ([`smn_variant_count.json`](../results/gene_benchmark/smn_variant_count.json)). Of 78 people, 38 had both haplotypes anchored at 20 kb. The table counts distinct usable variants in those 38, once per gene and person.

| Gene | Minimum | Quartiles | Maximum | None | At least 10 | At least 30 | At least 100 |
|---|---|---|---|---|---|---|---|
| SMN1 | 0 | 11, 17.5, 27.5 | 46 | 4 | 33 | 8 | 0 |
| SMN2 | 0 | 12, 13, 19 | 37 | 7 | 30 | 2 | 0 |
| Both | 0 | 24, 36.5, 45.75 | 59 | 3 | 35 | 23 | 0 |
| Both, without bases that only match the other gene | 0 | 20, 28.5, 39.75 | 48 | 3 | 35 | 19 | 0 |

Nobody reached 100. Counting every difference, including those in repeats and unchecked sequence, gives a median of 65 and a maximum of 118, and 2 of the 38 people reach 100. The three people with no usable variant do carry differences, but Flagger could not judge their copies.

Of the 184 copies on 103 anchored haplotypes, 113 were named SMN1, 70 SMN2 and one stayed unnamed. The place on the chromosome pointed to the other gene for 35 copies, and the exon 7 base did for 8. Three SMN2 copies have the same 6,310-base deletion, which removes the exon 7 base.

#### Which short words tell SMN1 from SMN2

[`gene_markers.py`](../../pipeline/benchmark/frontier/gene_benchmark/gene_markers.py) rebuilds the 183 named copies from GRCh38 and their saved differences. It then looks for words of 31, 51 and 71 bases that are in at least 90% of one gene's copies and in none of the other's, which is the test of the graph arms. The counts are in [`smn_gene_markers.json`](../results/gene_benchmark/smn_gene_markers.json).

No word passes for either gene at any length. The best word that no SMN1 copy has is in 60 of 70 SMN2 copies (86%). The best word that no SMN2 copy has is in 19 of 113 SMN1 copies (17%). At a limit of 80%, SMN2 has 9 marking sites with 31 bases, all between 25,399 and 27,120 bases into the gene, and SMN1 has none. Even when up to 20% of the other gene's copies may have the word, no site lies in the first 22 kb of either gene. With words of these lengths, a short read that carries a variant there cannot show which gene it is on.

The names come from the 10 kb after the gene, not from the gene itself. The people overlap with the panel of the graph arms, which use the same naming rule, so this is not an independent sample. A stretch that could not be read counts as GRCh38, which can only make the genes look more different than they are.

### CYP2D6

Run the same day at commit f2dd227 ([`cyp2d6_variant_count.json`](../results/gene_benchmark/cyp2d6_variant_count.json)). 74 of the 78 people had both haplotypes anchored at 20 kb, against 38 for SMN.

| Gene | Minimum | Quartiles | Maximum | None | At least 10 | At least 30 | At least 100 |
|---|---|---|---|---|---|---|---|
| CYP2D6 | 0 | 9, 12, 16.75 | 26 | 8 | 53 | 0 | 0 |
| CYP2D7 | 0 | 25.25, 31.5, 34 | 42 | 4 | 62 | 44 | 0 |
| Both | 0 | 40, 43, 49 | 67 | 4 | 62 | 60 | 0 |
| Both, without bases that only match the other gene | 0 | 24, 26.5, 32 | 43 | 4 | 61 | 22 | 0 |

Most of these variants lie on CYP2D7, which does not make a working enzyme. On CYP2D6 the median is 12, and 7 once bases that only match CYP2D7 are left out. The four people with no usable variant at either gene have copies that Flagger could not judge. Four of the eight without a usable CYP2D6 variant have no difference from GRCh38 there at all.

Every copy was named. 12 people carry a hybrid that starts as CYP2D6 and ends as CYP2D7, 19 copies in all. The same run repeated the SMN count and gave the same numbers.

### Limits of both counts

These people were chosen for this project's panels. They are not a random sample, and the candidates may differ.

## Who takes part in the development pilot

This rule was written on 23 December 2026, before it was applied. [`pilot.py`](../../pipeline/benchmark/frontier/gene_benchmark/pilot.py) carries it out. It uses only people the project has already used, and it does not look at how many variants they have.

1. A person qualifies when both haplotypes are anchored at 20 kb at both loci, so the same people serve SMN and CYP2D6.
2. At each locus a person is routine when there are two copies of each gene, all are named, no SMN copy has the other gene's exon 7 base, and no copy has a change of 50 bases or more. Everyone else is difficult. A person with a copy that Flagger could not fully judge is set aside for this step, because an absent change could not be told there.
3. That gives four groups: routine or difficult for SMN, combined with routine or difficult for CYP2D6. One test person comes from each group, so each locus gets two routine and two difficult people. A second person from each group is kept for setting thresholds.
4. Test and threshold people need public high-coverage short reads from the 1000 Genomes Project. Nobody whose CYP2D6 labels or SMN calls were read during software checks can take these roles.
5. The graph panel is up to 20 other people who qualify under point 1. Those set aside in point 2 may be in it.
6. No two people in the pilot, in any role, belong to the same family. Families come from the 1000 Genomes pedigree, and uncertain relationships count as related.
7. Within each step, people are taken in the order of a keyed digest of their ID, which nobody can predict or adjust without the custodian's key. A group with too few people is reported and not filled from another group.

Applied on 23 December 2026: 38 people qualify under point 1. By SMN and CYP2D6 group, 9 are routine at both, 2 are difficult only at CYP2D6, 14 only at SMN, and 6 at both. Seven were set aside under point 2. All four test places, all four threshold places and the 20 panel places were filled, from 28 families. None of the 28 is a candidate for the final evaluation or a known relative of one.

The pilot has no independent reference. Its answers come from the same assemblies that other people of this kind contribute to the panel, so it can measure cost, failures and thresholds, and it cannot support a claim about accuracy.

## The reference for the development pilot

Written on 23 December 2026, before any pilot person's reference was made. [`person_reference.py`](../../pipeline/benchmark/frontier/gene_benchmark/person_reference.py) carries it out on the copies that `variant_count.py` reads and names. B06 confirmed that its scorer takes the format.

**Windows.** Each locus has one window of two sequences, the GRCh38 spans of its two genes. They are aligned the same way as a person's copies. Only bases that the alignment pairs are treated as the same place, so a stretch it cannot read has no partner.

**Changes.** There is one row for each change on each gene. Its dose is the number of physical copies that carry it, and `haplotypes` names those copies.

| What the assembly shows | Row |
|---|---|
| The change on a copy without a flag, and every copy of the gene readable there | `resolved`, with its dose |
| The same, but another copy is not readable there or the mask is closed | `partial`: present on this gene, dose unknown |
| The change only in flagged or unchecked sequence | `unresolved` |
| The change in the shared repeat mask | `out_of_scope` |
| 50 bases or more, crossing an end of the gene, or on a hybrid copy | No row |

**Mask.** A gene is open where all of its copies were read, checked and not flagged. It is closed in the repeat mask, at changes of 50 bases or more and at changes that cross an end of the gene. A gene the person does not have stays open, because any call on it is wrong. The whole locus is closed when a copy has no name or is a hybrid, when the annotation missed a copy, or when the copy total is in doubt.

**Copy total.** The rules above ask for a measurement that the assembly did not contribute to. For the pilot it comes from the person's 1000 Genomes short reads:

1. Take the 31-base words that occur once in each of the two GRCh38 genes, and count how often the reads hold each one. Reads mapped to the two genes, to 200 kb of single-copy sequence beside the SMN block and to the chromosome's alternate contigs are used, whatever their mapping quality.
2. Twice the median count, divided by the median count of the words of the single-copy sequence, is the uncorrected number of copies.
3. Divide it by the median, over everyone measured at that locus, of the uncorrected number over the assembly's number. This removes shifts that all people share, such as GC content. It assumes that most assemblies have the right number, and it needs at least five people.
4. The total agrees when the result is less than half a copy from the assembly's number.

These are the same reads that the arms are tested on. No arm's calls are used, but the check is not independent evidence in the sense of the plan. Each row says so in `dependence` and carries the class `shared_molecules`, which cannot support a claim about accuracy. The final set needs another source.

**Who sees it.** People appear under random codes, and the custodian keeps the table of codes. The reference of the four thresholds people goes to the scoring thread. The reference of the four test people stays with the custodian until the calls for them are finished and their checksums are recorded.

### First run

Run on 23 December 2026 at commit 56a4e3d on Google Cloud, on the 78 people used for the counts above ([`person_reference.json`](../results/gene_benchmark/person_reference.json)). All changes it lists are the same as in the earlier counts.

| | SMN | CYP2D6 |
|---|---|---|
| People with both haplotypes anchored | 38 | 74 |
| With short reads | 37 | 73 |
| Correction for everyone | 1.04 | 1.19 |
| Copy total agrees | 37 | 69 |
| Furthest from the assembly's number, in copies | 0.24 | 0.73 |
| Mask open | 36 | 59 |
| Closed: hybrid or unnamed copy | 1 | 10 |
| Closed: totals disagree | 0 | 4 |
| Closed: no short reads | 1 | 1 |

An open mask can still have nothing open on a gene, when the assembly checks could not judge one of its copies. That leaves 32 of 38 people with some open sequence on SMN1, 34 on SMN2, and 54 of 74 on each CYP2D gene. The largest open share is 24,674 of 27,929 bases for SMN1, because the repeat mask takes the rest.

The correction is nearly the same for people with two, three and four SMN copies (1.04 to 1.06), and lies between 1.17 and 1.23 for three to seven CYP2D copies. A shift that everyone shares therefore describes the reads well. The limit of half a copy was fixed before the run and stays. At CYP2D6 it is narrow: three of the four people beyond it are within 0.6 of a copy of the assembly's number. The remaining one is 0.73 away.

The GRCh38 windows pair 27,921 bases of SMN1 and SMN2, of which 99.93% are equal, and 4,256 bases of CYP2D6 and CYP2D7, of which 95.8% are equal.

When a person's mask is closed, a wrong call there cannot be counted as wrong. Error shares must therefore be taken over open masks only, and CYP2D6 has fewer of them.

## Limits and open questions

- All 144 people appear in the Cyrius paper, 64 are in the set reported by SMNCopyNumberCaller and 39 in Parascopy's Table 1. None of them is new to those tools.
- The marker-based and location-based counts have not been compared in our donors.
- The HGSVC assemblies are a possible further source. Logsdon et al. (2025) fully resolved the SMN region on 101 haplotypes from 65 genomes, and 98 of those carry the ancestral SMN1 copy. For 31 people with both haplotypes resolved, the assembly counts matched Parascopy and SMNCopyNumberCaller. Those people are therefore prior exposure for both tools and must be marked as such.
- Nothing in this document establishes a diagnosis, carrier status or a medication choice.

## Sources

- GIAB genome stratifications v3.6, GRCh38, `GRCh38_segdups.bed.gz`, SHA-256 `09ac029a7d0d681a9f0ed6581a6bc10fc708a834bc3f91c46a9bef504f6055c5`. All distances above were computed from it.
- HPRC Release 2 assembly checks: HMM-Flagger v1.2.1 and NucFlag v0.3.3 files, and the CAT v1.1 annotation, in the public bucket `s3://human-pangenomics`. The exact paths are in `anchors.py`.
- Logsdon et al., 2025, [doi:10.1038/s41586-025-09140-6](https://doi.org/10.1038/s41586-025-09140-6), with a correction, [doi:10.1038/s41586-025-09547-1](https://doi.org/10.1038/s41586-025-09547-1).
- Zwartkruis et al., 2025, [doi:10.1186/s13073-025-01448-2](https://doi.org/10.1186/s13073-025-01448-2).
- Chen et al., SMNCopyNumberCaller, [doi:10.1038/s41436-020-0754-0](https://doi.org/10.1038/s41436-020-0754-0).
- Chen et al., Paraphase, [doi:10.1016/j.ajhg.2023.01.001](https://doi.org/10.1016/j.ajhg.2023.01.001). It names copies by the c.840 base and describes SMN1 haplotypes with SMN2-like sequence downstream.
