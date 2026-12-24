# Gene benchmark: how the arms would work at SMN with long reads (B07)

Status: **design, written on 24 December 2026 before any long read was opened.** Khoa chose that day to keep the SMN question and use long reads. The scoring is in [FRONTIER_GENE_LONG_READS_SCORING.md](FRONTIER_GENE_LONG_READS_SCORING.md) (B06). B02 describes the read sets in FRONTIER_GENE_LONG_READS_DATA.md (PR 74).

## What the graph can still add

**With reads as long as the best public set, almost nothing.** One long molecule usually covers both the change and enough of the 10 kb after the gene to say which gene it is. It needs no panel for that, neither the graph's nor any other.

The set to plan on is HPRC's newer ultra-long nanopore runs (R10.4.1). B02 gives a median depth of 59x, which is about 30 molecules per gene copy, and an N50 of 107 kb. About 77% of the bases lie in reads of 60 kb or more and 55% in reads of 100 kb or more. The closest mixture I counted is a little shorter (N50 100 kb, 77% and 50%) and half as deep (15 per copy), so it errs on the low side:

- Molecules alone place 99.98% of a person's changes on the right gene.
- B places at most 0.02% that A does not. If an arm may report only changes that its own panel holds, B has at most 0.8% that A does not have, and A has 1.1% to 1.2% that B does not have.
- The smallest gain that a study can show with 90% power is 5.2 points with 24 people and 3.7 points with 59 ([B06's table](FRONTIER_GENE_LONG_READS_SCORING.md#what-a-study-could-show)). The new HPRC reads exist for 33 of the 55 SMN candidates, which lies between the two.

So **B+ minus A+ is no longer the right main comparison at SMN with these reads.** The result is known in advance: the arms would differ by less than any such study could show. I advise against paying for that comparison.

These figures come from assembled gene copies that were cut into invented molecules. They say what a read can place, and nothing about how well a program calls variants in it.

## Shorter reads leave more room, but mostly for repairing A

The table gives the share of a person's changes that at least three molecules place on the right gene, with 5% errors. Where two numbers are given, they are the two builds of the graph.

| Molecules (15 per gene copy) | No panel | A's panel | B's panel | C's panel | At most: B places, A does not | At most: B places, A without the 10 kb limit does not |
|---|---|---|---|---|---|---|
| all 10 kb | 11% | 68 to 69% | 58 to 60% | 61% | 20.2% | 8.6% |
| all 20 kb | 41% | 80 to 81% | 84% | 87% | 14.9% | 7.8% |
| all 30 kb | 67 to 69% | 92 to 93% | 96 to 97% | 97% | 6.2% | 4.5% |
| all 40 kb | 94% | 99% | 99 to 100% | 99 to 100% | 1.0% | 0.8% |
| all 60 kb | 99 to 100% | 100% | 100% | 100% | 0.2% | 0.1% |
| all 100 kb | 100% | 100% | 100% | 100% | 0.0% | 0.0% |
| N50 15 kb, narrow spread | 28% | 74% | 73 to 75% | 77 to 78% | 17.9% | 9.2% |
| N50 30 kb, wide spread | 84% | 96% | 97 to 98% | 98% | 3.1% | 2.0% |
| N50 60 kb, wide spread | 99% | 100% | 100% | 100% | 0.2% | 0.1% |
| N50 100 kb, wide spread | 100% | 100% | 100% | 100% | 0.0% | 0.0% |

The panel columns ask for a margin of 3 differences before a panel names a molecule. The last two columns are the largest value over margins of 1, 3 and 5, both error rates and both builds. They are one-sided: at 10 to 20 kb A also places 4% to 17% that B does not.

The other public sets are shorter. The 1000 Genomes ONT consortium (39x, N50 29 kb) is close to the row "N50 30 kb", where B places at most 3.1% that A does not. That is still less than the 3.7 points that 59 people could show. The Vienna set (18x, N50 20 kb) lies between the rows for 15 and 30 kb, at a lower depth than I counted.

Three points about shorter reads:

1. **A panel helps a lot there, but it need not come from a graph.** C's panel, made by direct alignment, does as well as B's or better.
2. **B's lead over A comes largely from one setting of A.** `vcfbub -a 10000` removes the site that holds both genes, and A then carries wrong names ([details](FRONTIER_GENE_ARMS.md)). Without that limit the largest possible lead falls by about half.
3. **Panels also give wrong names.** With 15 kb reads at least three molecules put 35% to 36% of the changes on the wrong gene with A's panel, and 7% to 8% with B's or C's. A change can have three right and three wrong molecules at once. Molecules that the 10 kb names were never wrong by the reference's rule.

An error rate of 1% instead of 5% changes the shares by less than 2 points.

Short long reads can also do without a panel if they are linked. If neighbouring molecules are joined wherever the person's own copies differ, 97% of the changes can be placed with 10 kb molecules and all of them from 20 kb on. This is an upper limit for error-free molecules at every place. HapSMA works in this way. It separates a person's SMN copies by the reads' own differences over about 173 kb ([Zwartkruis et al. 2025, PubMed 40119448](https://doi.org/10.1186/s13073-025-01448-2)). In 29 healthy people from HPRC (N50 75.7 kb, 42.6x) a median of 88.3% of the read depth could be assigned to a copy.

## How each arm would work

All arms get the same molecules and the same steps. Only the panel differs.

1. **Collect.** Map all reads of a person to GRCh38 and to the panel's SMN copies, and keep every molecule that fits an SMN copy, whatever its mapping quality.
2. **Name.** Compare the molecule with both genes over the part of the 10 kb after the gene that it covers. It gets a name when one gene has at least 10 fewer differences. This is B02's rule for the reference.
3. **Name by panel (A+, B+, C+ only).** A molecule without a name gets the gene of the panel copy that fits it best, if the best copy of the other gene has at least a set number of differences more. The panel is the arm's own export. The person and their family are never in it.
4. **Call.** Pile up the named molecules gene by gene and call variants with one program and one setting for all arms. A molecule without a name supports a change only as "gene unknown".
5. **Report** in the shared table, with the number of molecules, not alignments, behind each change.

| Arm | Panel for step 3 |
|---|---|
| A+ | `vg deconstruct`, vcfbub, vcfwave |
| B+ | Path-walk |
| C+ | Direct alignment, no graph |
| No panel (new, proposed by B06) | None; step 3 is left out |

Every arm may report any change its molecules show. That is B06's rule for the main result. The panel's list of known changes could also be offered to the caller as candidates, but this is another question. It could help a caller at positions with many read errors. The lists hold 93% to 95% of the changes in all arms, so even this help would come from having a panel and hardly from path-walk.

### Uncorrected reads only

HPRC also offers corrected versions of the new reads. Correction replaces the bases of a read by what similar reads show. SMN1 and SMN2 are similar over the whole block, so it could change the 39 places that tell the two genes apart after the gene, and the change under test. It can also cut or drop reads.

The arms therefore use uncorrected reads. Corrected reads may be used only after a test on development people shows how often those 39 places change.

## What "right gene" means here

The reference names an SMN copy from the 10 kb after the gene, and step 2 uses the same rule. A correct name therefore shows that a molecule covers both the change and that stretch. It does not test the rule. HapSMA's authors also found that single bases after the gene mark its surroundings, and that in patients some copies with SMN2's exon 7 base have the surroundings of SMN1.

## Programs and licences

Looked up on 24 December 2026 in Bioconda and in each project's repository. None of these has been run here on real long reads.

| Step | Program | Licence | Note |
|---|---|---|---|
| Map | minimap2 2.31 | MIT | |
| Files | samtools 1.25 | MIT | |
| Call, first choice | Clair3 2.0.6 | BSD-3-Clause | Has models for R10.4.1 and HiFi and settings for one copy. The licence of the models is not stated and has to be asked for or found first |
| Call, second choice | longcallD 0.0.12 | MIT | HiFi and nanopore, works on a region |
| Separate copies without a panel | WhatsHap 2.8 | MIT | Phases more than two copies. Needs the number of copies |
| The same, as a finished workflow | HapSMA 1.0.0 | MIT | Written for R9.4.1 reads; the authors do not recommend it for PacBio. Needs the number of SMN copies |
| Assemble the region | hifiasm 0.25.0 | MIT | |

Paraphase stays out, as Khoa decided. DeepVariant 1.10.0 (BSD-3-Clause) would be a third choice for HiFi.

## Computing time

Only step 1 is large. After it, a person has a few hundred molecules left.

- **Fetching.** The new HPRC reads are unaligned files of about 137 GB per person (B02). The SMN region cannot be fetched alone, so each person's files have to be read once in full. The consortium, Vienna and Fiber-seq sets have aligned files with an index, from which one region can be fetched. The consortium's GRCh38 is a masked one, so the mask near SMN has to be checked first.
- **Finding the SMN molecules.** In a small test on invented random reads, minimap2 took 1 CPU second for 33 Mb against a target of 200 kb. At that speed 60x of a genome is about 1.6 CPU hours. Real reads have repeats and take longer, and unpacking the files comes on top. I would plan with 5 to 10 CPU hours per person until one development person has been measured.
- **Naming and calling.** Not measured. For comparison, HapSMA's authors give about 75 minutes on 1 CPU for their example person, and ask for 10 CPUs and 48 GB for a full run.

## Proposal

1. **Do not run B+ against A+ at SMN with long reads.** This is the third row of B06's [table](FRONTIER_GENE_LONG_READS_SCORING.md#is-b-against-a-still-the-right-comparison): no arm differs enough from the others.
2. **If Khoa wants a result at SMN, describe what long reads can do without a panel.** That is a smaller study with one arm. It says how many verified changes are found on the right gene, and nothing about path-walk.
3. **Test path-walk where the graph still does the work**, that is with short reads at places where a k-mer can name the gene, or on how well each export keeps the assemblies. At [22q11.2](FRONTIER_GENE_ARMS.md) the arms do differ in the second. At CYP2D6 with short reads they differed in one variant of 185.

I would not switch to shorter reads just to give the panel something to do. The longer reads are public and answer the question better.

## How the count was made, and its limits

[`molecule_reach.py`](../../pipeline/benchmark/frontier/gene_benchmark/molecule_reach.py) used the 71 assembled SMN copies of 20 development people in the graph's panel, 46 of SMN1 and 25 of SMN2. They have 1,838 changes under 50 bases inside the genes, with a median of 102 per person. A change on two copies counts twice. Each copy was cut into invented molecules ten times per person. The person's own copies were left out of every panel. It ran on Google Cloud in 5 minutes. All totals are in [`molecule_reach.json`](../results/gene_benchmark/molecule_reach.json).

- A gene is named after a median of 4.5 kb beyond its end, and after 6.0 kb at most. The gene itself is about 28 kb long. That is why the shares rise steeply up to about 40 kb.
- Errors were spread evenly. Real ones gather in runs of one base, which mostly harms the calling of small insertions and deletions.
- Every molecule was assumed to be found and aligned correctly.
- The people are in the panel, so their copies assemble well. People with harder copies may do worse.
- The 102 changes per person include repeats and unchecked sequence. B02 counts each change once per gene and keeps only usable ones, with a median of 36.5. The shares here were not computed for usable changes alone.
