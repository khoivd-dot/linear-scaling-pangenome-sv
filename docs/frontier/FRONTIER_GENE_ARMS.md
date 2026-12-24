# Gene benchmark: what each arm's export keeps (B03 and B07)

Results of 2026-12-23 on the 22q11.2 development graph (chr22:18.6-21.5 Mb, 40 assembled haplotypes from 20 panel donors). The question is narrow: does the variant file an arm writes still spell the assemblies it was made from? Apart from the [follow-up of Test 2](#stretches-that-path-walk-did-not-compare-and-test-2), no held-out donor, read or genotype is involved, and nothing here is an accuracy result for SMN1/SMN2 or CYP2D6.

The code is [`arms.py`](../../pipeline/benchmark/frontier/gene_benchmark/arms.py), run by [`arms_22q.sh`](../../pipeline/benchmark/frontier/gene_benchmark/arms_22q.sh) on Google Cloud. All totals are in [`arms_22q.json`](../results/gene_benchmark/arms_22q.json), [`rebuild_22q.json`](../results/gene_benchmark/rebuild_22q.json) and [`test2_ends.json`](../results/gene_benchmark/test2_ends.json). The graph and the exports hold individual calls and stay in private storage.

## The arms

| Arm | How the variants are made | Uses the graph |
|---|---|---|
| A | `vg deconstruct`, vcfbub, vcfwave | Yes |
| B | Path-walk with its historical defaults | Yes |
| C | Each assembly aligned directly to GRCh38 with minimap2 | No |
| D (exploratory) | Path-walk with `--exact`, which repairs two faults in how B writes its records | Yes |

A, B and D come from one graph file. The original graph was never saved, so it was built again with the original settings; this took 55 minutes on 8 CPUs, 6.1 CPU hours and 11.2 GB of memory. All 41 paths of the new graph spell their input sequence exactly.

## Does the export spell the assembly?

The haplotypes were cut into 3,128,767 short segments at sequence that is unique in GRCh38 and in the assembly. The cuts come from the sequences, so a difference that every arm missed is still counted. The segments cover 96.6% of the region. In 109,182 of them the assembly differs from GRCh38.

| Arm | Differing segments spelled correctly | Misrepresented segments | GRCh38 bases in them | Unresolved segments | GRCh38 bases in them |
|---|---|---|---|---|---|
| A | 104,394 (95.6%) | 2,227 | 2.3 Mb (2.1%) | 4,914 | 14.1 Mb (12.6%) |
| B | 106,749 (97.8%) | 2,634 | 9.3 Mb (8.3%) | 32 | 2.5 Mb (2.3%) |
| C | 107,656 (98.6%) | 194 | 0.2 Mb (0.2%) | 3,175 | 10.0 Mb (8.9%) |
| D | 108,969 (99.8%) | 386 | 1.6 Mb (1.5%) | 32 | 2.5 Mb (2.3%) |

Base counts add up over all 40 haplotypes, and percentages are of the 112.1 Mb compared. A misrepresented segment counts with its full length even when a single base is wrong. The count includes segments where the assembly equals GRCh38 and the export has a change. Unresolved means that the export has a missing genotype there, or that the sequence has an N; the 32 segments with an N are the same for every arm.

- **B loses sequence when its records are combined.** In 2,023 of its 2,634 misrepresented segments a call was skipped because it overlapped another one. D brings the total down to 386. Every segment that D gets wrong, B gets wrong too, so the repair broke nothing here.
- **A's main gap is missing genotypes**, 4,882 segments. The missing-genotype count of C is 3,143; there the assembly did not align uniquely enough to be called.
- **B and D write very few missing genotypes**, so their errors appear as wrong sequence. A lower misrepresented count and a lower unresolved count have to be read together.

The two saved exports of the original graph give almost the same picture: 2,248 misrepresented segments for A and 2,596 for B. This was the part of B03 that was still open.

### What this check cannot show

- **C's low count is no evidence of accuracy.** C is made from the assemblies it is checked against, without a graph in between. The check shows only that its records spell those assemblies.
- The same holds for all four arms: an error in an assembly is reproduced as if it were correct.
- It does not show that a variant is placed on the right gene copy in a new person. That needs held-out donors and independent evidence.
- D was designed on synthetic cases before this run, but 22q11.2 is a development region, so this is not a confirmation of D.

## How much does a second build of the same graph change?

The saved exports and the new ones come from the same assemblies and the same PGGB settings, but the second build ran on another machine, with 8 threads where the first had 4. The table gives the share of calls found in both builds, out of all calls found in either one. A call is one change on one haplotype, and it matches only when position and alleles are identical.

| Arm | All calls | Outside segmental duplications | Inside segmental duplications | Lowest to highest haplotype |
|---|---|---|---|---|
| A | 93.0% | 97.4% | 89.1% | 91.8% to 94.5% |
| B | 88.3% | 96.4% | 82.2% | 81.8% to 93.7% |

Segmental duplications cover 32% of the region and hold more than half of the calls. The 10 to 12 calls per arm that touch the edge of a duplication are left out of the two middle columns. Left-aligning the indels first raises A to 93.5% and leaves B unchanged.

A different call does not have to mean a different sequence, because the same sequence can be written as different records. Among the 109,175 differing segments that can be compared between the builds, the outcome (correct, equivalent, misrepresented or unresolved) changed in 762 for A (0.7%) and 499 for B (0.5%). How many of the differing calls lie in segments that both builds spell correctly was not measured.

In the new build, the wrong sequence also sits mainly in duplications: 2,226 of A's 2,227 misrepresented segments overlap one, 1,622 of B's 2,634, 154 of C's 194 and 246 of D's 386. The same is true of 3,173 of the 3,175 segments that C leaves unresolved.

**These shares are not the rerun noise of the scoring rules.** [FRONTIER_GENE_SCORING.md](FRONTIER_GENE_SCORING.md) defines that noise per donor, as the change in the difference between arms when only the graph build changes. It needs reads genotyped against both builds. No margin may be filled in from this table. It does show that a result from a single graph build carries some variation of its own, more so in duplications.

## Stretches that path-walk did not compare, and Test 2

### The follow-up score, fixed before the share was known

Written on 23 December 2026, 20:35 UTC, while the job that counts the affected positions was running and before its output was read.

- **Why.** The Test 2 path-walk panel was made without a coverage file, so it says "GRCh38" where path-walk had not compared a haplotype.
- **What.** If the share of scored positions in those stretches is not negligible, the saved calls of both panels are scored again with the vcfeval settings of Test 2, only where path-walk had compared all 40 panel haplotypes. Nothing is called or genotyped again.
- **Reporting.** The original and the restricted numbers are both reported, side by side, whatever they show.
- **Status.** The follow-up is not registered. The registered verdict of [Test 2](FRONTIER_REALISTIC2.md) and its published numbers do not change.
- **Limit.** The graph of Test 2 is gone, so the stretches come from the second build of the same graph.

### What path-walk left out

In the second build, path-walk (arms B and D) did not compare 4.4 Mb of the 116 Mb (3.8%), all at the outer ends of the haplotypes. In 30 of the 40 haplotypes, from 18 of the 20 people, more than 50 kb was left out, at most 231 kb. The VCF gives GRCh38 there and never a missing genotype. The assembly shows a different sequence in at least 289 segments (0.5 Mb) of 14 haplotypes from 13 people. This is a lower bound, because the assembly could not be placed everywhere.

The Test 2 panel has the same fault. At its records in these stretches it says "GRCh38" for an uncompared haplotype 11,596 times and "missing" never. The deconstruct panel says "missing" 8,997 times, "GRCh38" 4,805 times and gives a change 199 times.

The stretches come from a rebuilt graph, so they only approximate those of the panel that Test 2 used. The two agree as far as can be checked: in the archived path-walk VCF, no haplotype has a change outside its compared stretch.

### Share of the scored positions

| Records of the 11 people | In duplications, where at least one haplotype was not compared | Outside duplications |
|---|---|---|
| Truth | 2,621 of 20,456 (12.8%; per person 4.5% to 23.8%) | 0.4% |
| Deconstruct calls | 2,438 of 19,349 (12.6%) | 0.4% |
| Path-walk calls | 2,416 of 19,687 (12.3%) | 0.4% |

This is not negligible, so the follow-up score was run. Its first step repeated all counts that Test 2 had saved.

### The follow-up score: original and restricted

F1 is the mean over the 11 people, in genotype-match mode. The gain is path-walk minus deconstruct in F1 points.

| Region | Scored | Deconstruct F1 | Path-walk F1 | Median gain | Lowest to highest | 95% interval of the mean gain | People with a gain |
|---|---|---|---|---|---|---|---|
| In duplications | Original | 0.753 | 0.812 | 5.95 | 0.81 to 12.30 | 3.82 to 7.97 | 11 of 11 |
| In duplications | Restricted | 0.752 | 0.819 | 7.36 | 0.83 to 13.34 | 4.44 to 9.01 | 11 of 11 |
| Outside duplications | Original | 0.905 | 0.891 | -1.55 | -2.20 to -0.35 | -1.78 to -1.01 | 0 of 11 |
| Outside duplications | Restricted | 0.905 | 0.891 | -1.55 | -2.20 to -0.34 | -1.78 to -1.01 | 0 of 11 |

- **The fault did not create the gain of path-walk in Test 2.** Without the affected stretches the gain is a little larger.
- **The original numbers remain the result.** The restriction removes exactly the places where path-walk stopped comparing, so it favours path-walk by design. The restricted score cannot be quoted as a better result for path-walk.
- **In the removed stretches path-walk has no advantage.** Both panels find about 72% of the truth records there (path-walk 1,875 and deconstruct 1,877 of 2,621).
- The score does not show what a panel with missing genotypes in these stretches would have reached. That needs the reads genotyped again.

### An open point in the export check

The published check above compared each haplotype on one strand. The same exports were checked again with `--both-strands`. Besides the 289 segments, this reports 1,009 more misrepresented segments for B that lie inside the stretch it did compare, all in duplicated blocks. **They are unexplained.** The check may have matched GRCh38 to another copy than path-walk did, and it is not known which one is right. The table above therefore stays as it is, and the new totals are not a count of errors.

**Answer, 23 December 2026.** Each disputed segment was taken as the arm spells it, with 500 bases on both sides, and searched for in the haplotype. The totals are in [`export_causes.json`](../results/gene_benchmark/export_causes.json).

- In D, 996 of the 1,008 newly disputed segments inside its compared stretch are exact pieces of the haplotype. Another 11 are not, and one reaches outside what D compared once the 500 bases are added. D wrote sequence that the haplotype has, and the check compared it with another copy. This is a limit of the check and no fault of the arm.
- In B, 566 of 1,010 are exact pieces too. Another 443 are not. B and D differ only in how they write their records, and D has 11 such segments, so nearly all of the 443 come from [B's known record faults](#does-the-export-spell-the-assembly). The last one reaches outside.
- D's 11 segments consist of exact pieces of the haplotype, joined directly. In 9 of them the pieces lie on opposite strands, as at the end of an inversion, which no arm writes. In the other 2 they lie on one strand, which may also be a mixture of two similar copies.

An exact piece does not show that it stands in the right place, because two copies can be equal over that length. The table above stays as it is.

## The development pilot for SMN and CYP2D6

Written on 23 December 2026, before the pilot ran. The script is [`locus_pilot.sh`](../../pipeline/benchmark/frontier/gene_benchmark/locus_pilot.sh), with [`locus_pilot.py`](../../pipeline/benchmark/frontier/gene_benchmark/locus_pilot.py). Since then both graphs, all four arms and the k-mer counts are finished at both loci. At CYP2D6 the thresholds and test people have been read and scored ([result](FRONTIER_GENE_PILOT_GATE.md)). At SMN no read has been opened by the readout, because [nothing inside the genes tells SMN1 from SMN2](#no-k-mer-inside-the-genes-tells-smn1-from-smn2).

| Locus | GRCh38 interval | Contents |
|---|---|---|
| SMN | chr5:69,400,000-71,500,000 | The whole duplicated block with both genes, the next duplicated block, and unique sequence at both ends |
| CYP2D6 | chr22:42,080,000-42,200,000 | CYP2D6, CYP2D7 and CYP2D8P |

1. Each locus gets one graph of the panel's assemblies, with the settings of the 22q11.2 graph. Before any graph is built, a haplotype without a clear place for both ends of the interval stops the run (see [the ends of the interval](#the-ends-of-the-interval)).
2. Arms A to D are exported and checked against the assemblies, as above. The run also checks that no test or thresholds person, and no relative listed for them, is in the graph.
3. The graph is built a second time with the same settings, and the exports are repeated.
4. The k-mers that the readout looks for are counted in the rest of GRCh38 (without alternate loci and HLA records). One that also occurs elsewhere is not used as evidence.
5. Short reads of people outside the panel are read with the same rule for every arm.

A graph build stops when it takes more than three hours, or when free memory falls below 4 GB or free disk below 10 GB. The run then ends with a report. Results in the repository are totals only.

### The ends of the interval

Each haplotype is cut out of its assembly between the two ends of the interval. This happens once for all arms, before any graph. The rule changed twice on 23 December 2026, after two runs had stopped at this step. No graph or call existed yet.

1. **First run.** A haplotype was cut where its longest chain of alignments on one strand began and ended. Seven of the 40 SMN haplotypes failed. In all seven, large parts of the block lie on the opposite strand to its two ends. In five, the chain followed the inverted part and missed the ends. In the other two, the alignment at one end was refused for its low mapping quality.
2. **Second run.** Each end was placed by its own alignment, still taken from an alignment of the whole interval. Two other haplotypes failed, both with a single SMN copy. Minimap2 gave no alignment at one end, although the first run had one there.

The rule is now this:

- Only the outermost 45 kb at each side of the interval (30 kb at CYP2D6) are aligned to the contig. Neither piece overlaps a segmental duplication in GRCh38, and the run checks that. What lies between them has no influence.
- An end is placed when an alignment of at least 10 kb reaches within 2 kb of the outer edge. The run stops if there is none. It also stops if a second one has at least 90% as many matching bases.
- Both ends must lie on the same strand, at least half and at most twice as far apart as in GRCh38. What lies between them may have any order.
- Every cut must lie within 100 bp of the one that the alignments of the earlier runs give for the same haplotype. Those alignments reach both ends in all 40 haplotypes at both loci, on the contig's own strand.

Until the first run, a person who failed was to be left out. The B02 task advised against that, because the panel would have become easier than real people are. Now nobody is left out: a haplotype without a clear place stops the run.

**What the arms do with an inversion.** This was tested on invented sequence through real graphs, with one haplotype inverted over 100 or 180 kb of 300 kb. No arm writes the inversion itself. All four report the small changes inside and outside a 100 kb inversion correctly. When the inverted part is the larger one, B and D turn the whole haplotype round and lose what lies outside it. They write it as GRCh38, which was wrong in 113 segments; A had 2 wrong segments and C none. Only path-walk's coverage file (`--covered`) says that this part was never compared, so **anyone who uses B's or D's VCF without that file is misled**. The readout uses the file and treats the part as unknown. In a more extreme case, with only 30 kb left on each side, A and C marked those parts as missing.

The check of the exports used to compare one strand of each haplotype. In the pilot it also compares what the main chain leaves out (`--both-strands`) and counts it apart. The export check of 22q11.2 above was made without this option; [most of what the option adds there](#an-open-point-in-the-export-check) comes from the check, so the pilot's totals need the same care.

**How much of the panel's gene copies each arm leaves open.** `locus_pilot.py unknown` prints this per locus, arm and build, written on 23 December 2026 before any call of the pilot was read. The share is the unknown bases of partly unknown copies plus the full length of dropped copies, divided by haplotypes times gene length on GRCh38, over both genes. It depends on the exports alone, so it is the same for the thresholds and the test people. The two arms do not report gaps in the same way. B has a file of what it compared, so a stretch it left out counts in full. A only marks single records as missing, and the bases between two missing records look known. A second share, `joined_unknown_share`, therefore also counts the bases between neighbouring records that are both unknown. A haplotype that truly lacks a gene is in the count too, and arms may write that differently.

### What the exports do with the SMN genes

Written on 23 December 2026, after the shares of the first graph were known and before any call of the pilot was read. The gate asks for a written cause when the shares of A and B differ by more than 5 points. **At SMN they differ by 20 points, on both builds. The cause is known for both arms and it is no code fault.** At CYP2D6 the share is 0 in every arm on both builds.

These figures come from [`export_causes.py`](../../pipeline/benchmark/frontier/gene_benchmark/export_causes.py) and [`arm_a_deletions.py`](../../pipeline/benchmark/frontier/gene_benchmark/arm_a_deletions.py), run on both graph builds. All of them are in [`export_causes.json`](../results/gene_benchmark/export_causes.json). The table is for the first build. On the second, only the wrong bases change: 1,756 for A (6 windows without one) and 57 for B (45 windows). A's share is then 0.01%. The panel has 40 haplotypes, so there are 80 gene windows. The assemblies hold 71 gene copies: 31 haplotypes have two and 9 have one.

| Arm | Share left open | Windows given, of 80 | Haplotypes with one copy that are given two | Windows without a wrong known base | Wrong known bases in all windows |
|---|---|---|---|---|---|
| A | 0.02% | 80 | 9 of 9 | 4 | 1,764 |
| B | 20.0% | 64 | 0 | 43 | 65 |
| C | 40.0% | 48 | 0 | 48 | 0 |
| D | 20.0% | 64 | 0 | 64 | 0 |

A wrong base is a difference from the nearest gene copy of the same haplotype, with unknown bases left out. For comparison, plain GRCh38 has 3,283 in the 80 windows. A window counts as given when at least half of its bases are known. One more window of B and D has only 281 known bases, so it is left out here, although the readout does not drop it. C and D come from the assemblies they are checked against, so their zeros are no evidence of accuracy.

**What causes B's share.** B drops 15 windows. In each of them one record deletes the gene.

- *Nine true absences.* The haplotype has only one gene copy, and B says so. The share counts them as unknown because the readout treats any call that reaches across an end of a gene as unknown (`unknown_spans` in `copy_evidence.py`). This is how the readout works, for all arms alike.
- *Six inverted copies.* The haplotype has two copies, and one of them lies on the opposite strand. Path-walk takes no anchors on the opposite strand (the shortcuts at the top of `pathwalk_call.py`). It writes such a copy as inserted sequence at the left end of the block and deletes the gene's place in GRCh38. The sequence is in the export, but the readout looks only at the gene windows and does not use it. The window that is almost wholly unknown has the same cause. This is how path-walk works.

The place of the inverted copies was read from D's export: 7 haplotypes have an insertion of 207 to 314 kb there, each with one gene copy on the opposite strand. D has the same dropped windows as B. If true absences counted as known, B's share would still be about 8.7%, so the gate would still have asked for a cause.

**Why A's share is low.** It does not mean that A describes the genes better.

- *Both genes share their nodes.* GRCh38 itself walks 27,901 bases of each gene twice in this graph. A haplotype then passes the same site more than once. Where its passes disagree, `vg deconstruct` writes a missing genotype marked as a conflict. That is the mark on every missing genotype in the gene windows. The gaps are short, so the share stays small.
- *Large sites are removed.* A's filter `vcfbub -a 10000` leaves out every site with an allele over 10 kb. So A cannot have a record that deletes a 28 kb gene, and all 9 haplotypes with one copy look as if they had two. The output of `vg deconstruct` before the filter does have the deletion, in all 9 haplotypes and on both builds. It is part of a single site that holds both genes, and the filter removes that site. This project chose the limit on 22q11.2, where `-a 100000` lost most calls (see [AGENTS.md](../../AGENTS.md)).
- *Wrong known bases.* The median is 19 per window at SMN1 and 17 at SMN2; plain GRCh38 has 32.5 and 41. Of the 1,764 wrong bases, 416 lie in the 18 windows of the 9 haplotypes with one copy. The other 1,348 lie in haplotypes with two copies. There, too, the removed site spells other sequence than GRCh38, and A keeps only the smaller sites inside it. How much of this comes from the filter and how much from the shared nodes cannot be told from these counts. At CYP2D6 no site spans a gene, and A has 54 wrong bases in all 80 windows.

A side version of A, called A-keep, adds the removed sites at which a haplotype loses a gene. It never replaces A. B06 has added a rule for it to [the gate](FRONTIER_GENE_PILOT_GATE.md).

*When A-keep counts as a fair comparison* (set by B06 on 23 December 2026, before the job that makes A-keep ran, and after the shares above were known). A raw site can span both genes. The readout then treats both windows as unknown, and A-keep loses a real copy together with the missing one. That would make B look better than it is. So A-keep is used only if at most 5% of the gene copies that the assemblies really hold are left unknown, on both graph builds. For each haplotype, the copies lost are its assembled copies minus the windows given, and never less than zero. A window counts as given when at least half of its bases are known. Above 5%, the large sites have to be split first, and the SMN test people are not read until then.

*First result: not a fair comparison.* The one site that it adds replaces both gene windows, so each of the 9 haplotypes loses its only copy as well. That is 9 of 71 copies (12.7%) on both builds. B06 set two conditions for splitting the site: only the raw export and GRCh38 may be used, and the split records must give back exactly the sequence of the raw site.

*The split* (written on 23 December 2026, before it was run on the real site). `arm_a_deletions.py` aligns the allele of such a haplotype with the site's GRCh38 sequence and writes one record for each difference. It stops if the records do not give back the allele. For these haplotypes the records replace what A says inside the site, because the two describe the same stretch. Everywhere else, and for all other haplotypes, A-keep is arm A.

*Result with the split: A-keep passes.* It loses 2 of the 71 copies (2.8%), on both builds. Both are the only copy of a haplotype and lie on the opposite strand, where the records replace the gene's place and hold the copy as inserted sequence. Its other wrong bases remain: 1,348 in 69 windows on the first build and 1,340 on the second. A-keep leaves 13.8% of the gene sequence open and B 20.0%, a gap of 6.2 points. The 9 absent genes are part of both. The rest is copies on the opposite strand, 2 in A-keep and 6 in B, and the one window of B that is almost wholly unknown.

**C's share.** C compared only sequence that aligns uniquely enough, and 32 windows lie outside that. This is how C works.

**The one code fault here does not touch the share.** B drops records that overlap ([above](#does-the-export-spell-the-assembly)). In the gene windows this costs 65 wrong bases, at most 5 per window. D repairs them all and leaves open the same windows.

**What this means for the comparison.** Two effects work in opposite ways. B+ cannot use a real gene copy in 7 of 40 panel haplotypes, which puts B+ at a disadvantage. A+ is given 9 gene copies that do not exist, and wrong bases in most windows, which puts A+ at a disadvantage. The share shows only the first effect. The pilot's report therefore has to print two more totals per arm: windows given against copies assembled, and wrong known bases. A result for B+ against A+ at SMN is a result for these exports with these settings, not for graphs in general.

**The rest of the interval.** In the whole SMN interval, 84 disputed segments of D (4.6 Mb) are neither exact pieces of the haplotype nor beside a gap; on the second build there are 82. None of them makes a gene window wrong. All of them are exact pieces of the haplotype joined directly. In 63 the pieces lie on opposite strands, as at the ends of an inversion that no record states. In the others they lie on one strand, which is also what a mixture of two similar copies would look like.

**Not changed.** The arms and the readout stay as they are for the pilot. Reading gene copies from inserted sequence would be a new version of the readout, for all arms.

### Who sets the thresholds

Two separate groups of development people are used. The *thresholds* group chooses the readout's rule. The *test* group is read afterwards with the chosen rule, on both graph builds. Its results give the rerun noise for the margins. Nobody is in both groups or related to someone in the other one.

There are nine candidate rules for each locus: k-mers of 31, 51 or 71 bases, each with at least 2, 3 or 4 molecules. The other settings are fixed in advance and are not tuned.

| Setting | Value |
|---|---|
| Molecules that may contradict an answer | 10% |
| Share of a gene's known copies that must have a k-mer for it to mark the gene | 90% |
| Reference molecules needed to call a change absent | 5 |
| Largest distance from a whole number of copies | 0.25 |
| K-mers needed for a depth estimate | 50 |

The choice uses the first graph build, the thresholds group's reference variants and small variants only. B06 reviewed the steps on 23 December 2026, before any run, and applies them with its scorer. Terms are those of [FRONTIER_GENE_SCORING.md](FRONTIER_GENE_SCORING.md).

1. **Errors.** For each rule and arm, the error share is (wrong copy + contradicted) / (correct + wrong copy + unassigned + contradicted). It is counted in claims, with the people and both genes of a locus pooled. A claim counts only where the person's mask is open on the gene it names (added on 23 December 2026, before any pilot call was scored). Where the mask is closed, a right claim can still be confirmed but a wrong one cannot, so counting those claims would make errors look too rare. A call on both genes when one carries the change already adds a contradicted claim, so it is not counted again. A rule stays in when each of A+, B+ and C+ has at least 60 judged claims and their mean error share is at most 5%.
2. **Recovery.** Of those, take the rule with the highest share of variants on the correct copy, among present variants whose copy is known. The share is taken per person, then averaged over people, then over the three arms.
3. **Ties.** Rules within 2 percentage points of the best count as tied, which is about one standard error by B06's estimate. Of those, take the smallest k, then the largest number of molecules.
4. **No choice.** If no rule passes step 1, no rule is chosen and the readout stays exploratory at that locus.

`calibrate.py readout` carries out these steps.

The three arms have equal weight and D is left out, so that the rule does not favour one arm. The report prints the counts for each arm, the unresolved claims that the error share leaves out, and the rule that each arm alone would choose, with the same minimum of 60 claims. If those differ, the test group is read with each of them, and B+ minus A+ is reported under each.

The 5% is a filter and proves nothing about the error rate. By B06's estimate, four people carry about 140 to 170 reference variants per locus, from the counts of development people. Judged claims may be fewer, because the readout finds only variants that the panel has. With 150 independent claims, a rule whose true error rate is 5% would pass about half the time, and one at 8% about 8% of the time. Averaging the arms adds little, because they share the reads. The test group's rerun noise comes from four families, so it is provisional and sets no limit.

Steps 1 to 4 need the paired gene windows and each person's callable mask from B02, which do not exist yet.

### A change to the readout made for this

The readout used to drop a panel copy of a gene when the export had a single missing genotype anywhere in it. SMN genes are 28 kb long, and on 22q11.2 arm A leaves unresolved segments over more than a third of the duplicated sequence. Arm A could have lost most of its SMN copies to this rule alone, which would have looked like an advantage of path-walk. Now only the missing stretch is unknown. It is never read as reference, and it never counts as evidence that the copy lacks something. The rule is the same for every arm, and a copy is dropped only when nothing in it is known. The totals say how many copies were partly unknown.

### One change, one row

Written on 23 December 2026. The pilot stopped at its first readout, at CYP2D6. The schema refuses two rows for one change, and arms A+ and B+ both had two for a one-base deletion in CYP2D7. No reading of a real person had been completed, and **no accuracy figure had been seen** when the rules below were set. They are the same for every arm.

- *The cause.* The reads showed the deletion on both genes, but its place in CYP2D7 has no match in CYP2D6. The readout then wrote a stand-in row on the first gene of the panel, for the gene without a place. That first gene was CYP2D7 itself, which also got its own row. This was a fault in the readout, not in an arm's export.
- *The repair.* A gene with a place gets one row, from the molecules placed on it. If the change was also read on a gene without a place, that row carries the flag `also_on_a_gene_without_position`. The stand-in row is written only when no gene with a place was read.
- *Equal records.* Exports can write one deletion or insertion at different places of a repeat, and arms do so differently. These are now one change, reported at its first place. All records add the sequence around them as evidence, and a molecule still counts once. Before, they gave two rows with different positions, which the scorer would have had to merge, or would have refused if one said present and the other absent.
- *A check before the reads.* `arms.py outcomes` sends every answer the reads could give, for every change of a panel, through the readout's own checks. The run does this for all arms, both builds, both loci and all nine rules before it opens a read, and lists every problem at once.

The second repair changes which k-mers are looked for, so the genome-wide count is repeated. The graphs, exports and extracted reads stay as they were.

One limit was seen on invented sequence and left alone. The number of copies that carry a change often stays open when the genes differ near it, because the estimate also uses the sequence that only the other gene has there.

### Which gene a panel copy belongs to

Written on 23 December 2026, with **no SMN read opened by the readout, no accuracy figure seen at either locus, and none of the counts below known**. The rule is the same for every arm.

*The problem.* The readout named a panel copy after the GRCh38 window it lies in. The [reference](FRONTIER_GENE_REFERENCE.md) names an SMN copy by the 10 kb after its 3' end, because many people carry the genes in another order. The check of the exports showed that the two often disagree. In D, whose spelling of the genes has no wrong base, 14 of the 35 copies in the SMN2 window and 7 of the 29 in the SMN1 window belong to the other gene by that sequence. In A it is 14 of 40 and 3 of 40, in C 11 of 26 and 2 of 22. (This count took the assembled copy that each window resembles most and named it by the 31-mers that only one gene has there, not by the rule below.) The panel would have mixed both genes under each name, and right calls would have been scored as a wrong copy. At CYP2D6 all 80 copies lie in the window of their own gene, in every arm and on both builds.

*The rule for SMN.* A panel copy is named after the gene whose GRCh38 sequence fits the next 10 kb with at least 10 fewer differences. This is the rule and the code of the reference (`variant_count.differences`).

- Only GRCh38 and the arm's own export are used, never the assembly. An export has no contig, so the reference's check that a contig is anchored has no counterpart here.
- Bases that the export leaves open count for neither gene. Only 39 places tell the genes apart in that stretch, so gaps can leave a copy without a name.
- A copy that belongs to the other gene is written as changes of that gene's GRCh38 sequence, with the reference's own comparison. What cannot be aligned there becomes unknown and is counted.
- A haplotype may have two copies of one name. Both are then copies of that gene, and it has none of the other.
- A's export comes from nodes that both genes share, so its names may be wrong more often. That is part of what the comparison measures.

CYP2D6 stays named by place. The reference uses both ends of a CYP2D6 copy, and that makes no difference in this panel.

*Copies without a name.* Their changes are looked for, but they mark no gene, and a k-mer that one of them carries cannot mark a gene either. So a copy without a name can cost an answer but cannot cause a false name. The price can be high: one unnamed copy that is really SMN1 carries nearly all of SMN1's k-mers and could leave SMN1 with no marker at all.

*The fallback, set by B06 before the counts existed.* The veto ends if it leaves SMN1 or SMN2 fewer than half of the marking k-mers it would have otherwise, in any of A+, B+ and C+, on either build, at any k. Copies without a name then count neither for nor against a k-mer, for all arms, builds and rules alike. A marker may then also lie on a copy that nobody can name, so the report counts the changes that are placed only with such markers. False names would show up as wrong copy in the thresholds people, where the 5% filter applies. If the condition is not met, the veto stays. If a gene has no marker even without the veto, the readout cannot place anything at SMN, and that is the result. `locus_pilot.py panels` applies this rule by itself.

*What is counted before any SMN read is opened* (`locus_pilot.sh panels`): per arm and build, the copies by window and name, the unnamed ones, what could not be written on the named gene, and the k-mers that mark each gene with and without the veto. The same step repeats the check of every possible answer. It also makes one finished CYP2D6 readout again, which must give the same rows, so that both loci stand on one version of the code. `export_causes.py` compares the names with those of the assemblies by the same rule. That comparison changes no name.

*The names agree with the assemblies in B, C and D* (counted afterwards, the same on both builds). The assembly's own copy, named by the same rule, has the same name for all 64 named copies in B and in D, and for all 48 in C. In A it is 61 of 80, and in A-keep 59 of 69. One window of B and D has no name, and there the assembly has no copy. A's names fail because its export spells the flanks wrongly and shows genes that are not there. The rule gives every one of A's 80 copies the name of its own window. By the assemblies, 16 of its 40 copies in the SMN2 window and 3 of the 40 in the SMN1 window belong to the other gene. The earlier count of 14 and 3 also looked at the assembled copy, by 31-mers. The rule may not do that, since it sees only A's own export.

If the share of unnamed copies differs by more than 5 points between A and B on either build, [the gate](FRONTIER_GENE_PILOT_GATE.md) asks for a written cause before the test people are read.

### No k-mer inside the genes tells SMN1 from SMN2

Counted on 23 and 24 December 2026, before any SMN read was opened. All figures are in [`marker_limits.json`](../results/gene_benchmark/marker_limits.json).

**With the panel copies named by the rule above, no k-mer marks SMN1 or SMN2 in B, C or D**, with 31, 51 or 71 bases, on both builds. The veto of unnamed copies is not the cause: without it there is no marker either. By B06's rule, which was fixed before the counts, this readout cannot place anything at SMN, and that is the result. The 90% and the "none in the other gene" stay as they are.

| Arm | Panel copies used | Named after the other window | Without a name | K-mers that mark SMN1 | K-mers that mark SMN2 (k 31, 51, 71) |
|---|---|---|---|---|---|
| A | 80 | 0 | 0 | 0 | 274, 453, 597 |
| B | 65 | 24 | 1 | 0 | 0, 0, 0 |
| C | 48 | 16 | 0 | 0 | 0, 0, 0 |
| D | 65 | 24 | 1 | 0 | 0, 0, 0 |

**The genes are the cause, not the exports or the code.** [`marker_limits.py`](../../pipeline/benchmark/frontier/gene_benchmark/marker_limits.py) makes the same count from the panel's assemblies: 71 copies, 46 named SMN1 and 25 SMN2. No k-mer passes there either, at any of the three lengths.

- *How near it comes.* The best k-mers that no SMN1 copy has are in 22 of the 25 SMN2 copies (88%). The best that no SMN2 copy has are in 16 of the 46 SMN1 copies (35%). K-mers that all SMN1 copies have are also in at least 3 of the 25 SMN2 copies (12%).
- *Why.* Three copies have the flank of SMN2 and the exon 7 base (c.840) of SMN1. The other 68 agree. With 25 copies of SMN2, these three are enough to break both conditions.
- *Where.* Suppose up to 20% of the other gene's copies could have a marker. Then only 11.5% of SMN1 and 3.7% of SMN2 would lie within 500 bases of one (k = 31). In the reference's count, no such k-mer lies in the first 22 kb. So a looser rule could place variants only near the end of the gene.
- *Naming by c.840* instead gives markers for both genes, all in the last tenth. That is no way out: the base would name the copy and then prove the name, and it is not the reference's definition.
- *The reference's own count* on 183 copies of 65 people finds the same ([`smn_gene_markers.json`](../results/gene_benchmark/smn_gene_markers.json)). The people overlap with this panel, so it is no independent sample.
- *The control.* In the exports of CYP2D6 the same script finds 1,313 to 1,561 markers for CYP2D6 and 1,560 to 1,676 for CYP2D7, and every base of both genes lies within 500 bases of one.

**Why A has markers for SMN2.** Their numbers are the same as those of the k-mers around c.840 that no SMN1 copy of C has (274, 453 and 597), so they are probably the same k-mers. In the assemblies these are in fewer than 90% of the SMN2 copies. In A they pass, probably because A gives gene copies the wrong names and because an open stretch does not count against a k-mer; 54 of its 80 copies on the first build have one. `marker_limits.py` leaves such copies out. In the 26 that remain on the first build (28 on the second), it finds markers for both genes, up to 392 for SMN1 and 367 for SMN2. All of them lie in the first half of the gene, where the assemblies have none. So they probably come from A's wrong bases, in a small sample. A gain of A+ from any of these markers would not show that A describes the genes better.

**What the CYP2D6 control also showed.** The assemblies hold 83 copies: 40 named CYP2D6 and 43 CYP2D7 by the 3' end alone, which is how this script names them. Three haplotypes have a second copy with the end of CYP2D7. With these three counted as CYP2D7, only 47 to 56 k-mers still mark CYP2D6, all in the last tenth, and only 16 to 17% of the gene lies within 500 bases of one. The likely reason is that the three are hybrids that start as CYP2D6 and end as CYP2D7, which the reference names as a class of their own. GRCh38 has no place for them, so no export shows them as a copy. In a person who carries one, the readout can give its changes to CYP2D6. The reference closes the locus for such a person, so the calls are not scored there, but a use of the readout on new people would need a check for hybrids first.

**Limits.** The 40 haplotypes are 20 people already used in this project. A gene copy that lacks more than 10% of its length is not counted by `marker_limits.py`. The distance of 500 bases stands for one fragment and was not measured on the reads.

One cost was seen on invented sequence. The changes of an unnamed copy can touch every base that tells the genes apart. No k-mer is then left to count gene copies with, so the number of copies stays open.

## Five faults found on 24 December 2026

A check of the whole code base found five faults in the programs behind this page. All are fixed, each with a test that fails on the old code. None shows a changed accuracy figure. The saved results were made with the old code and stay as they are.

| Fault | What it can have changed |
|---|---|
| Arm C left out an edit that crosses the end of a compared stretch or holds an N, and still called the place compared. It then read as GRCh38. Now the place is unknown. | At most 115 of C's segments on 22q11.2 (71 kb of 112 Mb), the ones where C omits a change or reads as reference by default. Those have other causes too. |
| A copy written on the other SMN gene got bases twice when a stretch was unknown right beside a difference between the genes. | At most one panel copy per arm. No SMN read was ever opened by this program. |
| A k-mer of a gene that also lies in a control window, or in the other locus, still marked the gene, against step 4 of the pilot. | At CYP2D6 none of the genes' own k-mers lies in a control window of either locus, counted from the saved lists. K-mers that only a panel copy has, and those shared with the 2.1 Mb SMN block, were not checked. |
| A wrong segment made of exact pieces could be reported as not made of them, when the first piece also fitted the start of a short last piece. | The class `not_in_the_haplotype` may be slightly too large for A and B. No count of wrong segments changes. |
| A change inside two overlapping duplications counted as lying on an edge. | Only the split between interior and edge in the comparison of the two builds. |

## What is still open

- SMN: which question can still be asked there is Khoa's decision. Until then no SMN read is opened.
- Extra gene copies that GRCh38 does not have, such as a CYP2D6 duplication, have no position of their own in any arm. The readout can count them by depth but cannot name them.
- All of this is one region, 20 development donors and two builds of one graph.
