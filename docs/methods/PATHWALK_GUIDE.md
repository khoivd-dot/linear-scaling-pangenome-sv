# Read variants from your own graph with path-walk

Path-walk writes a VCF by following each haplotype's own path through the graph next to the reference path. Use it where a gene and its near-identical copy share nodes. There, a bubble-based export such as `vg deconstruct` can put a variant on the wrong copy.

## Should you use it?

| Your case | Advice | Why |
|---|---|---|
| Inside segmental duplications of a PGGB graph | Try it next to your usual export | At 22q11.2 it genotyped better in 11 of 11 held-out people, median F1 gain 0.060 ([Realistic test 2](../frontier/FRONTIER_REALISTIC2.md)). That is one region, and [an earlier test](../frontier/FRONTIER_REALISTIC.md) of the same idea failed. The [main test](../frontier/FRONTIER_DUPLICATED_REGIONS_RESULT.md) over 60 regions showed no gain on average: path-walk was slightly ahead of the standard export in many regions and far behind in a few |
| Outside duplications | Keep your usual export | Path-walk was worse in all 11 people, by 0.004 to 0.022 F1 |
| *CYP2D6* | Little to gain | One more variant out of 185 in 4 people ([pilot](../frontier/FRONTIER_GENE_PILOT_GATE.md)) |
| *SMN1* and *SMN2* | Little to gain with long reads | It could place at most 0.02% that the standard export did not, or 0.8% by the strictest rule ([count](../frontier/FRONTIER_GENE_LONG_READS_ARMS.md)) |

This is research software. It is not validated for clinical use.

## What it needs

- Python 3 and a clone of this repository. Real graphs also need `pip install mappy`, which aligns the longer differences.
- A GFA file of **one region**, not of a whole genome. It is read into memory.
- Exactly one reference path, named like `GRCh38#0#chr22:18600000-21500000`. The first number is the 0-based start. If the name has no range, pass `--region-start`.
- Haplotype paths named `SAMPLE#HAPLOTYPE#CONTIG`. Paths with other names are skipped, and a message says so.

[`extract_locus.py`](../../pipeline/benchmark/frontier/extract_locus.py) cuts a region out of an HPRC release 2 graph, but only for the six regions and three people of our own tests. For anything else, cut the region with your own graph tools and check the path names.

## Try it on a small example

The graph below is invented. Nodes 2 and 5 are a repeat that the reference passes through twice, so both copies share them. Between them, node 3 (A) and node 4 (G) are the two versions of one base. Haplotype 1 has the G in the second copy, and haplotype 2 has it in the first.

Save this as `example.gfa`, with tabs between the columns:

```text
H	VN:Z:1.0
S	1	GCTAAAGACAATTACATAAC
S	2	CTTAAGGGTTAAGTAAGTGT
S	3	A
S	4	G
S	5	CTGTGTCCACCCCATCGGAC
S	6	GAAACAGAACTCGGGTAATT
S	7	GACACTCGCTATGAATCTCT
L	1	+	2	+	0M
L	2	+	3	+	0M
L	2	+	4	+	0M
L	3	+	5	+	0M
L	4	+	5	+	0M
L	5	+	6	+	0M
L	5	+	7	+	0M
L	6	+	2	+	0M
P	GRCh38#0#chrT:1000-1142	1+,2+,3+,5+,6+,2+,3+,5+,7+	*
P	PERSON#1#c1	1+,2+,3+,5+,6+,2+,4+,5+,7+	*
P	PERSON#2#c2	1+,2+,4+,5+,6+,2+,3+,5+,7+	*
```

Then run:

```bash
python3 pipeline/benchmark/frontier/pathwalk_call.py example.gfa example.vcf
```

The VCF has one record for each copy, although both use the same two nodes:

```text
chrT	1041	.	A	G	60	PASS	.	GT	0|1
chrT	1102	.	A	G	60	PASS	.	GT	1|0
```

## Options worth knowing

| Option | Use it when |
|---|---|
| `--covered FILE` | Always, for real data. It lists the stretch of the reference that each haplotype was compared over. Outside it, a 0 in the VCF means "not looked at" |
| `--missing-outside` | You want `.` in place of these 0s. A record counts as outside if any of its bases is. Off by default. At its end path-walk always prints how many haplotypes and bases were not compared |
| `--audit FILE` | You want counts of what the walk could not call |
| `--refill-ends` | A haplotype skips part of the reference, as at 17q21.31. It helped there, in the region it was developed on, and changed nothing at 22q11.2 ([E1](../frontier/FRONTIER_E1.md)) |
| `--exact` | Applying the records has to give each haplotype's sequence back. It cannot be combined with `--refill-ends` |

## Rare long deletions

If one or two haplotypes lack a long stretch, every small site under it can end up in one very large site when the VCF is made into a panel for PanGenie. PanGenie then genotypes that place badly. [`region_cut.py`](../../pipeline/benchmark/frontier/region_screen/region_cut.py) sets such calls aside:

```bash
python3 pipeline/benchmark/frontier/region_screen/region_cut.py compare example.vcf example.fa work totals.json --longer-than 10000
```

- `example.fa` is the reference in the VCF's coordinates. The program needs `pysam`.
- `work/uncut.vcf` is the panel without the step, and `work/cut10000.vcf` the one with it.
- `work/cut10000.second.vcf` has what the second panel no longer holds. **Use it too.** Genotype `work/uncut.vcf` as well and read the calls set aside from there.
- **The two can contradict each other.** On a chromosome that lacks the stretch, PanGenie can report small changes from `work/cut10000.vcf`. They are wrong. Don't remove them by rule: the call of the long deletion can be the wrong one. [Doing so](../frontier/FRONTIER_DUPLICATED_REGIONS_JOINED.md#result) repaired one region of a trial and harmed another.

In a [trial on 21 regions picked for it](../frontier/FRONTIER_DUPLICATED_REGIONS_SITES.md#result) F1 rose by 10.1 points on average, with seven regions carrying nearly all of it and one losing 7.6. It has not been tested on other regions or people.

## Known limits

- An inversion gets no record of its own. The variants inside it are called, or it comes out as one replacement record.
- Every record has quality 60. The number carries no information about confidence.
- A haplotype that is misassembled gives wrong records. Path-walk reads the assembly and does not check it.
- Counting alleles from haplotype paths has also been published by others, for example in [BMC Genomics, December 2026](https://doi.org/10.1186/s12864-026-13702-x). We have not compared the two programs.
