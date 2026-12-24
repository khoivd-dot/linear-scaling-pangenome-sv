# Duplicated regions: the four panels

Status: **rules written on 24 December 2026, before any assembly was opened at these regions. No result yet.** This page belongs to the [study of duplicated regions with short reads](FRONTIER_DUPLICATED_REGIONS.md), which is [scored](FRONTIER_DUPLICATED_REGIONS_SCORING.md) under rules of its own. It covers two things: which of the drawn regions the panel people's assemblies can carry, and how the four panels that PanGenie reads are made.

The panel people are the 20 donors of [Test 2](FRONTIER_REALISTIC2.md), 40 haplotypes from HPRC Release 2 ([list](../../pipeline/benchmark/tier4/haps_heldout.tsv)). No Release 3 assembly is opened. No reads are used here.

## Step 1: do the assemblies cross the regions?

The screen looked at the reference genome alone. A region is only usable if the panel's own assemblies run through it, and if short reads can still tell its copies apart in those assemblies.

1. **Window.** The region plus, on each side, the nearest 45 kb of GRCh38 without a listed duplication and without N. If there is none within 500 kb, the region fails. 45 kb placed 80 of 80 haplotypes at *SMN* and *CYP2D6*.
2. **Crosses.** Both 45 kb ends lie on one contig of the haplotype, each once, on the same strand, half to twice as far apart as in GRCh38, with no N between them.
3. **Readable share.** The haplotype's own duplicated bases in the window (HPRC's list for that assembly, alignments of 10 kb or more), and how many of them lie under a 31-base word that occurs once in that whole assembly, on either strand.
4. **A region passes** when both haplotypes cross it in at least 16 of the 20 people, and the median readable share over those haplotypes is at least 20%, the screen's cutoff.
5. **A region that fails is replaced** by the next one of its group, in the order that seed 42 gave. The first 24 of each group are looked at. In each group the first that passes is for development, and the next ten are for the [30 random regions](FRONTIER_DUPLICATED_REGIONS_SCORING.md#how-large-the-study-has-to-be) of the main test. The disease set takes its first two that pass and are not among the first four of the random set, because that set had four when both were drawn. So a region can be in both sets, as *HYDIN* is. It is then run once.

A person who does not cross a region is left out of that region's panels in every arm, so all arms always hold the same people.

Two places with a known answer are measured with the regions: 22q11.2 should come out at 20% or more, *SMN* below. They choose nothing. If one of them comes out the other way, this page says so.

16 of 20 is a choice. It keeps at least 32 haplotypes, and PanGenie's result depends on whether the panel holds a person's allele.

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

## Running it

`region_people.py` does step 1 and writes each region's input. `region_panels.sh IN.fa WORK RESULTS` does step 2 for one region. Both are in [`region_screen/`](../../pipeline/benchmark/frontier/region_screen/). Sequences and calls of single people stay in private storage. Only totals are published.
