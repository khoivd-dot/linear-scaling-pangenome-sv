# Tier 5: an extra cut between paralogous copies

**Question.** Tier 3 and Tier 4 found that zero-overlap chunks merge fewer paralogs than a monolithic build, because a chunk can't align two copies it doesn't hold. Some paralog pairs still share a chunk. Does an extra cut between those copies help, beyond a cut of the same size placed away from any paralog?

**Answer: no.** At 22q11.2 the extra cuts raised in-SD F1 by 0.003 to 0.004 over the control at `-p 90` and by 0.0005 at `-p 98`, which is small next to the 0.08 to 0.14 that windows0 gains over the monolithic graph. At 17q21.31 the one extra cut lost a third of the in-SD recall at `-p 98` (0.876 to 0.541). The graph there held about 110 kb more sequence than windows0 or the control. That points to haplotype sequence no longer being aligned to the copy the truth assigns it to. Keep the plain zero-overlap windows. This doesn't support adding paralog-aware cuts.

## Design

- **Base chunking:** `windows0`, the Tier 4 zero-overlap 400 kb windows on 22q11.2 (chr22:18.6-21.5 Mb) and 17q21.31 (chr17:45.4-46.6 Mb).
- **`sdsplit`** (`pipeline/benchmark/tier5/paralog_cuts.py`):
  - Paralog pairs come from self-alignment of the GRCh38 region (20 kb tiles every 10 kb, minimap2 asm20 through mappy).
  - For each pair whose two copies sit in the same chunk, one cut goes between them, in sequence outside every self-alignment hit. No cut is placed closer than 50 kb to another.
  - 22q11.2 has 61 pairs: 53 already split by windows0, 6 with no unmasked gap between the copies, and 2 needing a new cut (18,684,562 and 21,150,815).
  - 17q21.31 has 24 pairs: 23 already split, and 1 needing a new cut (46,436,202), between copies at 46.29-46.31 and 46.51-46.53 Mb. The pair lists are in `docs/results/tier5/`.
- **`ctrl`:** the same number of cuts, in chunks that hold no paralog pair, each at the same distance from the nearest original boundary as its `sdsplit` counterpart. Chunk count and sizes change the same way, but no copies are separated.
- **Everything else as in Tier 4:**
  - HG00673, HG00733 and HG002 (6 haplotypes) plus GRCh38.
  - PGGB at `-p 90` and at `-p 98 -s 10000 -k 47`, from the pinned image (pggb commit 4225c6c).
  - Two replicates each; stage `tier4-cuts`.
  - Truth calls and truvari as in Tier 4, using `vcfbub -a 10000`. `-a 100000` changes in-SD recall by about 0.005 at most.
- **Results:** `docs/results/tier4_runs/tier4_cuts_n6_{p90,p98}_rep{1,2}.json`.

## Results

In-SD F1, all variant sizes, rep 1 / rep 2:

| Region | Settings | monolithic | windows0 | sdsplit | ctrl |
| --- | --- | --- | --- | --- | --- |
| 22q11.2 | `-p 90` | 0.792 / 0.791 | 0.936 / 0.936 | 0.939 / 0.939 | 0.935 / 0.936 |
| 22q11.2 | `-p 98` | 0.869 / 0.869 | 0.945 / 0.947 | 0.947 / 0.948 | 0.946 / — |
| 17q21.31 | `-p 90` | 0.577 / 0.575 | 0.727 / 0.727 | **0.644 / 0.642** | 0.725 / 0.726 |
| 17q21.31 | `-p 98` | 0.790 / 0.789 | 0.917 / 0.918 | **0.691 / 0.690** | 0.919 / 0.917 |

— : `ctrl` rep 2 at `-p 98` lost chunk 9 on its runner and was not scored.

- **Seams and paths.** Every seam passed in every chunked graph, and all 7 haplotype paths matched the monolithic ones, so the cuts lost no sequence from the paths.
- **22q11.2.** `sdsplit` beat `ctrl` by 0.003 to 0.004 at `-p 90` and by 0.0005 at `-p 98`, where only rep 1 can be paired. At `-p 98` that is less than the gap between windows0's two replicates (0.002). At `-p 90` it is consistent in both replicates but small. In-SD recall was the same as windows0's or up to 0.001 lower, so the small F1 gain came from precision.
- **17q21.31.** `sdsplit` lost in-SD recall in both replicates, while precision barely moved (0.957 against 0.963 for windows0 at `-p 98`):

  | Settings | windows0 | sdsplit | ctrl |
  | --- | --- | --- | --- |
  | `-p 90` | 0.870 | 0.756 / 0.754 | 0.867 / 0.870 |
  | `-p 98` | 0.876 | 0.541 / 0.540 | 0.877 / 0.876 |

  Outside SDs nothing changed (F1 0.965 in all three). The path revisit share fell almost to zero (0.0015 against 0.029 for windows0), so the cut did stop the paths looping. But the graph held 110 to 114 kb more sequence than windows0. For `ctrl` the difference was under 0.3 kb.

## Reading

On 17q21.31 the extra cut put the two copies of a paralog pair into different chunks. Haplotype sequence was assigned to chunks by its projected GRCh38 position. Where a haplotype's copies don't line up one-to-one with the reference's, some of its sequence ends up in a chunk without the reference copy that the truth pairs it with. That sequence stays unaligned, so its variants go uncalled.

The evidence for this:
- about 110 kb more sequence in the graph;
- recall lost inside SDs only;
- unchanged precision;
- almost no path revisits.

It hasn't been checked base by base. Haplotype structure at 17q21.31 differs between people (the H1/H2 inversion and the KANSL1 duplications), but which haplotypes carry the lost sequence wasn't measured.

At 22q11.2, 53 of 61 pairs were already split by the 400 kb windows. The two extra cuts had little left to do.

**What this means for the paper:** the Tier 3-4 effect of chunk boundaries on paralog collapse is incidental. Cutting more deliberately between paralogs doesn't add to it and can do harm. This also bears on FRONTIER_PLAN's E3 (partitioning against orthology filtering). Separating copies by reference position is not the same as aligning each haplotype copy to its own ortholog.

## Limits

- Two loci, 6 haplotypes, two replicates.
- One `ctrl` replicate is missing at `-p 98`.
- Truth comes from winnowmap assembly alignments to GRCh38, the same weak truth inside SDs as in Tiers 3-4.
- The mechanism above is inferred from graph size, recall and revisit share. No alignment was inspected.
