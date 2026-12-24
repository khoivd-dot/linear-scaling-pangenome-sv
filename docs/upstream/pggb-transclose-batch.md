# Draft upstream issue: pggb passes its default `-B 10M` to seqwish without converting the suffix

**Status: DRAFT for Khoa or the team to post to https://github.com/pangenome/pggb/issues. Not posted.**
Checked against pggb `master` on 2026-12-11 and again on 2026-12-24 (raw file, lines 29-34, 140 and 697): the bug is still there.
On 2026-12-24 the cause was also found in seqwish's source, and pggb's Dockerfile still pinned the affected seqwish.
Nearest existing issue found: #425 ("Not completed in overlap_collect step"), which is not the same
problem. A search of the pggb tracker for "transclose" returned 13 issues; the titles we read are crash and speed reports, none about this.

---

**Title:** Default `TRANSCLOSE_BATCH=10M` is passed to seqwish unparsed; with seqwish v0.7.11-35 this under-collapses large regions

**What happens**

`pggb` sets

```bash
TRANSCLOSE_BATCH=10M
transclose_batch=$TRANSCLOSE_BATCH
```

and only converts the value with `parse_numeric` when the user passes `-B`:

```bash
-B|--transclose-batch) transclose_batch=$(parse_numeric $2) ; shift 2 ;;
```

So without `-B`, seqwish is called with `-B 10M`. In the seqwish bundled with our image
(v0.7.11-35-gaab5bee, in `ghcr.io/pangenome/pggb@sha256:44f3563c5c3e2032c293fe309eed178b754021b07963ca4857e4ae5efda86474`,
pggb commit 4225c6c), `10M` behaves exactly like `1000000`, and the log shows 1 Mb batches. The batched
transitive closure then loses merges across batch edges, so inputs longer than about 1 Mb come out
under-collapsed.

The seqwish step was rerun alone as `seqwish -s <input.fa> -p <alignments.wfmash.paf> -k <k> -B <value> -g out.gfa`,
with pggb's other seqwish arguments unchanged, on the PAF saved from the original pggb run.

**Evidence** (rerunning seqwish from the same image on the same saved wfmash alignments)

| seqwish `-B` | 17q21.31 graph (bp) | 22q11.2 graph (bp) |
|---|---:|---:|
| `10M` (what pggb passes by default) | 2,281,318 | 12,455,138 |
| `1000000` | 2,281,318 | |
| `2000000` | 1,849,589 | |
| `10000000` | 1,379,791 | |
| `30000000` | 1,379,791 | 4,366,871 |

The 22q11.2 input is the 2.9 Mb GRCh38 region (chr22:18.6-21.5 Mb) plus four HPRC haplotypes (HG00673 and HG00733). Every haplotype aligned end to end to the
reference at 99.8% identity, so the loss is in seqwish. A single 2.8 Mb reference-to-haplotype
alignment, induced alone, merged only reference positions 109,564 to 1,000,000; everything after the
first batch edge stayed unmerged. Our 1.2 Mb (17q21.31) and 2.9 Mb (22q11.2) region builds were
affected; 1 Mb chr21 builds at 5 and 40 haplotypes were not. We have not isolated the trigger.

**Cause**

seqwish reads `-B` as a plain integer and falls back to 1,000,000 without a message when that fails
(`src/main.rs`, lines 166-170, the same in the pinned commit aab5bee and in `master` on 2026-12-24):

```rust
let transclose_batch: u64 = matches
    .get_one::<String>("transclose-batch")
    .unwrap()
    .parse()
    .unwrap_or(1000000);
```

`10M` is not an integer, so every default pggb run gets 1 Mb batches. This fits the first two rows of the table, which are identical.

**Suggested fix**

In pggb:

```bash
transclose_batch=$(parse_numeric $TRANSCLOSE_BATCH)
```

or `TRANSCLOSE_BATCH=10000000`. Passing `-B 10M` or a plain number to pggb works around it today, because
pggb converts the value when the user gives it.

In seqwish (a separate issue at https://github.com/pangenome/seqwish/issues): stop with an error when `-B`
cannot be read, instead of using the default.

pggb's Dockerfile on `master` builds seqwish at aab5beeb8d734134dfb7cc0c44fc5a38cb580a4b (read on
2026-12-24), so current images are affected too. None of the 11 open seqwish issues has a title about this.

Full write-up: https://github.com/khoivd-dot/linear-scaling-pangenome-sv/blob/main/docs/tiers/TIER2.md
(section 1).
