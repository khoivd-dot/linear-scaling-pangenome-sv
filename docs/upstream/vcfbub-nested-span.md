# Draft upstream issue: `vcfbub -l 0` silently drops nested sites when the reference path loops

**Status: DRAFT for Khoa or the team to post to https://github.com/pangenome/vcfbub/issues. Not posted.**
This is a feature request, not a bug report: vcfbub does what its README says. A search of the vcfbub
tracker for "nested" returned no issues (2026-12-11).

---

**Title:** Option to pop a bubble by the reference span of its nested sites, not only by allele length

**What happens**

`vcfbub -l 0 -a LEN` (also what pggb runs for `-V REF:LEN`) keeps top-level sites and pops a bubble
only when one of its alleles is longer than LEN. In graphs of segmental duplications, the reference
path itself can revisit nodes. `vg deconstruct` then reports a top-level bubble whose alleles are
short but whose nested sites are spread over hundreds of kb of the reference. No allele exceeds LEN, so
the bubble is not popped, and `-l 0` removes every nested site. The failure needs LEN above the
parent's allele lengths: pggb's README example (`-V ref:1000`) would pop example 1's 20 kb parent. Nothing in the output says so; the VCF
just has far fewer records.

**Examples**

1. A PGGB graph of 17q21.31 (GRCh38 chr17:45.4-46.6 Mb, `-p 98 -s 10000 -k 47`, GRCh38 plus 4 HPRC
   haplotypes). The GRCh38 path revisits nodes over 11% of its length. One top-level bubble has a 20 kb
   reference allele at chr17:46.49 Mb and 990 nested sites spanning about 700 kb. With
   `vcfbub -l 0 -a 100000` all 990 are dropped and F1 against assembly-based truth falls to 0.468;
   with `-a 10000` the parent is popped, the nested sites are kept and F1 is 0.862.
2. HPRC release 2's PGGB VCF (p98-k311), 16p11.2 (chr16:28.2-30.5 Mb). Most SD variation sits inside
   large top-level bubbles (983 top-level records in the SDs). In-SD F1 is 0.819 with every record as
   released, and 0.255 after `vcfbub -l 0 -a 10000`; recall in the SDs falls to 0.15. We have not
   checked the nesting structure or reference revisits in this release graph, so this example shows
   the size of the loss, not that the same mechanism causes it.

**Request**

Either of these would make the failure visible or avoidable:

- an option to pop a site when the reference span of its nested sites (or of its snarl) exceeds a
  length, in addition to the allele-length rules (`-a`, `-r`);
- a warning when a kept top-level site has nested sites covering much more reference than its own
  reference allele.

A note in the README next to `-l 0` would also help: on graphs whose reference path loops, check the
record count against an unfiltered run.

Full write-ups:
https://github.com/khoivd-dot/linear-scaling-pangenome-sv/blob/main/docs/tiers/TIER3.md (calling trap) and
https://github.com/khoivd-dot/linear-scaling-pangenome-sv/blob/main/docs/frontier/FRONTIER_E2.md (released calls).
