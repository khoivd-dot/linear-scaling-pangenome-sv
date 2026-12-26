# How it works

The method, from genome assemblies to a scored graph. The short version is the [top-level README](../README.md), which also explains the [words used here](../README.md#words-used-here).

## Background

A pangenome graph stores the variation across many haplotypes in one data structure, instead of describing every genome as a list of differences from a single linear reference such as GRCh38. Linear comparisons collapse human diversity into one path, so structural variants are often missed or misrepresented in diverse or repetitive regions. A graph encodes divergent sequence as alternate nodes and paths, which captures large insertions, deletions and rearrangements directly.

This project builds on PGGB (the PanGenome Graph Builder). PGGB runs in three stages. It aligns all input haplotypes against each other to find homologous regions, induces a variation graph from those alignments by collapsing shared sequence into common nodes, and then smooths and normalizes the graph with partial-order alignment, so that locally linear regions are represented cleanly and true structural variation stays visible as bubbles. The output is one graph plus a path for each input haplotype, usable for variant calling, alignment and comparative analysis. The all-pairs alignment grows roughly quadratically (O(n²)) with the number of haplotypes, and alignment, induction and smoothing all run over the full length of the input, so cost also grows with region size. Large builds soon exceed the runtime and memory of typical compute infrastructure. The goal here is to get around that scaling as sample count and region length increase.

## Approach

The research question: can pangenome graphs be built in parallel chunks and stitched back together while preserving haplotype paths, topology, and variant representation compared to a monolithic build?

The monolithic build is split into smaller independent problems that run in parallel and are then reassembled. minimap2 maps the target interval onto each haplotype, the interval is cut into chunks with matching coordinates on every haplotype, PGGB builds a graph for each chunk in parallel, and the chunk graphs are stitched across their boundaries into one graph.

The stitched graph is validated against a monolithic PGGB graph built the standard way over the same interval and haplotypes. The checks cover topology, whether each haplotype path stays intact and contiguous across chunk boundaries, sequence content, and variant representation. For variants, both graphs are called and the callsets compared with truvari (precision, recall, F1). An assembly-based linear-reference SV callset against GRCh38 gives a second comparison point outside the graph pipeline.

## Pipeline flow

```mermaid
flowchart TD
    A["HPRC release 2 assemblies<br/>+ GRCh38"] --> B["Interval mapping<br/>pipeline/prepare/map_chromosome.py (minimap2)"]
    B --> C["Cut placement<br/>fixed windows, hotspots, random, SD-aware"]
    C --> D["Project each cut onto every haplotype<br/>pipeline/prepare/project_chunks.py"]
    B --> M["Monolithic PGGB<br/>pipeline/baseline/, scripts/run_pggb.py"]
    D --> P["Chunk PGGB, one job per chunk<br/>pipeline/parallel/, scripts/run_pggb.py"]
    P --> S["Stitch chunk graphs<br/>pipeline/merge/merge_graphs.py"]
    S --> V["Compare and score<br/>seams, paths, vg deconstruct + truvari,<br/>assembly truth, GIAB Q100"]
    M --> V
    V --> J["Result JSON<br/>docs/results/tier*.json, docs/results/tier4_runs/, docs/results/frontier_runs/"]
    J --> W["Web explorer and figures"]
```

Merge status: the overlap-aware stitch is on main (`pipeline/merge/merge_graphs.py`). `make demo` prints `Strategy: overlap_aware` and an EQUIVALENT 5-component graph. Disjoint union remains as a diagnostic strategy.

## Reading variants from the graph

The usual way is `vg deconstruct`, which writes one record for each place where the graph splits and joins again. Where near-identical copies share nodes, such a place can span hundreds of kilobases. Path-walk follows each haplotype's own path next to the reference path instead. The [path-walk guide](methods/PATHWALK_GUIDE.md) shows how to run it on your own graph and when not to, and [E1](frontier/FRONTIER_E1.md) describes the method.

## Methods of the pilot

The pilot used four haplotype-resolved assemblies from HPRC Release 2 and GRCh38, restricted to a 1 Mb smoke-test interval on chr21 (chr21:20,000,000–21,000,000). Each haplotype assembly has its own coordinate system, so minimap2 first aligns each haplotype to GRCh38 and projects the interval boundaries onto the haplotype's own sequence, dropping mappings below MAPQ 20 or query coverage 0.90. samtools-based interval extraction and a custom multi-FASTA builder then produce the per-haplotype sequence for the interval. From this input two graphs are built. The monolithic baseline runs PGGB once over the full interval and all haplotypes in Docker (the pinned image is pggb commit 4225c6c, not the v0.6.0 release). The parallel graph cuts the same interval into overlapping 400 kb windows (50 kb pairwise overlap), extracts each haplotype's sub-sequence per chunk under a parent-locus constraint that rejects chunks spanning contig boundaries or with ambiguous strand orientation, and runs PGGB on each chunk independently with identical parameters. Local synthetic runs and real HPRC runs are orchestrated the same way: a Makefile drives local execution, and a matching set of DNAnexus applets and shell scripts stages inputs and launches the chunked and baseline jobs in the cloud.

Chunk graphs are handled with an in-house GFA data model and parser that supports the full GFA1 structure (headers, segments, links, paths, and the official W-line walk format) with round-trip parsing, serialization and file I/O. Reassembly has two strategies. A namespace-safe disjoint union concatenates chunk graphs without merging shared content and serves as a diagnostic baseline. The overlap-aware stitch, the project's core methodological contribution, finds each haplotype's common subpath in a chunk pair's overlap and welds matching segment IDs across the boundary into one continuous graph; a boundary report records per-haplotype stitch success and base-level identity at each seam. On synthetic data, `make demo` yields an EQUIVALENT 5-component graph with 2/2 boundaries passing. On HPRC release 2 data (chr21:20–21 Mb, 5 haplotypes, zero-overlap chunks), every haplotype path matches the monolithic build and truvari F1 against the monolithic callset is about 0.998 ([Tier 1](tiers/TIER1_CONTROLS.md), [Tier 2](tiers/TIER2.md)). Variants are called from both graphs with vg deconstruct and compared with truvari; the linear-reference SV callset for the same haplotypes is made with dipcall. A pytest suite spanning the GFA model, chunking, merging, interval mapping, pipeline orchestration and the benchmark kits covers the pipeline, and results are exported as compact JSON for a Next.js/React/TypeScript dashboard.

<img src="pilot/methods-slide-1.png" width="800"><br>
<img src="pilot/methods-slide-2.png" width="800">
<img src="pilot/methods-slide-3.png" width="800"><br>

Full editable deck: [`docs/pilot/methods_results_slide.pptx`](pilot/methods_results_slide.pptx)

More: [methods](methods/METHODS.md), [code architecture](methods/ARCHITECTURE.md), [how results become website data](methods/STATIC_RESULTS_ARCHITECTURE.md).
