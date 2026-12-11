# Next step after the realistic test: why short-read genotyping failed for most people (draft plan, 2026-12-11)

Status: **Khoa approved step 1a, then 1b if 1a does not explain the result (2026-12-11).** Step 1a is the workflow stage `frontier-diagnose` (`pipeline/benchmark/frontier/diagnose.sh`, `diagnose.py`). The realistic test (`FRONTIER_REALISTIC.md`) dropped the claim that path-walk panels genotype segmental duplications (SDs) better. Khoa chose to write that up first, then plan a fix to the PanGenie index as a separate, newly pre-registered experiment. This is that plan. An independent review of the first draft (2026-12-11) found wrong comparisons and costs; this version fixes them. The main change from the request: the data point to a per-person zygosity problem more than to the index, so the plan diagnoses first.

## What the realistic test leaves open

All numbers below are from `frontier_runs/frontier_realistic_combined.json`. Region-only runs were scored with truvari only, so comparisons with them use truvari.

1. **Eight of eleven people fail outside SDs, where the panel should hardly matter.** Outside-SD truvari recall is 0.91-0.93 and genotype concordance 0.97-0.98 for HG01109, HG02178 and NA20870, the same as the region-only runs. For the other eight, HG002 among them, recall is 0.62-0.76 and concordance 0.58-0.79. Panel ceilings outside SDs show no such split, and neither do CRAM batch or the share of reads recruited (0.78-0.87%).
2. **The failure is mostly zygosity.** Low concordance with moderate recall means PanGenie finds many of the variants but calls the wrong genotype. That points at something per person: PanGenie's coverage estimate or zygosity fit on recruited reads from a 605,573 bp index, the reads, or the truth.
3. **Flagging GRCh38-repeated k-mers did not help in the 7 people tested.** The post hoc arm flagged every candidate panel k-mer seen elsewhere in GRCh38 (481,878 k-mers); the median gain for those 7 people went from +0.042 to +0.038, with per-person changes of −0.057 to +0.033. That arm cannot flag k-mers that span neighbouring non-reference alleles, or paralog sequence GRCh38 lacks (a person's own paralog alleles, extra LCR22 copies, unplaced reads). An index that includes such sequence is untested. Outside SDs most k-mers are unique anyway, so no index change is likely to fix point 1.
4. **HG002 is a weak check on truth here.** Its GIAB BAM has about 55.6 million unplaced reads, which the shards include and which cut its recall in the held-out runs (`FRONTIER_HELDOUT.md`). The 1000 Genomes CRAMs have about 100,000 each.

Running a new confirmatory test on a setup that gets zygosity wrong for 8 of 11 people would test the setup again rather than the panels.

## Step 1: diagnose (no claim tested, no pre-registration)

**1a. Cheap checks first (one GitHub run, no streaming):**

- PanGenie's k-mer abundance peak (its coverage estimate, which sets the genotype model) and histogram. The realistic runs did not keep PanGenie's logs, so PanGenie is re-run on the recruited reads (arm C) for the 7 people whose shards from run 48653057192 still exist (until 2026-12-15); the 4 people of the first run have arm C scores but no peak. If the low group's peak is off, that likely explains point 2.
- Truth check without PanGenie: for the eight low-group people, compare the assembly truth outside SDs with the NYGC 30x calls from the same CRAMs (het/hom ratio, discordant genotypes). If the truth itself is off, the realistic test's low group is a truth problem.
- Arm A for all 11 people: reads the CRAM places in chr22:18.5-21.6 Mb (region slice, no streaming), same index and panels. This is close to, but not the same as, the earlier region-only setup (that used chr22:18-22 Mb and a chr22-only index).

**1b. Only if 1a does not settle it,** four people: HG00350 and HG00320 (low group), NA20870 and HG01109 (high group). HG002 stays out of the diagnosis so that it remains untouched for step 2. Each arm changes one thing:

| Arm | Reads given to PanGenie |
|---|---|
| A′ | Recruited reads that the CRAM aligns in the region (A minus the repeat-only reads recruitment drops) |
| B | Recruited reads aligned in the region or the 60 SD-partner intervals |
| C | All recruited reads (the realistic test as run) |

A to A′ shows what recruitment loses; A′ to B to C shows what extra reads do. B needs a change to `realistic_shard.sh`, which now writes FASTQ and loses alignment positions.

**Gate, fixed before 1a runs.** "Recovers" means outside-SD truvari genotype concordance of at least 0.95 for the standard panel. Outcomes:

- **Low-group logs or truth explain it:** fix the cause (coverage setting, truth construction) and rescore the realistic data as a labelled post hoc analysis. The realistic verdict stands.
- **A recovers and C does not:** the extra recruited reads are the cause. Go to step 2 with a read or index design that handles them.
- **A does not recover for the low group either:** those people's reads differ in a way earlier runs never tested. That is a data question, not a panel question; report it and stop the short-read line unless Khoa wants it chased.

Cost: 1a is about 11 × 2 PanGenie runs on region slices plus the log and truth checks, one GitHub run of 1-2 hours. 1b is 4 people × 3 arms × 2 panels = 24 PanGenie runs plus restreaming: these four people's shards took 253-1,073 seconds each, about 5 runner-hours in total, spread over parallel jobs. GitHub runners are free on this public repository. The 7 people's recruited reads from run 48653057192 are kept only until 2026-12-15 and have no alignment positions, so 1b restreams.

## Step 2: confirmatory test (only after the gate; pre-registered before any run)

- **New people.** The 11 realistic-test people become development data. Ten more HPRC release 2 samples with a 1000 Genomes 30x CRAM are drawn by the same seeded rule, excluding the 20 panel samples, these 11, and HG00673 and HG00733. Whether ten eligible samples remain has not been checked yet.
- **Same panels, scorer and kill rules** as `FRONTIER_REALISTIC.md`. HG002 is kept for criterion 3; it was in the realistic test but not in the step 1 diagnosis, and the pre-registration will say so.
- **Precondition on development data:** outside-SD truvari genotype concordance of at least 0.95 for the standard panel for every development person. If the fix cannot reach that, step 2 does not run.
- **Narrower claim if the fix pre-selects reads by alignment.** If the fix is "keep only reads aligned to the region and its partners", any claim from step 2 is about genotyping with alignment-selected reads. It does not revive the dropped whole-genome claim.
- **Genome-wide index if step 1 calls for it.** Full GRCh38 needs about 17 GB for jellyfish against 16 GB on a standard runner. PanGenie-index takes a jellyfish hash size (`-e`, default 3,000,000,000; PanGenie usage docs). Options: a smaller `-e`, a swap file on the runner, or a larger machine (DNAnexus would need Khoa's credentials and OK on cost).

## Not in this plan

- Re-running the realistic test with new settings and quoting it as the realistic result. Its verdict stands as written.
- Any change to the assembly-level results (E2 audit, path-walk detection, planted variants), which do not use short reads.
