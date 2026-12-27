# Duplicated regions: is one standard vg command enough?

Status: **finished on 27 December 2026. The answer is open: no recommendation for or against the simpler command.** The rules below were written on 26 December 2026, before any of these panels was built, and have not changed since. The main test was being scored at that time, and nobody had read its result.

This is a trial on the three development regions and ten people that this project has used before. It changes nothing in the [main test](FRONTIER_DUPLICATED_REGIONS_SCORING.md) and supports no claim about other regions or people.

## Result

**Part 1, how much of the assemblies each panel keeps.** `-L 0.9` stops here, because it keeps 1.8 percentage points less than path-walk and 1.0 was the limit. The same command without `-L` goes on.

| Changed pieces kept | chr15 | chr16 | chr22 | All three | Goes on |
|---|---|---|---|---|---|
| `standard` | 93.6% | 97.1% | 97.9% | 97.16% | |
| `cluster` (`-L 0.9`) | 94.5% | 98.4% | 98.8% | 98.19% | no |
| `plain` | 95.1% | 99.8% | 99.7% | 99.16% | yes |
| `pathwalk_exact` | 100% | 100% | 100% | 100% | |

**Part 2, how well it genotypes ten people.** The scoring check passed in all three regions, no run failed, and no truth record left the score because of the new panel.

| F1 on duplicated bases, mean of ten people | chr15 | chr16 | chr22 | Mean |
|---|---|---|---|---|
| `standard` | 73.2 | 91.2 | 91.0 | 85.1 |
| `plain` | 74.1 | 91.6 | 93.2 | 86.3 |
| `pathwalk_exact` | 75.2 | 91.5 | 93.0 | 86.5 |
| `mc` (HPRC's route) | 75.8 | 90.9 | 93.3 | 86.7 |
| **`plain` minus `pathwalk_exact`** | **-1.09** | **+0.06** | **+0.25** | **-0.26** |

The mean is good enough, but chr15 is below the limit of -1.0 for a single region, by 0.09 points. **So rule 2 says open**, and by the [last section](#what-follows-from-each-answer) this project recommends neither for nor against it.

### Seen after the result

These readings were not planned. They are leads for a later test, not findings.

- **The loss in chr15 is larger than the mean over people suggests.** `plain` finds 72.0% of the true changes there and path-walk 83.0%, while `plain` makes fewer false calls (176 against 391). Counted over all ten people together, its F1 is 80.8 against 84.5. The mean over people looks milder because `plain` is ahead in exactly the five people with the fewest true changes there. In chr16 and chr22 the two find nearly the same.
- **Where it comes from: places where the panel has no site.** Path-walk's panel has 83 sites in chr15, in 13 groups, that overlap no site of `plain`. In chr16 there are 4 and in chr22 7. The more true changes lie in such places, the more a panel misses:

  | | True changes at a path-walk site where this panel has none | Changes found, less than path-walk |
  |---|---|---|
  | `plain`, chr15 | 12.6% | 11.0 points |
  | `plain`, chr16 | 0.2% | 0.2 points |
  | `plain`, chr22 | 0.7% | 0.1 points |
  | `standard`, chr15 | 14.1% | 11.8 points |
  | `standard`, chr16 | 2.4% | 1.7 points |
  | `standard`, chr22 | 4.7% | 4.8 points |

  The first column counts all true changes in duplicated bases, the second only those that were scored.
- **Why those sites are missing: probable cause, not checked site by site.** In some places `vg deconstruct` gives many haplotypes no genotype. If more than 20% of them have none at a site, this project's last step drops the site. That took 16 sites out of `plain`'s panel in chr15, 2 in chr16 and 1 in chr22, and none out of path-walk's. Whether these cover all of the places above, or whether `vg` or `vcfbub` never wrote some of them, is not known.
- **`plain` beat `standard` in all three regions**, by 1.15 points on average (95% interval over the ten people 0.73 to 1.57). The two commands differ only in `vcfwave`, which splits long alleles into small changes. But `standard` also loses more sites in this project's own last step: 37, 14 and 24, against 16, 2 and 1. So the gain may come from that 20% limit and not from the splitting itself. **This is no advice to leave out `vcfwave`.** It has not been tested on other regions or people.
- **How sure is the main comparison?** The 95% interval over the ten people is -1.55 to +1.02. `plain` could be up to about 1.5 points behind path-walk, or 1 point ahead.
- **Building the graphs again changed little.** `pathwalk_exact` moved by at most 0.04 points from the [scoring rehearsal](FRONTIER_DUPLICATED_REGIONS_SCORING.md) and `standard` by at most 0.49. `mc`, whose panel was the same file, did not move.

The trial took 6 hours and 15 minutes on one machine with 4 processors, about $1.60 (an estimate from the machine's price, not the bill). All totals are in [`region_cluster_development.json`](../results/region_cluster_development.json).

## Why

Path-walk is a program of its own. A user would rather run one command of a tool that they already have. A [2026 paper](FRONTIER_LITERATURE.md#findings-that-affect-the-design) reports, on simulated panels, that `vg deconstruct -L 0.9` without `vcfwave` recovers nearly all allele carriers. That was about carriers in a VCF. Whether such a panel also genotypes real people as well as path-walk is not known.

If it does, this project should say so and recommend the simpler command.

## Which panels

All are written from one new PGGB graph per region, with the settings and people of the [earlier panels](FRONTIER_DUPLICATED_REGIONS_PANELS.md), and all pass through the same last step (`heldout.py bubbles`). The earlier graphs were not saved.

| Name | From the graph to the panel |
|---|---|
| `standard` | `vg deconstruct -a`, `vcfbub -l 0 -a 10000`, `vcfwave -I 1000` |
| `cluster` | `vg deconstruct -a -L 0.9`, `vcfbub -l 0 -a 10000` |
| `plain` | `vg deconstruct -a`, `vcfbub -l 0 -a 10000` |
| `pathwalk_exact` | path-walk with `--exact` |

- `plain` is there to tell the two changes apart: leaving out `vcfwave`, and `-L 0.9`.
- `-L 0.9` treats alleles as the same if they share nearly all of their path through the graph. vg 1.71.0 calls it experimental. In a graph of invented sequences it wrote one of two alleles that differ by a single base in place of the other, and `vcfbub` then dropped the small site that still told them apart. **So I expect `cluster` to lose small changes in long sites, and it may well fail the first rule below.** `plain` does not have this fault.
- The paper also splits alleles by length afterwards. That needs its own program, so it is not one command, and it is not tried here.
- HPRC's route (`mc`) is genotyped too, with the panel that exists already.
- 0.9 is the only value tried.

## Rule 1: which panels are genotyped

Each export is compared with the assemblies on the same pieces, as [before](FRONTIER_DUPLICATED_REGIONS_PANELS.md). `cluster` or `plain` goes on only if both hold:

1. Over the three regions together, it keeps at most 1.0 percentage point fewer of the changed pieces than `pathwalk_exact`.
2. In no region does it keep fewer changed pieces than `standard`.

If neither goes on, the trial ends there and no reads are used. The answer is then that the command loses too much of the assemblies to replace path-walk.

## Rule 2: which difference counts

The ten people of the [genotyping test](FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md) are genotyped from the same reads with every panel. The scoring program is the repaired one of the main test, and it must pass its own check in all three regions first. If the check fails in one of them, there is no answer. The truth is the one from the scoring rehearsal: this project's own alignment of each person's assemblies. People with fewer than 20 truth records in a region do not count there, and a failed run counts as F1 0.

For each region, the mean F1 over people of the new panel minus that of `pathwalk_exact`:

| Answer | When |
|---|---|
| **as good here** | the mean of the three regions is −0.5 points or better, and no region is below −1.0 |
| **worse here** | the mean of the three regions is −1.0 points or worse |
| **open** | anything else |

**A panel must not gain from its own mistakes.** The scoring program leaves a stretch out for every panel as soon as it is too complex to compare in one of them. A new panel that is badly wrong somewhere could so remove that very place from its own score. Two things prevent this:

- Scoring runs once with `standard`, `pathwalk_exact` and `mc` alone, and once more for each new panel, with those three and the new one. So one new panel cannot change the score of the other. The first run decides which people count.
- For each person and region, the truth records of the first run that are gone in the run with the new panel are counted as missed by that panel. Path-walk keeps its score of the first run, and the rule is applied again. "As good here" stands only if it holds both times, otherwise the answer is "open". The number of records gone is published. If a person has more records with the new panel than without it, none count as gone, and the number gained is published too.

0.5 points is what the scoring rules allow two arms to differ when they are given the same haplotypes.

**How sure is such an answer?** Not very. With the spreads measured on these ten people (2.2 points between people, 0.6 between regions, normal distributions, 400,000 draws), the rule answers:

| Truly, against path-walk | as good here | worse here | open |
|---|---|---|---|
| equal | 62% | 3% | 35% |
| 0.5 points behind | 32% | 17% | 51% |
| 1 point behind | 9% | 50% | 41% |
| 2 points behind | 0% | 97% | 3% |

This is for one panel. Two are tried, so there are two chances of a lucky "as good here": if both are truly 1 point behind, it is up to about 18% instead of 9%. The second reading above is not part of the simulation. It can only make "as good here" rarer.

## What follows from each answer

- **As good here:** the command becomes a candidate for a test on new regions, with its own rules. The text for users may then say that it did as well on three development regions with ten people, and no more than that.
- **Worse here, or stopped by rule 1:** path-walk stays the recommendation for PGGB graphs, as far as the main test supports it. The page says what the command loses.
- **Open:** no recommendation either way.

The choice of `--exact` for the main test was [final](FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md#which-path-walk-goes-on-the-rule) and is not reopened. That page also said that no further setting of path-walk is tried on these reads. This trial keeps to that, because it changes only the vg route. But the same ten people and three regions are used again, which is one more reason why it is no evidence for a claim.

`standard`, `pathwalk_exact` and `mc` get scores on these people a second time, from new graphs for the first two. How far those move from the scores of the rehearsal is reported as well. It shows how much a result depends on building the graph again.

## Cost

One machine with 4 processors. The panels take about 40 minutes ($0.20). If rule 1 lets a panel through, the ten people take about 7 hours more, about $2 in all. Google deletes the machine after 11 hours, so it cannot cost more than $3.

The rules are in [`region_cluster.py`](../../pipeline/benchmark/frontier/region_screen/region_cluster.py). Graphs, panels, reads and calls stay in private storage. Only totals are published.
