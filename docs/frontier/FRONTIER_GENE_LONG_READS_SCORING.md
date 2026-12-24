# Gene benchmark: scoring, study size and pilot rules for SMN with long reads (B06, B09)

Status: **closed on 24 December 2026, before any long read was opened. Khoa followed the recommendation below: path-walk is not tested at SMN. Khoa also asked for a study of long reads alone, whose rules are in [FRONTIER_SMN_LONG_READS_ALONE.md](FRONTIER_SMN_LONG_READS_ALONE.md).** Khoa chose that day to keep the SMN question and move it to long reads, because [short reads cannot tell SMN1 from SMN2](FRONTIER_GENE_PILOT_GATE.md#smn-stopped-before-any-person-was-read). The cutoffs are Claude's proposals. B07 describes [how the arms would work](FRONTIER_GENE_LONG_READS_ARMS.md), B02 [which reads exist](FRONTIER_GENE_LONG_READS_DATA.md). No paid run on long reads starts before Khoa has approved the design and its cost.

**Recommendation: do not run B+ against A+ at SMN with long reads.** The best public reads are long enough to name the gene by themselves. In B07's count B can then place at most 0.8% of a person's changes that A cannot. That is below the 1-point margin, so no number of people could show a gain. [The numbers](#recommendation-after-b07s-count) are below. The rules that lead to this answer were merged before the count was seen.

**The number of people is not the obstacle.** Khoa kept SMN because 50 to 59 families could show a gain of 4 to 5 points. With long reads that were not used to build the reference, 31 to 36 people are possible. By a normal approximation they could show 4.4 to 5.1 points if long reads can place every change.

*Corrected on 24 December 2026.* The first version said at most 24 people and concluded that the basis no longer holds. B02 then found that HPRC has sequenced most of its people again with newer nanopore reads (R10.4.1), which its Release 2 assemblies do not contain.

## The question

It stays as it was: among verified small variants whose gene is known, how much does B+ change the share found on the correct gene compared with A+? Units, denominator, masks and copy classes stay those of [FRONTIER_GENE_SCORING.md](FRONTIER_GENE_SCORING.md). A change that no read can place stays in the denominator and counts as not found.

## Is B+ against A+ still the right comparison?

*Written before the count.* Perhaps not. With short reads the panel had to say which gene a read came from. A long molecule that covers a variant and enough of the 10 kb after the gene names the gene by itself. The graph could then still help in two ways: with its list of known changes, and by naming molecules that stop short of that stretch. C+ has a panel too, so what is left for B+ against A+ is only the difference between two exports of one graph.

Two things follow, whatever B07 finds:

1. **An arm without a panel is added.** It reads the same molecules with the same naming rule and calls variants from them directly. Without it nobody could tell whether any panel is of use.
2. **The largest possible gain is known before reads are opened.** B+ cannot gain more than the share of changes that B places on the right gene and A does not. B07 counts this on the panel's assemblies, cut into molecules, with each person's own copies left out of the panel.

| What the count shows | What I propose to Khoa |
|---|---|
| B finds enough that A misses (see the smallest gain below), and more than the arm without a panel | Keep B+ minus A+ as the main comparison |
| A and B hardly differ, but the panel arms find more than the arm without a panel | Ask instead what a panel adds. That is a new main question and Khoa's decision |
| No arm differs enough from the others | No comparison. Describe what long reads can do at SMN and stop there |

**What an arm may report**, fixed before B07's count was seen. The count has two versions. In the plain one, an arm may report any change that its molecules show. In the other, it may report only changes that its own panel has.

- The main result uses the plain version, because a real long-read caller works that way.
- The check for room below takes the larger gain of the two, so that stopping is safe.
- If only the second version leaves room, B's advantage comes from the restriction itself. B+ against A+ is then not the main comparison.

## Recommendation after B07's count

B07 cut the assembled SMN copies of 20 development people into invented molecules and counted what each arm can place ([method and limits](FRONTIER_GENE_LONG_READS_ARMS.md#how-the-count-was-made-and-its-limits), [totals](../results/gene_benchmark/molecule_reach.json)). I recomputed the figures below from the totals. Each one is the most favourable for B over both graph builds, both error rates and the three margins for a panel's name.

The case that decides is N50 100 kb. The R10.4.1 reads have about the same lengths and twice the depth. The case for 60 kb gives the same answer, so it does not depend on the exact lengths.

| Reads | B places, A does not | The same, if an arm may report only changes in its panel | B minus A, net | B places, no panel does not | Smallest gain that can be shown |
|---|---|---|---|---|---|
| N50 100 kb | 0.02% | 0.78% | 0.0 | 0.02% | 2.7 to 2.9 points with 33 people, 2.1 to 2.3 with 59 |
| N50 60 kb | 0.16% | 0.84% | 0.1 | 1.0% | the same |
| N50 30 kb | 3.1% | 3.3% | 2.0 | 15% | 2.3 to 3.0 points with 59 people |
| N50 15 kb | 17.9% | 17.3% | 11.2 | 62% | not worked out |

The last column is more generous to B than the [size table](#what-a-study-could-show). It uses the share on which A and B disagree in this count instead of the 12% from 22q11.2.

**The third row of the table above applies: no arm differs enough from the others.**

- **With the best reads there is no room.** The largest possible gain is below the margin of 1 point. The check "room for a gain" fails, so the pilot does not start.
- **A panel adds nothing there either.** The arm without one places 99.98% of the changes. "What does a panel add" is therefore no better question for these reads.
- **Shorter reads do not rescue the comparison.** At N50 30 kb the net gain is at most 2.0 points, less than even 59 people could show, and only 8 candidates have reads of that kind from the 1000 Genomes ONT consortium. At N50 15 kb the result depends on a setting: B is between 11 points ahead and 8 behind. Against A without the 10 kb limit B is at most 2.4 points ahead, and direct alignment (C) is ahead of B at every setting. The gate would probably put such a result on hold.

**One difference between A and B remains, in wrong names.** At N50 100 kb and a margin of 3 differences, three or more molecules carry a wrong name at 14% to 15% of the changes with A's panel, at 4% to 6% without the 10 kb limit, and at 2% to 3% with B's or C's. Without a panel this never happened. A panel can thus only do harm with these reads, and the remedy is to leave it out. I noticed this after the count, so it is an observation and not a new main question.

**What I propose to Khoa:**

1. End the comparison of path-walk with vg at SMN, and report why: short reads cannot tell the genes apart, and long reads do not need the graph to do it.
2. Do not pay for a descriptive long-read study of SMN as part of this benchmark. It would have one arm and say nothing about path-walk. It is worth doing only if Khoa wants to know for its own sake how well public long reads call variants in SMN1 and SMN2.
3. Keep the reference of the SMN test people sealed. The rules below stay in the file in case better reasons for a pilot turn up.

This count shows what a read can place. It does not show how well a program calls variants in it. That would not change the answer, because all arms would use the same molecules and the same caller, and nearly all molecules would have the same names.

## What changes in the scoring

| Topic | Short reads | Long reads |
|---|---|---|
| Naming the gene | from the panel's k-mers | from the molecule, by the reference's rule where it covers enough of the 10 kb after the gene |
| What "correct gene" shows | the panel's names agree with the reference | the variant and that stretch lie on one molecule. The rule itself is the reference's own and is not tested by this |
| Molecule without a name | the change is reported without a gene | the same, class `unassigned`. It never counts as a wrong gene and never as found on the correct one |
| Phase | none | known inside a block of linked molecules, unknown between blocks |
| Evidence | read pairs | molecules. All alignments of one molecule count once |
| Typical errors | few, mostly wrong bases | more, mostly insertions and deletions in runs of one base |
| Number of copies with the change | from depth | from molecules, or from separate copies where they can be told apart. It stays a secondary result |

**Two changes to `match.py` were needed before such a call is scored.** They were made on 24 December 2026 for the study of long reads alone. Both concern a method that reports phase in several blocks, which no arm did so far.

- Two records in different blocks counted as lying on different haplotypes, so they could never be matched together. The truth is that nobody knows. They are now treated like records without phase.
- The same change reported in two blocks counted as two copies. The number of copies is now left open.

**Single bases and small insertions or deletions** are always shown separately. Both count in the main result. If no readout rule passes the error limit with both, but one passes with single bases alone, the main result is limited to single bases. That is decided on the thresholds people only, before a test person is read, and is written in the result. Of the 121 changes in the thresholds people's reference, 110 are single bases.

**The reads must not have built the reference.** An arm that reads the molecules an assembly was made from is tested on the data behind the answer, and an error in them would count as a correct call. Reads that went into the HPRC Release 2 assemblies may therefore be used to test the software and to measure cost. They may not choose a threshold, pass a check or support a result. HPRC's newer R10.4.1 reads are other molecules of the same people and can be used, if B02 confirms it for each person.

**Corrected reads need care.** Read correction compares a read with similar reads. At SMN these can come from the other gene, so correction could change the bases that name the gene. The arms use uncorrected reads, unless B07 has first measured that correction does no harm there.

## What a study could show

The table gives the smallest gain that a study shows with 90% power, in points of all changes a person has. It uses the number of changes in 38 development people, a margin of 1 point, and the share of changes on which the arms disagree at 22q11.2 (12%).

| People | Who they are | All changes | Without changes that only match the other gene |
|---|---|---|---|
| 31 | R10.4.1 reads, both haplotypes anchored at 100 kb | 4.7 | 5.1 |
| 33 | the same at 20 kb | 4.6 | 5.0 |
| 36 | the same at 5 kb | 4.4 | 4.8 |
| 39 | with the 1000 Genomes ONT consortium, 20 kb | 4.3 | 4.7 |
| 42 | the same at 5 kb | 4.2 | 4.5 |
| 45 | with the Vienna set as well, 20 kb | 4.1 | 4.4 |
| 49 | the same at 5 kb | 3.9 | 4.3 |
| 59 | every SMN candidate at 5 kb, for comparison | 3.7 | 4.0 |

**The main case is the R10.4.1 group alone, 31 to 36 people.** The other sets have very different depth and read length. Mixing them needs a rule of its own, and it lowers the number by half a point at most.

A gain of 5 points needs 27 or 33 people, a gain of 4 points 47 or 59. This is a normal approximation. At 59 people it agrees with the [simulation](FRONTIER_GENE_SCORING.md#third-result-smn-counts-2026-12-23), which gave 4 and 5 in whole points. For 31 to 36 people a small-sample correction adds 0.1 points. All these people still have to be confirmed as eligible, and nobody is so far. The simulation has to be run for the real number of people before anything is registered.

Three things can move these numbers:

- **Not every change can be placed.** If reads can place half of them, all of the gain has to come from that half. With 33 people the arms would then have to differ by 7.0 to 7.6 points among the changes that can be placed.
- **The arms may disagree less than at 22q11.2.** Fewer people are then needed for the same gain, but the gain gets smaller too, because it can never exceed the share on which they disagree. At CYP2D6 with short reads B+ and A+ differed on one variant in 185. A true difference that small cannot be shown with any number of people available here, whatever the reads.
- **Fewer people than possible.** Everyone who drops out during the checks raises the smallest gain.

## Rules for a new development pilot

*Written before the count, for the comparison that is now closed.* The study of long reads alone uses the parts on people and on the readout rule.

### Who takes part

1. **Everyone needs independent long reads**, chosen from published read length and depth by a limit that B02 and B07 write down before any read is opened. A person is never left out after a call was seen.
2. **The four test people can serve again at SMN.** No SMN read of theirs was opened, no call exists and their SMN reference has stayed sealed. Known about them are their group (routine or difficult), their share in totals over 38 people, and their CYP2D6 results.
3. **The four thresholds people can serve again as thresholds people.** Their SMN reference is open, but no SMN call was ever made for them.
4. Someone without such reads is replaced from the other development people outside the panel, in the order of the same keyed digest and from the same group. A place that cannot be filled stays empty and is reported.
5. No candidate for the final study takes part.

With fewer than four test people the pilot can only be exploratory.

### Before a read is opened

All of these come from B07's count on assemblies, with read lengths mixed as in the real read sets, and from metadata. If one fails, the pilot does not start.

| Check | Passes when | Why |
|---|---|---|
| Changes that can be placed | at least 50% of a person's changes, as a mean, in A+ and in B+ | The gate asks for 50% found, and real reads do no better than this count |
| Enough claims | the thresholds people's changes times that share give at least 60 | With 121 changes, 50% is just enough. More people are the way out, not a lower number |
| Wrong names | at most 5% of the named molecules get the wrong gene | This is the error limit of the readout rule |
| Room for a gain | the share that B places and A does not, in the version where it is larger, is at least the smallest gain for the people available | Otherwise the result is known in advance. Khoa can still choose a descriptive pilot |
| Cost | Khoa has approved a ceiling for it | |

### The readout rule

B07 lists at most nine settings before a read is opened, the same for every arm. The thresholds people choose one by the [written steps](FRONTIER_GENE_ARMS.md#who-sets-the-thresholds): at least 60 judged claims in each arm, a mean error share of at most 5%, then the highest mean recovery. Ties within 2 points go to the setting that asks for more evidence. The arm without a panel takes part in the choice like the others. If no setting passes, the test people are not read.

### The gate on the test people

The [nine checks and their cutoffs](FRONTIER_GENE_PILOT_GATE.md#the-checks-on-the-test-people) stay. Three additions:

- **Against A without the 10 kb limit (A-keep).** A+ stays the comparison. A gain over A+ that disappears against A-keep puts the locus on hold, because it would come from a setting of ours.
- **Against the arm without a panel.** If that arm finds as much as B+ or more, the locus is on hold. The panel then adds nothing.
- **Rerun noise** is still measured with the second graph build. The arm without a panel uses no graph and has none.

Four people cannot show a gain. "Go on" means that the comparison works, and it opens no final case.

## Still open

Nothing for the comparison. For the study of long reads alone, B02 confirms who is eligible, and someone has to read the page with HPRC's terms of use.
