# Gene benchmark: how the pilot will be read (B09, gate G2)

Written on 23 December 2026, before any pilot call existed. The cutoffs are Claude's proposals. Khoa has not approved them, and any later change gets a date and a reason here.

Changed the same day, still before any call was read: the check on lost panel copies now uses two shares instead of one. Arm A marks only single records as missing, so the first share alone would make it look more complete than it is. The cause of a gap must now also be written down before the test people are read.

The pilot tests four people per locus, on two graph builds. Four people cannot show that B+ is better than A+. The checks below therefore ask whether the comparison works at all: did everything finish, are there enough claims to judge, how many are wrong, how much is found, and does a second build give the same answer. How large the gain is decides nothing.

SMN and CYP2D6 are read separately, each with small variants on both of its genes. Terms are those of [FRONTIER_GENE_SCORING.md](FRONTIER_GENE_SCORING.md).

## Before the test people are read

The four thresholds people come first, with the [steps written for them](FRONTIER_GENE_ARMS.md#who-sets-the-thresholds).

| Result | What follows at that locus |
|---|---|
| A rule is chosen | The test people are read with it |
| No rule, and none of the nine has 60 judged claims in each of A+, B+ and C+ | **Exploratory.** There is too little evidence to judge errors |
| No rule, although at least one has enough claims | **Back to development.** The readout makes too many errors |

Without a rule the test people are not read, and B02 keeps their reference closed. They can then still serve once, after a repair. The minimum of 60 and the 5% are not changed after the calls are seen.

**CYP2D6: a rule was chosen on 23 December 2026**, before any test person was read. It is `k51m3`: k-mers of 51 bases and at least 3 molecules. A+ alone would also choose `k51m3`, B+ and C+ alone `k51m4`, so the test people are read with both. All nine rules passed the error limit. Under `k51m3` the arms have 76, 77 and 81 judged claims (A+, B+, C+), of which 0, 0 and 2 are wrong. The [counts for every rule](../results/gene_benchmark/readout_rule_cyp2d6.json) are not an accuracy result: these four people chose the rule, and their masks are only partly open, so the errors were judged on fewer than four people.

## The checks on the test people

`calibrate.py gate` computes them. Values are means over the two builds unless stated otherwise.

| Check | Passes when | Otherwise | Why this cutoff |
|---|---|---|---|
| Every cell finished | each person, arm and build has a result for A+, B+ and C+ | Back to development | A failed run is not a missing person. It may be repeated once with the same code and input, and both attempts are reported |
| Enough claims | A+ and B+ each have at least 60 judged claims on each build | Exploratory | The same minimum as for the rule. The two error checks are then not judged |
| Errors | at most 10% of the judged claims of A+, and of B+, are wrong | Back to development | With 60 to 110 independent claims, a true rate of 5% fails 1 to 3% of the time, and one of 15% fails 82 to 91% |
| Added errors | the error share of B+ is at most 5 points above that of A+ | Back to development | The same ceiling as for the harm limits |
| Recovery | A+ or B+ finds at least half of the present variants on the correct copy, as a mean over people | Back to development | Below that, the comparison is about a minority of the variants |
| Everyone gets an answer | each person has at least one variant on the correct copy, in A+ or B+ | Back to development | A kind of person for whom the readout never works would otherwise hide in the mean |
| Equal loss of panel copies | the part of the panel's gene copies that the readout must treat as unknown differs by at most 5 points between A and B, in both shares and on both builds | Back to development, see below | A gap as large as the gain the study could show may produce that gain by itself |
| Stable over builds | the mean change in B+ minus A+ from one build to the other is at most 5 points | Back to development | Above that, one graph is not enough, and a rule for combining builds has to be written first |
| Some gain | B+ minus A+ is above zero, as a mean over people and builds | Hold | See below |

If several checks fail, all of them are reported and the strictest outcome counts: back to development, then exploratory, then hold.

**Panel copies lost by one arm.** Path-walk does not compare a haplotype outside its main strand, so B may lose many SMN copies there. The readout treats those parts as unknown. Deconstruction leaves other parts open.

`locus_pilot.py unknown` gives two shares for each arm and build, both reported. The plain share counts the bases the readout itself treats as unknown. The joined share also counts what lies between neighbouring records that are both missing, because A marks records and B marks stretches. The first may understate A's loss, the second may overstate it.

A difference above 5 points, in either share, on either build and in either direction, stops the locus. The numbers depend on the graph exports alone, so they are known before the test people are read, and the cause has to be written down before then as well:

- If it is a fault in the code, the test people are not read. The repaired export becomes a new version of that arm and needs a new pilot.
- If it is how the method normally works, the locus may go on. The loss is then a real part of the comparison and is reported beside every result, with the written cause. One example is a haplotype that truly lacks SMN2, which one arm may write as a deletion and the other as missing.
- If nobody can name the cause, the locus goes back to development and the test people are not read either.

**Added on 23 December 2026, after the shares of the first SMN build were known and before any call was read.** The numbers come from the B07 task and were not recomputed here. On that build the plain share is 0.02% for A and 20.0% for B, so the check stops SMN until the cause is written. At CYP2D6 it is 0 for both arms on both builds. The cutoff stays as it was. Three things are added:

1. The written cause has to explain both arms. Of the 80 gene windows (40 haplotypes, two genes), B drops 15. In 9 of them the haplotype really has one gene copy, so B is right there, and A is wrong because it gives two. A low share is therefore no sign that an arm is correct.
2. Three totals are printed beside the shares for each arm and set no cutoff: gene windows given minus copies assembled, wrong known bases per window, and the part of the share where the haplotype truly has one copy. If those true absences counted as known, B would be at about 8.7%, which is still more than 5 points from A.
3. A difference may also come from a setting that this project chose. Arm A's export removes every site with an allele longer than 10 kb (`vcfbub -a 10000`), so it may be unable to show that a 28 kb gene is missing. Whether this is the reason at SMN is being checked. If it is, arm A stays as it is, because it is the published comparison, and the locus may go on. B+ minus A+ is then also reported against a version of A that keeps those deletions. If it is above zero against A and not against that version, the locus is on hold.

**Gene names in the panel, added on 23 December 2026 before any SMN call existed.** The B07 task found that at SMN the readout and the reference often gave one panel copy different names: the readout went by the GRCh38 window, the reference by the 10 kb after the gene. The readout will use the reference's rule, read from each arm's own export. A copy that the rule cannot name marks neither gene, so an arm that leaves more of that stretch open may recover less. If the unnamed share of the panel copies differs by more than 5 points between A and B on either build, that is a gap like the one above and needs its cause in writing before the test people are read. The shares of unknown sequence stay as defined, by GRCh38 window.

**A gain of zero or below.** The normal approximation used for the study size puts the standard error of a four-person mean near 3 points, and probably too low. With a true gain of 5 points, four people would still show zero or less about 5% of the time; with 2.9 points, about 17%. Zero or less is therefore a warning and no proof. The locus is on hold until Khoa chooses to keep the question, change it or call it exploratory. Results on test people are not used to look for a setting that turns the sign.

A gain above zero is no proof either. It passes this check and is reported with all four people's wins, losses and ties. No interval is given.

If the thresholds step names different rules for the arms, the joint rule decides. The checks are also run with the other rules. If B+ minus A+ is above zero under one and not under another, the gain depends on the setting and the locus is on hold.

## Result at CYP2D6

Read on 23 December 2026, on four test people, after their calls had been checksummed. **Every check passed, so the outcome is "go on".** Four people cannot show a gain, and the reference comes from the same kind of assembly as the panel, so none of this is an accuracy result.

| Joint rule `k51m3`, each build | A+ | B+ | C+ |
|---|---|---|---|
| Judged claims | 166 | 167 | 175 |
| Wrong among them | 0 | 0 | 4 |
| Mean recovery on the correct copy | 88.7% | 89.3% | 91.5% |

- **Finished:** all cells. **Copies treated as unknown:** none in any arm.
- **B+ minus A+:** 0.6 points, which is one variant out of 185. With `k51m4` it is 1.1 points, or two variants. Nobody had a loss.
- **The two builds gave the same calls in every arm.** The graph files differ, but the exports held the same changes. The check passed, yet it gives no estimate of rerun noise, and this zero fills in no margin. C+ uses no graph, so for it the check tests nothing.

**The lead of C+ came from the scorer.** One short stretch of CYP2D7 can be written in several equal ways. The reference, the graph arms and C+ each used another one, and all of them spell the same sequence. The scorer gave the graph arms no credit there and C+ part of it, with a false call. [The matching rule](FRONTIER_GENE_SCORING.md#matching) was changed for that, for every arm alike. Scored again, no arm has a wrong claim, recovery is 93.1%, 93.7% and 93.7%, B+ and C+ are equal, and B+ minus A+ stays at 0.6 points. The checks still all pass, and the choice of the readout rule stays the same. The table keeps the result by the rules written beforehand. The [totals](../results/gene_benchmark/pilot_gate_cyp2d6.json) hold both.

**What this means for the study.** "Go on" says that the comparison works at CYP2D6. It gives little reason to expect a benefit there: the graph arms disagree on one or two variants in 185, the difference is near or below the smallest margin proposed (1 point), and direct alignment does as well as B+. Claude's advice is to keep CYP2D6 descriptive and not to register a benefit claim for it. Khoa decides that.

## SMN: stopped before any person was read

Recorded on 24 December 2026. With the panel copies named by the reference's rule, no k-mer of 31, 51 or 71 bases marks SMN1 or SMN2 in B+, C+ or D, on either build. The [count on 183 assembled copies](FRONTIER_GENE_REFERENCE.md#which-short-words-tell-smn1-from-smn2) agrees, so the cause is the genes and not an export. A+ has such k-mers for SMN2 only, probably because its export gives some copies the wrong name. The readout can place nothing in B+ and C+, their recovery on the correct copy would be zero, and the thresholds and test people are therefore not read. The test people's reference stays sealed.

A looser marker rule was considered, and B06 fixed its limits before seeing the count on the assemblies: a marker in at least 90% of its own gene's copies and at most 5% of the other's, for both genes, with half of each gene within 500 bases of one. No k-mer meets the first condition, so there is no looser rule either. On 24 December 2026 Khoa chose to keep the question and to use long reads. That needs a new design and a new pilot, and nothing in this file applies to it by itself.

## What each outcome means

| Outcome | What it allows |
|---|---|
| **Go on** | The locus may be written into a protocol for Khoa to approve. It opens no final case |
| **Hold** | Nothing is frozen until Khoa decides |
| **Exploratory** | Results may be described and compared, with no claim of added value |
| **Back to development** | The cause is found and repaired on development people. The test people have then been seen and cannot test the repair. B02 finds 38 people who qualify for the pilot, and 28 are in it, so at most 10 are left |

## What gate G2 still needs after "go on"

1. Khoa's approval of the margins and limits in [FRONTIER_GENE_DECISIONS.csv](FRONTIER_GENE_DECISIONS.csv). The pilot's rerun noise comes from four families and fills in none of them.
2. A study size that is still worthwhile. The family simulation is run again with the way the arms disagree at this locus. If the smallest gain that the confirmed families can show is above 5 points, the question goes back to Khoa, who kept it on the basis of 4 to 5.
3. Confirmed eligible families. So far nobody is confirmed; at most 59 people are possible for SMN and 132 for CYP2D6.
4. A reference independent of the reads that the arms use. The pilot's is not.
5. Both reviewers passing control packets made from real reads. Their results are labelled "AI-reviewed".
6. A signed registration (B10).

B+ against C+ is reported at both loci and decides nothing here. If C+ does as well, the plan prefers it, because it is simpler. A claim that they are equal needs its own margin, which is not set.
