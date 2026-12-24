# Gene benchmark: SMN without naming the gene (B06, B09)

Status: **draft for one of the options Khoa is choosing from on 24 December 2026.** If Khoa picks another option, this file is dropped. No SMN read, call or accuracy figure had been seen when it was written. The cutoffs are Claude's proposals.

## Why the question would change

The primary question asks for a variant on the correct gene copy. At SMN that cannot be answered with short reads and this readout: [no word of 31, 51 or 71 bases](FRONTIER_GENE_REFERENCE.md#which-short-words-tell-smn1-from-smn2) marks SMN1 or SMN2, so B+, C+ and D cannot place anything. A+ has words that seem to mark SMN2. In the assemblies the same kind of word misses the 90% limit, and A probably passes it because its export gives some copies the wrong name. That must not count in A's favour.

A weaker question stays open:

> Among verified small variants that a person carries on at least one SMN copy, how much does B+ change the share that is reported at all, compared with A+?

A result here says whether a variant is present somewhere in SMN1 or SMN2. It says nothing about which gene has it or on how many copies, and nothing about carrier status or disease.

## What is counted

**One unit** is one change at one place in the pair of genes. SMN1 and SMN2 are laid on each other, and a change on both genes, or on several copies, is one unit and counts once. The unit's list of genes is kept, so results are also shown for changes on one gene and on both.

**Left out, for the reference and for every arm:**

- Changes that touch a base where GRCh38 has different sequence in SMN1 and SMN2. One gene normally has there what would be a variant on the other, so "present somewhere" says nothing. c.840 is one of these places. This also removes what an arm reports only because it gave a panel copy the wrong name.
- Changes in the shared repeat mask, as before.

**Gene names are removed** from the calls of every arm before scoring, and the same change called on both genes becomes one claim. A+ gets neither credit nor blame for its names. A call without a gene carries one position, on the first gene whose panel has the change, so both homologous places are accepted for it, in every arm alike. The readout needs no new code for this.

**The denominator** is all units of a person, including those that no arm's panel has, those an arm did not call and those of a failed run. The estimate is the mean over people of the share found by B+ minus the share found by A+. People without a unit are left out of this mean and stay in the false-call count.

**A false call** is a claim whose change is absent from every copy of both genes. That is known only where the person's mask is open at that place on both genes and the number of copies is settled. All other extra claims are unverified and are printed as such.

**Judged claims** are the found and the false ones inside open masks. The error share is false / (found + false). Wrong copy and over-placed do not exist for this question. SMN could then say nothing about the harm of a wrong gene name.

## Three steps, each of which can stop SMN

### 1. How large a gain is possible, without a read

Written before the check ran and before any of its numbers were known. The script is [`either_gene.py`](../../pipeline/benchmark/frontier/gene_benchmark/either_gene.py).

An arm finds only changes that its own panel has. How much B+ could add can therefore be measured without opening a read:

1. The people are development people who are not in the panel, not a thresholds or test person and not related to any of them. At most ten qualify. The test people's reference stays sealed.
2. Their assembled gene copies are cut into read pairs without errors: 2 × 150 bases from fragments of 450, one every 20 bases. Each copy is then read 15 times, about as in a 30× genome.
3. The normal readout runs on these pairs with the exports of A, A-keep, B, C and D, on both builds, under the nine rules. The count of k-mers elsewhere in the genome is left out for every arm, because it was never made for A-keep.
4. For each person, the units found by B and not by A are counted, and the reverse, as shares of all the person's units. The same is done against A-keep. Only means over people are reported.

**The number needed.** B has to find at least 5% of a person's units that the other arm misses, as a mean over people and both builds. With 20 units per person that is one change per person. If the family simulation with the real number of units needs a larger gain at 59 families for 90% power, that larger number counts instead.

| Result | What follows |
|---|---|
| Enough against A and against A-keep, under the best of the nine rules for each | Possible. The option can be chosen, and steps 2 and 3 decide |
| Too few against either | **The option ends.** No study of this size could show that path-walk finds more |
| Fewer than five people have a unit | No verdict |

The check leans towards going on. The reads have no errors or gaps, nothing in them comes from elsewhere in the genome, the losses are not subtracted, and the best rule is taken after the fact. "Too few" is therefore a safe reason to stop. "Possible" does not show that real reads would find these changes.

The check may not be used to change an arm or a setting. It uses the reference of these people, so they are no longer fully unseen if a repair has to be tested later.

### 2. The readout rule

The [written steps](FRONTIER_GENE_ARMS.md#who-sets-the-thresholds) stay: nine rules, the four thresholds people, the first build, a mean error share of at most 5%, at least 60 judged claims in each of A+, B+ and C+, then the highest mean recovery, with the same ties. Recovery is now the share of units found.

The 60 may be out of reach. The thresholds people's reference has 121 changes when the genes are counted apart. It has 80 units under the rules above, all inside open masks: 55 on one gene and 25 on both. An arm without errors has to find three quarters of them to reach 60 judged claims. If no rule gets there, SMN is exploratory and the test people are not read. The 60 is not lowered.

### 3. The gate on the test people

The [nine checks](FRONTIER_GENE_PILOT_GATE.md#the-checks-on-the-test-people) and their cutoffs stay, with "found" in place of "on the correct copy". Three points differ:

- *Names of panel copies* are not used, so the check on unnamed copies falls away.
- *Unknown panel share* still needs its written cause before the test people are read, because A and B differ by 20 points. [The cause is written for both arms](FRONTIER_GENE_ARMS.md#what-the-exports-do-with-the-smn-genes).
- *Some gain* must hold against both A+ and A-keep+, as described next.

## How A-keep is read beside A

A+ is the published way of writing variants from the graph and stays the comparison. Its 10 kb limit is our setting, though, and it removes the site that shows a missing 28 kb gene. A then gives gene copies that do not exist and wrong bases in many others, so a gain over A+ may only measure that setting. A-keep is A without the limit. According to the B07 task, it now loses 2 of 71 assembled gene copies (2.8%) on both builds. That is within the 5% set for a fair comparison. It still has about 1,340 wrong bases in the gene windows, against about 60 in B.

A-keep+ is read with the same rule, people, builds and scorer as A+. It has no part in choosing the rule. The rule it would choose alone is reported, and if that differs, the test people are read with it as well.

| B+ minus A+ | B+ minus A-keep+ | In the pilot | In a final study |
|---|---|---|---|
| above zero | above zero | the check passes | a claim about path-walk needs the lower bound of both differences above the margin |
| above zero | zero or below | hold | "the 10 kb limit loses variants", and no claim for path-walk |
| zero or below | any | hold | no benefit claim |

Both differences have to pass, so neither needs a correction for testing twice. The remaining gap in unknown sequence between A-keep and B is 6.2 points and also needs its cause in writing. C+ is reported beside them: if it finds as much as B+, the plan prefers it because it needs no graph.

Panel copies that an arm lost count against it here too. Of the 80 gene windows, the readout drops 15 in B+ and 32 in C+ and none in A+. In 9 haplotypes one gene is really missing, so some of these are right. Step 1 shows what the rest costs.

## Can a study of this size show anything?

This is not known yet, and the signs are not good.

- At most 59 families are possible, and nobody is confirmed.
- With changes counted per gene and without bases that only match the other gene, the [simulation](FRONTIER_GENE_SCORING.md#third-result-smn-counts-2026-12-23) gave 5 points as the smallest gain that 50 or 59 families show with 90% power. Joining the genes leaves fewer units per person, so the smallest gain will be 5 points or more.
- Khoa kept the SMN question on the basis of 4 to 5 points. The gate sends it back if the number is above 5.

For step 1 the simulation runs again with the real number of units per person, counted in the 38 development people under the rules above (`either_gene.py units`, run by B02). The way the arms disagree still comes from 22q11.2, which makes the answer provisional. After step 3 it runs once more with the disagreement seen at SMN.

## What has to be built

If Khoa chooses this option: `score.py` and `check_results.py` each get their own version of the joining step, for this question only, and the gate in `calibrate.py` takes A-keep as a second comparison. B07 adds A-keep as an arm of the readout, with its k-mers checked against the whole genome. The matching rules stay. `either_gene.py` serves step 1 alone.
