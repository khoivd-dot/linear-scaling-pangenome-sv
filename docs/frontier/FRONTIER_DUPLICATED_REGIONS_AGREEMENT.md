# Duplicated regions: is a change that two methods report more reliable?

Status: **rules, written on 28 December 2026 before anything was counted.** B06 reviewed them, and five points were made clearer before the count. No answer of the two methods has been compared in these people and regions.

[ctyper](FRONTIER_DUPLICATED_REGIONS_TOOLS.md#ctyper) and path-walk's panel read by PanGenie make a similar number of mistakes in duplicated genes. They work differently: ctyper names a whole known allele for each gene copy, and PanGenie chooses at every site of the panel. If their mistakes are different ones, a change that both report should seldom be wrong, and the rest could be marked "cannot tell". This page asks two things:

- How often is a change wrong when both methods report it, on the same gene copy?
- How many changes are left without an answer?

**A lower share of wrong findings alone proves little.** Any method gets there by answering less often, for example with a stricter quality limit. So the pair is compared with each method alone at a limit where it finds just as many true changes. That needs only one method to run.

## What can be said with nine people

**No new reads are needed.** The answers exist, and what is missing is ctyper's changes in these regions and the comparison.

| | |
|---|---|
| People | nine of the ten development people. The tenth is in ctyper's database |
| Regions | the 21 of the [trial of smaller sites](FRONTIER_DUPLICATED_REGIONS_SITES.md), the only ones where path-walk's panel with its repair has genotypes of these people |
| Genes | those that lie whole in a window and that ctyper covers: 90 genes in 20 regions. In `chr1:207504629-207718405` ctyper covers none |
| Path-walk | version B of that trial, read by PanGenie, without its second file of long calls |
| ctyper | the whole answers of the [rehearsal](FRONTIER_DUPLICATED_REGIONS_TOOLS.md#ctyper), which hold all genes. They are turned into changes on GRCh38 with the same program as in the main test |

- **There are enough changes, but few regions.** The genes differ more than the people do, so the result needs an interval over the regions too.
- **It speaks for these regions only.** They were picked because the repair changes path-walk's panel there. Several are hard for it.
- **One gene is known to suffer from the conversion.** ctyper's answers count only where GRCh38's own alleles lie. In *ACTR3C* that leaves 35% of the gene without an answer, although people's alleles reach further. The program stays as it was in the main test.
- **The two methods are less independent than they look.** Both read the same reads, and both know sequences of the Human Pangenome Reference Consortium. Where copies have exchanged sequence, both name a copy by its sequence and the truth names it by its place. They can then be wrong together.
- **The 25 people of the main test stay out,** also for choosing anything. Their [results for each method alone](FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md#ctyper) were known when this was written. No limit below was taken from them.

## What others found

I looked for papers that combine callers in duplicated genes. This was a short search and may have missed some.

- **At *CYP2D6* agreement between programs is already used.** One study tested four programs on 70 reference samples. The best one alone agreed with the reference in 97.0% of its calls and called 95.7% of the samples. Two agreeing programs reached 98.5% at the same call rate, three reached 98.4% and called 91.4% ([Halman et al. 2024](https://doi.org/10.1111/cts.13911)). So the best program alone was nearly as good.
- **What is lost can be the interesting part.** In 1,850 people from Singapore, at least two of three programs agreed in 1,487. Of the samples without agreement, 90.4% held structural variants or possibly new alleles ([Maulana et al. 2024](https://doi.org/10.1038/s41598-024-67691-6)). That study had no truth to compare with.
- **In exomes, agreement helped less for insertions and deletions.** 99.1% of the single-base changes that pipelines shared were confirmed, but 78.1% of the shared insertions and deletions ([O'Rawe et al. 2013](https://doi.org/10.1186/gm432), abstract only). Shared changes were still confirmed more often than those of one pipeline.
- **Agreement favours easy places.** Benchmarks built from agreeing short-read callers leave out segmental duplications, because "different variant callers fail to reach consensus there" ([Li et al. 2018](https://doi.org/10.1038/s41592-018-0054-7)).

I found no paper that measures how often two agreeing methods are wrong about the copy in duplicated genes.

## What "the same answer" is

Everything is counted as in the [gene table](FRONTIER_DUPLICATED_REGIONS_SCORING.md): changes under 50 bases, in genes, on the bases where the person's truth can be judged. Both methods' changes first get the same spelling and are moved to their leftmost place.

Path-walk's findings in a gene fall into four groups:

| Group | ctyper's answer |
|---|---|
| **1. Same change, same copy** | reports the same bases at the same place of the same gene copy |
| 2. Same change, copy differs or open | reports the change only at the matching place of another copy, or can't say on which copy because it named three or more alleles |
| 3. Contradicted | names two or more alleles there, and none has the change on any copy |
| 4. No answer | names no allele or only one there, and doesn't report the change |

- **Group 1 is the combined answer.** Nothing else counts as reported.
- **The number of chromosomes doesn't have to agree.** How often it does is given beside the result.
- **The combined answer is judged like the answer of one more method,** with the program and the rules of the gene table. In the table of the four groups a finding is right or wrong as path-walk's finding.
- **"Cannot tell"** is a true change that the combined answer doesn't report, but at least one of the two methods does or gives no answer there. If both answer and neither reports it, it is missed.
- **No quality limit is set for the combined answer.** Agreement takes the place of the limit, and nothing can be tuned.

## The rule

The combined answer is **worth a test on new people** only if all four hold:

1. **It has at least a third fewer wrong findings than either method alone at the same number of true changes found.** "Found" means on the right copy. Each method's quality limit is raised until it finds as many as the combined answer. Between two limits of the list the counts are mixed in proportion. A method that still finds more at the strictest limit is taken there, and the result names the limits used for each method. The share of wrong findings has to be at most two thirds of the lower of the two methods' shares.
2. **It keeps at least nine tenths** of the true changes that path-walk finds with its usual limit of 10.
3. **The gain does not hang on a few people or regions.** The difference in the share of wrong findings to the better method in part 1 has a 95% interval above zero twice: once with each person left out in turn, and once with each region left out in turn (jackknife). The limits of part 1 are worked out anew each time. Which method is the better one is decided once, from all data, and stays fixed.
4. **ctyper is what brings the gain.** As a control, the same count is made for path-walk's panel and HPRC's panel with the same repair, both read by PanGenie. If that pair passes parts 1 to 3 too, or if its share of wrong findings is no higher than the combined answer's, no test with ctyper is proposed. In the two regions where the repair doesn't change HPRC's panel, its unrepaired genotypes are used.

Part 1 has to hold a second time without the changes that kept [their own spelling](FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md#why-the-share-of-wrong-findings-is-given-twice), which count as wrong too easily for ctyper.

**Why these values.** They only decide if a new test is proposed. A gain of a third is large enough to matter to a user who has to run a second program and has fewer answers in return. The nine tenths stop an answer from looking good because it says almost nothing. Both are my choice. They come from no data of these regions.

The limits are 0, 10, 20, 30, 50, 100, 200, 500, 1,000, 2,000, 5,000 and 10,000 for path-walk, and 0, 90, 95, 98, 99, 99.5, 99.8 and 99.9 for ctyper, whose quality is a percentage.

## What is described beside it

These numbers decide nothing:

- the share of wrong findings in each of the four groups, and in the findings that only ctyper reports
- single-base changes apart from insertions and deletions
- whether the combined answer stays within the 5% of wrong findings that the project uses for quality limits
- every region, with its number of genes
- all numbers of the control

**What I expect:** changes that both report are wrong clearly less often than path-walk's changes without a limit. I don't know if they beat path-walk with a stricter limit. On [seven development genes](FRONTIER_DUPLICATED_REGIONS_SCORING.md#ctyper-on-the-same-people) the usual limit alone took its wrong findings from 5.5% to 3.9% and cost 4 points of the changes found.

## What follows

- **If all four hold,** I propose a test on people and regions that are not used yet, with this rule unchanged. It would need ctyper's answers for them, and the owner decides.
- **If not,** the page says so and which part failed. The pair is not tried again with other settings on these people.
- The [main test](FRONTIER_DUPLICATED_REGIONS_RESULT.md) and the [comparison of the tools](FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md) stay as they are.

The job runs on Google Cloud, stops by itself and may cost at most $2. Tables of single people stay in private storage, and only totals are published. B06 counts the result again with a program of its own before it goes on this page.
