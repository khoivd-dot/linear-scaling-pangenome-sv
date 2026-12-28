# Duplicated regions: who can be a new test person? (B01)

Status: **count of 24 December 2026, from file names, file sizes and ID lists.** No Release 3 assembly was opened, in the target regions or elsewhere. The design they are for is in [FRONTIER_DUPLICATED_REGIONS.md](FRONTIER_DUPLICATED_REGIONS.md). Counts: [`release3_people.json`](../results/gene_benchmark/release3_people.json).

**137 people from 134 families can take part. 25 of them are [drawn](#how-the-25-are-drawn).**

| Step | People left |
|---|---|
| Two assembled haplotypes in HPRC's Release 3 folder (Verkko 2.3.2) | 354 |
| Not in Release 2, neither its assemblies nor its nanopore or HiFi reads | 154 |
| 1000 Genomes 30x short reads | 145 |
| No known relative in Release 2, or among people this project has used | **137** |

People are not counted by continental group here, because [HPRC's data rules](FRONTIER_LITERATURE.md#hprcs-rules-for-its-data) advise against such labels unless a study needs and explains them. The earlier number of 145 people outside Release 2 came from the corrected reads. That it equals the third row is chance.

"Relative" means anyone linked through a published pedigree or listed as related by the 1000 Genomes Project, to the third degree where that is given. Families are joined through people outside the lists too. Relatives nobody has reported cannot be found this way. "Used" means any ID that occurs in the repository, plus the list of people named in the project's earlier work.

## Which tools have seen them?

| Tool | What it brings along | How many of the 137 are in it |
|---|---|---|
| ctyper ([paper](https://doi.org/10.1038/s41588-025-02346-4)) | A finished database of gene copies: HPRC Release 1 (92 haplotypes), the Chinese Pangenome Consortium (114), HGSVC (18), two complete genomes, GRCh38 and CHM13 | None. None of the 137, and no known relative, is among the names in its published allele table |
| Locityper ([paper](https://doi.org/10.1038/s41588-025-02362-4)) | No fixed database. The user gives the haplotypes; the paper used HPRC Release 1 | None, if it gets our own panel |
| SDrecall ([paper](https://doi.org/10.1186/s13059-025-03928-5)) | Nothing from a cohort, except an optional list of common variants from the authors' own 498 control samples. Tested on HG002 to HG007 | None |
| Parascopy ([paper](https://doi.org/10.1038/s41467-022-30930-3)) | Ready parameters from the 2,504 unrelated people of the 1000 Genomes Project, for 167 regions | **135** |
| PanGenie | The panel we give it | None |

The papers were found through PubMed. For the ctyper row, the names in its [published allele table](https://zenodo.org/records/16340156) were compared with the list on 25 December 2026.

**What follows for the comparison:**

1. **ctyper and our arms do not start with the same panel.** Its database holds the Release 1 people and the Chinese assemblies, ours the Release 2 people. A difference then mixes method and panel. ctyper can be given another database with its companion tool, which would have to be tested on development people. Otherwise the result has to be labelled "as published".
2. **Parascopy needs its own parameters.** Its ready ones were fitted to the short reads of almost all test people. No correct answers went into them, so this is a mild leak, but it is avoidable: fit them on 1000 Genomes people outside the test. Its paper needs many samples for this, which adds reading cost.
3. **The tools' authors have already published results for these people.** ctyper was run on the 2,504 (135 of the 137) and Locityper on all 3,202 (all 137). These results may not be looked at before the rules are fixed.
4. **For some genes measured copy numbers are public**, collected in Parascopy's Table 1. Two of them lie in the drawn regions: *HYDIN* (2 of the 137) and *FCGR3A/B* (5). That is too few for a result, but useful as an independent check.

## How the 25 are drawn

Khoa chose 25 people and 60 regions on 25 December 2026. This rule was written before any quality value of the 137 was read and before any assembly was opened.

1. **Both haplotypes must be good over the whole genome:** at least 2.8 billion bases and a quality value (QV) of at least 50, which is one error in 100,000 bases. The value is the adjusted QV of [yak](https://github.com/lh3/yak), which HPRC publishes beside each assembly. I set the limits after looking at 217 people of the same folder who can't take part: their median is 58, and the lowest of 434 haplotypes has 49.9. So the limit only removes assemblies that are clearly worse than the rest.
2. **One person per family, in the order of a keyed digest.** Only the custodian can work out the order. No population or continental group plays a part.
3. **The first 25 are the test people.** Nobody is replaced later. If a person's assembly does not cross a region, that person doesn't count there, by the [scoring rules](FRONTIER_DUPLICATED_REGIONS_SCORING.md#who-is-in-it).
4. **Parascopy is fitted on other people.** It needs the short reads of more than 50. They are drawn the same way from the 2,504 unrelated people of the 1000 Genomes Project, without anyone in HPRC's Release 2 or 3, anyone this project has used, and all their relatives. So no future test person is spent on this.

**Drawn on 25 December 2026, after this rule was merged.** All 137 people pass point 1 (QV 50.3 to 62.6), so nobody was removed for quality. The 25 and the 60 people for Parascopy are in private lists. Their keyed digests are `2922fb53…28a4` and `0c9310f0…75e0`, so that the lists can be checked later.

### The next 25, for the [test on unused people and regions](FRONTIER_DUPLICATED_REGIONS_NEW_TEST.md)

**Drawn on 28 December 2026, after Khoa approved that test.** They are places 26 to 50 of the same order, so nothing was chosen again. 87 people are left.

- All 25 pass point 1, and they come from 25 families.
- None of them, and no known relative, is in a panel, in the larger panel, among Parascopy's 60 people or in another study of this project.
- All 25 read files and 50 assemblies answer at their addresses. Only the headers were asked for; no file was opened.
- The program that wrote the lists also rebuilt the two lists of the first 25 byte for byte.

| Private list | SHA-256 |
|---|---|
| `people.tsv`, 25 rows | `31af70cdae1f43447ad0816b4e544ac594cf4972ea821a2e409b79517dd6f6db` |
| `haps.tsv`, 50 rows | `3e37c5595e104fdad5e691c978bd17e44225a80f6d6cdecc04de95124d50a3ef` |

**A gap in the first record:** I did not write down what exactly went into the two keyed digests of 25 December, and I could not reproduce them. The lists themselves are unchanged: the first 25 are still the first 25 of the order, and the copies in the private bucket equal mine. From now on they can be checked by these SHA-256:

| Private list of the main test | SHA-256 |
|---|---|
| `people.tsv` | `090b411090bedf6c90c03b11880eee9b76108402ccd5b087f93031ca5bed7083` |
| `haps.tsv` | `0d053b0d8a19d467491199bcd7536baf89003af672e05c0259de92a348345e06` |

QV says little about a duplicated region itself, because yak judges by short words, and an error that copies the other gene leaves only known words behind. HMM-Flagger's list, which looks at read depth, exists for some people only.

## Still open

- **How good the new assemblies are.** HPRC's files with HMM-Flagger's list of doubtful stretches exist for 44 of the 137 so far. Without such a list a person needs another check of the target regions.
- **Whether both haplotypes cross each region.** This can only be seen by opening the assemblies, so it comes after the rules are fixed.

**Terms of use.** HPRC's pages were read on 24 December ([summary](FRONTIER_LITERATURE.md#hprcs-rules-for-its-data)). Use is open, no waiting period was found, and Release 3 is not named. A paper has to credit HPRC and appear as a preprint, and nobody may try to find out who a person is.

Code: [`release3_people.py`](../../pipeline/benchmark/frontier/gene_benchmark/release3_people.py).
