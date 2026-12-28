# Literature and data check, 24 December 2026

What was published up to 24 December 2026 that bears on this project's two next studies, and which public data they could use: duplicated regions with short reads ([draft design](FRONTIER_DUPLICATED_REGIONS.md)) and SMN with long reads alone. Khoa chose both on 24 December. Reading and counting only: no tool was run and no reads or assemblies were opened. The suggestions below are Claude's. They are not registered. New papers are now looked for every day; what was found since is under [Added after 24 December](#added-after-24-december).

**Read level:** *passages* means the relevant parts of the full text were read, *abstract* means only the abstract. Preprints are marked. Records were looked up in PubMed and Crossref. Crossref listed corrections for ctyper and HGSVC and no retraction for the records it returned.

**Rechecked on 26 December 2026.** Every DOI cited in the repository, on this page and elsewhere, was looked up again in Crossref, in Zenodo for datasets and software, and in the preprint servers' database. All 107 exist and none is marked as retracted. The five without a working doi.org link are named [below](#added-after-24-december). What this page takes from the papers was compared with the full text for sources marked *passages* and with the abstract for the rest, and nothing had to change. The full texts of the five preprints and of M 2026 could still not be opened.

## Findings that affect the design

1. **Long reads remove most of the need for a graph in paralogous genes.** This agrees with our own count at SMN ([FRONTIER_GENE_LONG_READS_ARMS.md](FRONTIER_GENE_LONG_READS_ARMS.md)). In patients, standard callers on HiFi reads found 95 of 125 known variants and Paraphase the other 30 (van der Sanden 2026, abstract).
2. **Short reads in segmental duplications remain open.** HPRC2 reports that satellites and some segmental duplications stay hard to reconstruct from short-read genotypes (preprint, passages). Lin 2026 reports that more than half of 2,752 selected structural variants failed or gave skewed frequencies in All of Us short reads (preprint, passages).
3. **Our standard panel is not the one HPRC uses.** Ours is PGGB, `vcfbub -l 0 -a 10000`, then `vcfwave`. HPRC's [preparation for PanGenie](https://github.com/eblerjana/genotyping-pipelines/tree/main/prepare-vcf-MC) (commit f77d927) needs a Minigraph-Cactus VCF that has not been through `vcfwave`, and states that it does not work for PGGB graphs. A fair test needs that route as a separate arm, built from the same people.
4. **Counting alleles from haplotype paths is prior work.** M 2026 (abstract) finds that deconstruct-style VCFs keep the exact carriers for 0.8623 of simulated structural variants, and 0.106 of duplications at 30 kb, against 0.9919 when counting from paths. This is about carrier counts in a VCF. PanGenie receives whole haplotype sequences per bubble, so the result does not predict our genotyping gain. The publisher's page could not be opened, so the authors' [repository](https://github.com/iammanjunath59-bit/graphsv) (commit 454d24a, 23 December 2026, MIT licensed) was read instead. No code from it was run, and some of its numbers differ slightly from the abstract. It adds:
   - **The conversion they test is close to ours:** PGGB, `vg deconstruct`, `vcfbub -l 0 -a 100000`, `vcfwave -I 1000`. Our limit is 10 kb instead of 100 kb. The loss is about the same on Minigraph-Cactus graphs, 0.875 against 0.865.
   - **The panels are simulated, and none is genotyped from reads.** Released HPRC files are only used to look at how variants are split.
   - **A small change to the standard tool closes most of the gap.** With `vg deconstruct -L 0.9`, no `vcfwave`, and alleles split by length, 0.993 of the carrier sets are right, 0.995 when variants are nested. So better carrier counts alone are not a reason to need path-walk.
5. **Test 2 has not been compared with specialised short-read tools.** ctyper, Locityper and Parascopy are MIT licensed, SDrecall is BSD 3-Clause. The ctyper database (Zenodo 16340156, CC BY 4.0) is built from HPRC, Chinese and HGSVC assemblies, so test people must be checked against it.
6. **No published comparison of two graph exports by region was found** (PubMed and web search, 24 December 2026; bioRxiv could not be searched by keyword). The spread between regions has to be measured on development people.
7. **Long reads are already used on SMN in patients.** Li 2026 reports 100% accuracy for copy number, tested on 414 stored and 303 new blood samples. Berzal-Serrano 2026 describes six new hybrid structures in ten patients (both abstract). An SMN long-read study therefore has to say what it adds. One possible gap is checking the gene copy of each variant against complete assemblies in people without the disease. That gap has not been searched for thoroughly.

## People available for a new short-read test

Counted from public file lists, sample tables and the 1000 Genomes 3,202-sample pedigree file.

| Source | People outside Release 2 | Notes |
|---|---|---|
| HPRC Release 3 (`human-pangenomics/R3_HPRC`, commit 1e49b82) | 145 of 345 | Both haplotype FASTAs public; all in the 1000 Genomes 30x index; no first-degree relative in Release 2 listed. They come from 24 of the 26 populations of the 1000 Genomes Project |
| 1000 Genomes PacBio HiFi (`s3://1000g-ont/1KGP_PacBio_WGS/`) | 136 of 140 | Also outside Release 3 and HGSVC. HiFi-only assemblies; no terms found |
| HGSVC with R10.4.1 nanopore reads from UCSC | 46 of 47 | Also outside Release 3 |
| All three, without listed first-degree relatives in Release 2 | 318 | From all 26 populations |

Not checked: assembly quality at any target region, and kinship beyond the pedigree file. Short reads and assemblies come from the same cell lines. Release 3 assemblies stay out of every panel and unopened at target regions until the rules are fixed.

## HPRC's rules for its data

Read on 24 December 2026 on HPRC's website: [data use](https://humanpangenome.org/data-use/) (dated 14 April 2025), [publication policy](https://humanpangenome.org/publication-policy/), and the ethics group's [statement on ASW and MXL samples](https://humanpangenome.org/sample-use-asw-mxl/) (December 2023).

- **Use is open.** The data are in the public domain, and HPRC states best practices it expects users to follow. The data use page describes Release 2 and does not name Release 3. These pages and the Release 3 repository mention no waiting period before others may publish.
- **A publication has to credit HPRC.** The wording for outside users is: "We would like to acknowledge the Human Pangenome Reference Consortium (BioProject ID: PRJNA730823) and its funder, the National Human Genome Research Institute (NHGRI)." The publication policy also asks for a preprint before or together with a journal submission.
- **No attempt to identify a participant,** and no personal data of a participant in a publication.
- **No continental group labels.** The data use page asks users to avoid them unless they are described and justified, and the ethics group advises against using them to select, group or report samples. Use the population names of the 1000 Genomes Project instead. Test 1, Test 2 and E4 drew their people by continental group. A paper has to say why, and new draws should use populations.
- **ASW and MXL samples** must not stand in for Indigenous ancestry. Seven of the 145 people belong to these two groups.

This is a reading of the pages, not legal advice.

## Suggestions

- **Duplicated regions.** The third arm on HPRC's route, the comparison with ctyper on development people, and the matching rule fixed first are in the [draft design](FRONTIER_DUPLICATED_REGIONS.md#what-the-study-asks). The study's regions are drawn at random from those that pass the screen, so published lists should describe the drawn regions and not choose them. Two such lists are the 30 large regions of Lin 2026, which differ by over 1 Mb between haplotypes, and the 30 duplicated ones of Suzuki 2026, with PGGB graphs on Zenodo (10.5281/zenodo.14160240).
- **SMN with long reads.** Write down what is new against the papers in point 7 before the design is fixed.

## Added after 24 December

**26 December 2026.** Covers records that entered PubMed, Europe PMC, bioRxiv, medRxiv or Crossref up to that day. Eleven of them bear on this project, and only their abstracts were read: the full texts on bioRxiv and medRxiv could not be opened. The five sources with a link to the preprint page were posted between 22 and 23 December, and Crossref did not have their DOIs yet on 26 December, so doi.org may not find them for now. Their records were read from the preprint servers' own database. **None is a reason to change the main test of the duplicated regions, which is already being scored.**

| Source | DOI | Status | Why it matters here |
|---|---|---|---|
| Fu et al. 2026, genomic disorder regions | 10.64898/2026.12.22.26371297, [preprint page](https://www.medrxiv.org/content/10.64898/2026.12.22.26371297v1) | medRxiv preprint | The closest to our own regions. A pangenome graph method from the Asian Pan-Genome Project and HPRC, applied to 132 genomic disorder regions. At 2q13, 3q29 and 22q11.2 it describes the haplotypes that make such a rearrangement more likely. Cite it as prior work for the structure of 22q11.2, which this project uses in several of its tests. The abstract reports no genotyping from short reads |
| Chai et al. 2026, Pan4NGS | 10.64898/2026.12.21.775863, [preprint page](https://www.biorxiv.org/content/10.64898/2026.12.21.775863v1) | bioRxiv preprint | A short-read pipeline of the Chinese Pangenome Consortium that joins existing tools. It picks panel haplotypes for each person from that person's reads, then runs PanGenie on them. F1 for structural variants is 74.8%, against 53.6% for GraphTyper2, but the authors say that assemblies, panels and sequencing runs differed between the workflows |
| Hu et al. 2026, SVTP | 10.64898/2026.12.14.773774 | bioRxiv preprint | Genotypes structural variants from long reads with a pangenome, reported at least 10% better than existing methods, also in 273 medically relevant genes. Long reads only, so not a rival in the short-read test |
| Pyo and Geraghty 2026, five immune regions | 10.64898/2026.12.21.775791, [preprint page](https://www.biorxiv.org/content/10.64898/2026.12.21.775791v1) | bioRxiv preprint | HiFi reads alone, 69 people. In four of the five regions, *FCGR* among them, there is no population panel to help with phase, and "duplicated sequence defeated the approach". *FCGR* is one of our disease regions, and the 1000 Genomes PacBio assemblies in the table above are HiFi only. Check phase there before using them as a reference |
| Kennedy et al. 2026, pharmacogene callers | 10.64898/2026.12.09.771191 | bioRxiv preprint | *CYP2D6* in 197 people, same allele pair as targeted genotyping: Cyrius 81%, Aldy 72%, Stargazer 55%. This project uses Cyrius |
| Ferra et al. 2026, *CYP2D6* variant scan | 10.64898/2026.12.20.775659, [preprint page](https://www.biorxiv.org/content/10.64898/2026.12.20.775659v1) | bioRxiv preprint | Measured activity of 4,863 missense variants. Useful to describe what a *CYP2D6* variant does, not to place it on a gene copy |
| Li et al. 2026, dark regions | 10.1093/gbe/evag313 | Genome Biol Evol | 100 Han Chinese people with short and long reads. 85,748 regions that short reads cannot read, 60.1 Mb; long reads resolved 73% of them |
| Tayoun et al. 2026, assemblies of ill children | 10.21203/rs.3.rs-12193581/v1 | Research Square preprint | 22 children without a diagnosis. Long-read assemblies gave no further definite diagnosis, but found a 2.44 Mb duplication at 22q11.2 in two children that earlier analyses had missed |
| Canalda-Baltrons et al. 2026, HLA structure | 10.1016/j.celrep.2026.118497 | Cell Reports | Structural variants of the HLA region in 460 phased assemblies |
| Salsi et al. 2026, D4Z4 repeats | 10.64898/2026.12.18.26370872 | medRxiv preprint | D4Z4 copies counted in 464 assemblies, HPRC Release 2 and T2T-CHM13. An example of testing the assumptions of a genotyping method against assemblies |
| Bu et al. 2026, pangenome browser | 10.64898/2026.12.21.775390, [preprint page](https://www.biorxiv.org/content/10.64898/2026.12.21.775390v1) | bioRxiv preprint | Shows HPRC Release 2 graphs with annotation. Could serve for figures; the site was not opened |

**Tool versions.** The Minigraph-Cactus arm already uses the newest release, v4.0.0 of 9 November 2026. That matters in duplicated regions: its [release notes](https://github.com/ComparativeGenomicsToolkit/cactus/blob/v4.0.0/ReleaseNotes.md) say that it places copy-number variants by their own sequence and no longer through a near-identical copy. A result of ours against this arm therefore holds for v4.0.0 and may not carry over to graphs made with earlier releases, which includes HPRC's published ones. PanGenie is run at 4.2.1; 4.2.2 is out since 6 August 2026. HPRC's Release 3 list has not changed since 24 December.

**Panels chosen for each person.** Pan4NGS picks panel haplotypes from each person's own reads. This is older work. [Sirén et al. 2024](https://doi.org/10.1038/s41592-024-02407-2) put it into `vg`; with 90 haplotypes to choose from, keeping more than eight made genotypes worse, and a chosen pair did best. [Ebler et al. 2026](https://doi.org/10.64898/2026.06.29.735275) put it into PanGenie itself, with 15 haplotypes as the default. Neither gives a result for duplicated regions like ours. Whether it is worth a run here was [answered on 27 December](FRONTIER_DUPLICATED_REGIONS_HAPLOTYPES.md): not alone, a larger panel promises more.

**27 December 2026.** The daily search found no new paper, preprint or tool release. The five preprints above still have no DOI at Crossref.

**28 December 2026.** No new paper that bears on this project, and no tool release. bioRxiv and medRxiv answered only in part, so the last days are read again on 29 December. All 112 DOIs cited in the repository were looked up again: no new correction or retraction, and the five are still not at Crossref.

## Sources

| Source | DOI | Status | Read |
|---|---|---|---|
| Lucas et al. 2026, HPRC2 | 10.64898/2026.07.21.739710 | bioRxiv preprint | passages |
| Lin et al. 2026, structural variant resource | 10.64898/2026.08.21.26361050 | medRxiv preprint | passages |
| Lu et al. 2026, EdgeDepth | 10.64898/2026.07.01.735728 | bioRxiv preprint | passages |
| M et al. 2026, split allele counts | 10.1186/s12864-026-13702-x | BMC Genomics | abstract, and the authors' code repository |
| Salehi Nowbandegani et al. 2026, pantree | 10.1016/j.xgen.2026.101327 | Cell Genomics | passages |
| Naji et al. 2026, cattle pangenome genotyping | 10.1186/s40104-026-01510-y | J Anim Sci Biotechnol | abstract |
| van der Sanden et al. 2026, HiFi in paralogous genes | 10.1016/j.ajhg.2026.04.014 | AJHG | abstract |
| Ma and Chaisson 2025, ctyper | 10.1038/s41588-025-02346-4 | Nat Genet; correction 10.1038/s41588-026-02518-w | passages |
| Prodanov et al. 2025, Locityper | 10.1038/s41588-025-02362-4 | Nat Genet | passages |
| Prodanov et al. 2026, Parascopy | 10.1016/j.xhgg.2026.100653 | HGG Advances | passages |
| Yang et al. 2026, SDrecall | 10.1186/s13059-025-03928-5 | Genome Biology | passages |
| Yi et al. 2026, PanVariants | 10.1093/gigascience/giag105 | GigaScience | abstract |
| Li et al. 2026, CASMA2 for SMN long reads | 10.1016/j.jmoldx.2025.10.009 | J Mol Diagn | abstract |
| Berzal-Serrano et al. 2026, SMN hybrids | 10.1038/s41525-026-00579-8 | NPJ Genom Med | abstract |
| Gommers et al. 2026, SMN review | 10.1016/j.tig.2026.05.009 | Trends Genet | abstract |
| Hall et al. 2026, SMN in UK Biobank | 10.1038/s41431-026-02175-x | Eur J Hum Genet | abstract |
| Logsdon et al. 2025, HGSVC | 10.1038/s41586-025-09140-6 | Nature; correction 10.1038/s41586-025-09547-1 | passages |
| Suzuki et al. 2026, Japanese haplotypes | 10.1038/s41467-026-73461-x | Nat Commun | passages |
| Avsec et al. 2026, AlphaGenome | 10.1038/s41586-025-10014-0 | Nature | abstract |
| Brixi et al. 2026, Evo 2 | 10.1038/s41586-026-10176-5 | Nature | abstract |
| Sirén et al. 2024, personalised pangenomes | 10.1038/s41592-024-02407-2 | Nat Methods | passages |
| Ebler et al. 2026, PanGenie on the 1000 Genomes Project | 10.64898/2026.06.29.735275 | bioRxiv preprint | passages |
| Asri et al. 2025, pangenome-aware DeepVariant | 10.1101/2025.06.05.657102 | bioRxiv preprint | abstract |
