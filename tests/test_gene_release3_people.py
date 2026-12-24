"""New test people from HPRC Release 3, by file names and ID lists. Invented records only."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import release3_people as r  # noqa: E402

BIG = r.WHOLE


def test_two_whole_haplotype_files_are_needed():
    files = [(BIG, "x/NA00001.assembly.haplotype1.fasta"), (BIG, "x/NA00001.assembly.haplotype2.fasta.gz"),
             (BIG, "x/NA00002.assembly.haplotype1.fasta"), (9, "x/NA00002.assembly.haplotype2.fasta"),
             (BIG, "x/GM00003.assembly.haplotype1.fasta"), (BIG, "x/NA00003.assembly.haplotype2.fasta"),
             (BIG, "x/NA00004.assembly.haplotype1.fasta.fai"), (BIG, "x/NA00004.assembly.haplotype2.fasta")]
    assert r.two_haplotypes(files) == {"NA00001", "NA00003"}


def test_relatives_of_anyone_used_before_are_left_out():
    links = r.add_links({"NA00001": {"family:1", "NA00009"}},
                        [["FamilyID", "SampleID", "Father", "Mother"], ["2", "NA00002", "NA00008", "0"],
                         ["3", "NA00003", "0", "0"],
                         ["3", "NA00004", "0", "0"]],
                        [["Sample ", "Population", "Gender", "Reason for exclusion"],
                         ["NA00005", "X", "male", "Sibling:NA00007"]])
    new = {f"NA0000{n}" for n in range(1, 7)}
    steps, families = r.usable(new | {"NA00007"}, {"NA00007", "NA00009"}, new - {"NA00006"}, {"NA00008"}, links)
    assert [len(p) for _, p in steps] == [7, 6, 5, 2] and steps[-1][1] == {"NA00003", "NA00004"} and families == 1
