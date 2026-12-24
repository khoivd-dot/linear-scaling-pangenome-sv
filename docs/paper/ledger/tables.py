"""Build the manuscript's Tables 2-7 from the ledger scripts' output (no number is typed here).

Run from the repo root: python3 docs/paper/ledger/tables.py > docs/paper/tables.md
Each cell is an N-id looked up in the printed tables of chunking.py, calling.py and frontier.py.
"""
import subprocess, sys

V = {}
W = {}
for part in ("chunking", "calling", "frontier"):
    out = subprocess.run([sys.executable, f"docs/paper/ledger/{part}.py"], capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        c = [x.strip() for x in line.split("|")]
        if len(c) > 3 and c[1].startswith("N-"):
            V[c[1]] = c[2]
            W[c[1]] = c[4]

def v(nid, i=None, sep=" / "):
    s = V[nid]
    return s.split(sep)[i].strip() if i is not None else s

def table(title, head, rows, note=""):
    if head[-1] == "Ledger":  # ledger ids stay in this script, not in the printed table
        head, rows = head[:-1], [r[:-1] for r in rows]
    print(f"**{title}**\n")
    print("| " + " | ".join(head) + " |")
    print("|" + "---|" * len(head))
    for r in rows:
        print("| " + " | ".join(r) + " |")
    if note:
        print(f"\n{note}")
    print()

table("Table 2. Run-to-run variation of PGGB on identical input.",
      ["Comparison", "Difference", "Ledger"],
      [["chr21 1 Mb, 4 haplotypes, three monolithic builds: spread of nodes ; node sequence (bp)", f"{v('N-C068')} ; {v('N-C069')}", "N-C068, N-C069"],
       ["chr21 1 Mb, 10 haplotypes, two monolithic builds: nodes ; bp", v("N-C105"), "N-C105"],
       ["chr21 1 Mb, 20 haplotypes: nodes ; bp", v("N-C136"), "N-C136"],
       ["chr21 1 Mb, 40 haplotypes: nodes ; bp", v("N-C167"), "N-C167"],
       ["22q11.2, 4 haplotypes, `-p 90`: nodes ; bp", v("N-C326"), "N-C326"],
       ["17q21.31, 100 haplotypes, `-p 98 -k 311`, monolithic", v("N-F132"), "N-F132"],
       ["same, monolithic with `-x auto`", v("N-F133"), "N-F133"],
       ["same, three zero-overlap chunks", v("N-F134"), "N-F134"],
       ["same, graph edit distance per Mb between replicates: monolithic ; `-x auto` ; chunked", f"{v('N-F148')} ; {v('N-F149')} ; {v('N-F150')}", "N-F148-N-F150"]],
      "Graph edit distance counts node-boundary edits (pancat) and is not a measure of accuracy.")

arm = [("Monolithic, N = 6", "N-C447", "N-C448", "N-C449", "N-C450", "N-C452", "N-C454", "N-C464"),
       ("hotspots1m (29 chunks), N = 6", "N-C459", "N-C460", "N-C461", "N-C462", "N-C466", "N-C468", "N-C464"),
       ("windows1m (31 chunks), N = 6", "N-C472", "N-C473", "N-C474", "N-C475", "N-C479", "N-C481", "N-C477"),
       ("hotspots1m, N = 20", "N-C486", "N-C487", "N-C488", "N-C489", "N-C492", "N-C494", "N-C491"),
       ("hotspots1m, N = 40", "N-C498", "N-C499", "N-C500", "N-C501", "N-C504", "N-C506", "N-C503")]
rows = []
for name, cpu, wall, rss, per, f1, hg, seam in arm:
    s = "-" if name.startswith("Mono") else v(seam, 0, " ; ")
    rows.append([name, v(cpu), v(wall), v(rss), v(per), v(f1, 0), v(hg), s])
table("Table 3. The 31 Mb chr21 long arm (chr21:15-46 Mb), one build per layout, `-p 90`.",
      ["Layout", "CPU (h)", "Longest job (min)", "Peak memory of largest job (GB)", "CPU-s per Mb per haplotype", "Truth F1 (HG00673, HG00733, HG002)", "HG002 vs GIAB Q100 F1 (hap1 / hap2)", "Seams passed"],
      rows, "The monolithic build produced no graph at N = 20 and N = 40 on a 16 GB runner. Truth F1 with `vcfbub -a 100000`; `-a 10000` gives the same values (ledger).")

table("Table 4. Cost and accuracy at 100 haplotypes of 17q21.31 (E6), `-p 98 -k 311`, two replicates, ratios to the monolithic build.",
      ["Quantity", "`-x auto`", "Three chunks", "Ledger"],
      [["CPU time", v("N-F122"), v("N-F125"), "N-F122, N-F125"],
       ["Wall time (chunks: longest chunk)", v("N-F123"), v("N-F126"), "N-F123, N-F126"],
       ["Peak memory", v("N-F124"), v("N-F127"), "N-F124, N-F127"],
       ["Graph size", v("N-F130"), v("N-F131"), "N-F130, N-F131"],
       ["Median in-SD F1 change, vg deconstruct (noise band " + v("N-F139") + ")", v("N-F140"), v("N-F141"), "N-F139-N-F141"],
       ["Median in-SD F1 change, path-walk (noise band " + v("N-F144") + ")", v("N-F145"), v("N-F146"), "N-F144-N-F146"]],
      "F1 is scored on the 40 E3 haplotypes inside the 100-haplotype graphs. The noise band is the difference between the two monolithic replicates; a change counts only if it exceeds twice the band in both replicates with the same sign (rule fixed before the runs).")

table("Table 5. Truth F1 in the SD regions with six haplotypes (HG00673, HG00733, HG002; at 17q21.31 two samples, four haplotypes, are scored). Deconstruct rows: two replicate builds (rep1 / rep2). Path-walk rows: one build.",
      ["Region, settings, graph, caller", "F1, all variants", "F1 inside SDs", "Ledger"],
      [["22q11.2, `-p 98 -k 47`, monolithic, deconstruct", v("N-C550"), v("N-C551"), "N-C550, N-C551"],
       ["22q11.2, `-p 98 -k 47`, windows0, deconstruct", v("N-C559"), v("N-C560"), "N-C559, N-C560"],
       ["17q21.31, `-p 98 -k 47`, monolithic, deconstruct", v("N-C568"), v("N-C569"), "N-C568, N-C569"],
       ["17q21.31, `-p 98 -k 47`, windows0, deconstruct", v("N-C575"), v("N-C576"), "N-C575, N-C576"],
       ["22q11.2, `-p 98 -k 47`, monolithic, path-walk (rep1)", "", v("N-K021"), "N-K021"],
       ["22q11.2, `-p 98 -k 311`, monolithic: deconstruct ; path-walk ; windows0 deconstruct", "", f"{v('N-K023')} ; {v('N-K024')} ; {v('N-K025')}", "N-K023-N-K025"],
       ["22q11.2, `-p 95 -k 79`, monolithic: deconstruct ; path-walk ; windows0 deconstruct", "", f"{v('N-K026')} ; {v('N-K027')} ; {v('N-K028')}", "N-K026-N-K028"],
       ["17q21.31, `-p 98 -k 47`, monolithic: plain path-walk ; path-walk `--refill-ends`", "", f"{v('N-K030')} ; {v('N-K031')}", "N-K030, N-K031"]],
      "Deconstruct calls filtered with `vcfbub -l 0 -a 10000`. Truth: assembly-derived calls for HG00673 and HG00733, GIAB Q100 v5.0q for HG002 where it has benchmark regions. `--refill-ends` was designed after seeing the 17q21.31 result.")

table("Table 5b. 40 haplotypes (E3 graphs, one build per arm, post hoc E3c): median per-haplotype in-SD F1, chunked (windows0) vs monolithic.",
      ["Locus, settings", "vg deconstruct: chunked vs monolithic", "Path-walk `--refill-ends`: median paired difference, chunked minus monolithic [95% interval over haplotypes]", "Ledger"],
      [["22q11.2, `-p 95 -k 79`", v("N-F159"), v("N-F073"), "N-F159, N-F073"],
       ["17q21.31, `-p 95 -k 79`", v("N-F160"), v("N-F068"), "N-F160, N-F068"],
       ["22q11.2, `-p 98 -k 311`", v("N-F161"), v("N-F081"), "N-F161, N-F081"],
       ["17q21.31, `-p 98 -k 311`", v("N-F162"), v("N-F077"), "N-F162, N-F077"]],
      f"Path-walk build noise was measured once: two monolithic builds at 17q21.31 `-p 95 -k 79` differed by {v('N-F060')} in in-SD F1 per haplotype on average (mean absolute difference); the median paired difference, the measure used in this table, was {v('N-F163')}. The intervals resample haplotypes within one build pair and do not include build-to-build variation.")

rows = []
for locus, ids in [("22q11.2", ("N-K002", "N-K001", "N-K016", "N-K003")), ("SMN1/SMN2", ("N-K005", "N-K004", "N-K017", "N-K006")),
                   ("17q21.31", ("N-K008", "N-K007", "N-K018", "N-K009")), ("7q11.23", ("N-K011", "N-K010", "", "N-K012")),
                   ("16p11.2", ("N-K014", "N-K013", "N-K019", "N-K015"))]:
    ids = (ids[1], ids[0], ids[2], ids[3])
    rows.append([locus] + [v(i) if i else "-" for i in ids])
table("Table 6. HPRC release 2 released PGGB calls (`p98-k311`) against assembly-derived truth, HG00673, HG00733 and HG002 (E2, one scoring run).",
      ["Locus", "In-SD F1, as released (every record)", "In-SD F1 after `vcfbub -l 0 -a 10000`", "In-SD recall after `-a 10000`", "F1 outside SDs (`-a 10000`)"], rows,
      f"Path-walk on the released graph (E1b, after the strand fix): 22q11.2 in-SD recall {v('N-K040')}, F1 {v('N-K041')}; 17q21.31 with `--refill-ends` in-SD recall {v('N-K044')}, F1 {v('N-K043')}; SMN2 truth variants found {v('N-K042')} of 65 (released VCF after `-a 10000`: {v('N-K037')}). 7q11.23 and 16p11.2 were not re-called.")

t1 = ["N-K083", "N-K073", "N-K074", "N-K075", "N-K076", "N-K077", "N-K078", "N-K079", "N-K080", "N-K081", "N-K082"]
t2 = ["N-K106"] + [f"N-K{i:03d}" for i in range(97, 106)] + ["N-K107"]
rows = []
for a, b in zip(t1, t2):
    name = lambda n: W[n].split("),")[-1].split(",")[-1].split("[")[0].strip()
    rows.append([name(a), v(a), name(b), v(b)])
print("**Table 7. Per-person in-SD genotype-match F1 gain (path-walk panel minus deconstruct panel), pre-registered tests 1 and 2.**\n")
print("| Test 1 person | Test 1 gain | Test 2 person | Test 2 gain |\n|---|---|---|---|")
for r in rows:
    print("| " + " | ".join(r) + " |")
print(f"| median | {v('N-K084')} | median | {v('N-K108')} |")
print(f"| 95% interval of mean | {v('N-K086')} to {v('N-K087')} | 95% interval of mean | {v('N-K110')} to {v('N-K111')} |")
print(f"| verdict | claim dropped | verdict | claim survives |")
print("\nLedger ids: test 1 N-K073-N-K092, test 2 N-K097-N-K112. First row: the GIAB-scored person (HG002 against Q100 v5.0q in test 1; NA12878 against HG001 v4.2.1 in test 2).\n")
