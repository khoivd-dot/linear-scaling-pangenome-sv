#!/usr/bin/env python3
"""B02 of the gene benchmark: paired gene windows, and what a development person carries on each gene copy.

    person_reference.py build --donors development_ids.txt --genome GRCh38.fa --out private/ [--reads crams.tsv]
                              [--locus SMN]
    person_reference.py hand-over --people private/people.jsonl --roles roles.tsv --role thresholds
                                  --codes codes.tsv --run-id ID --out private/
    person_reference.py recode --calls work/ --roles roles.tsv --role thresholds --codes codes.tsv --out private/

build reads the assemblies of people this project already used (variant_count.py does the work), counts each person's
gene copies a second time from short reads, and prints totals only. hand-over writes score.py's windows, cohort, masks
and reference for the people of one role, under random codes. Both write people's variants, so --out must lie outside
the repository. recode puts the same codes into the finished calls of locus_pilot.sh, one pair of files for each locus,
graph build and rule. The rules are in docs/frontier/FRONTIER_GENE_REFERENCE.md. The rows are for development: they come
from the same kind of assembly as the panel and cannot support a claim about accuracy.
"""
import argparse
import csv
import gzip
import io
import json
import secrets
import statistics
import subprocess
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gene_benchmark import anchors, match, reference, schema  # noqa: E402
from gene_benchmark import variant_count as v  # noqa: E402
from gene_benchmark.eligibility import outside_repo  # noqa: E402

STRAND = {"SMN": "+", "CYP2D6": "-"}      # of both genes of a locus in GRCh38
CONTROL = v.LOCI["SMN"]["sides"]           # single-copy sequence beside the SMN block, read for both loci
HALF = 0.5                                 # a read count this far from the assembly's number of copies disagrees
FACTS = {"synthetic": False, "donor_or_relative_in_panel": False, "uses_tested_reads": True,
         "uses_tested_method": True, "measures": "phased_sequence"}
DEPENDENCE = "same assembly release as the panel; copy total checked with the short reads the arms are tested on"


def gene_windows(name, fetch=v.fetch):
    """score.py's window rows of a locus: the two GRCh38 genes, in the coordinates of the first one."""
    locus = v.LOCI[name]
    seqs = {g: fetch(v.GRCH38, locus["contig"], s, e) for g, (s, e) in locus["genes"].items()}
    first, other = seqs
    diffs, unread = v.differences(seqs[first], seqs[other])
    blocks = {first: [[0, 0, len(seqs[first])]],
              other: [[q, r, n] for r, q, n in v.aligned(len(seqs[first]), diffs, unread)]}
    return [{"window_key": name, "copy_key": g, "contig": locus["contig"], "start": locus["genes"][g][0], "strand": "+",
             "sequence": seqs[g], "blocks": blocks[g]} for g in seqs]


def try_reads(name, windows, controls, genome, job):
    """read_copies(), or None for the person after three failures: a dropped connection must not lose the others."""
    for wait in (20, 60, 0):
        try:
            return read_copies(name, windows, controls, genome, job)
        except (RuntimeError, OSError, subprocess.CalledProcessError) as e:
            print(f"{name}: reads failed, {type(e).__name__}", file=sys.stderr)
            time.sleep(wait)


def read_copies(name, windows, controls, genome, job):
    """(person, uncorrected number of gene copies in the short reads): how often a word that both genes share was
    read, against a word of the control sequence. No call of any arm is used."""
    donor, url = job
    locus = v.LOCI[name]
    header = subprocess.run(["samtools", "view", "-H", url], capture_output=True, text=True, check=True).stdout
    alts = [f[3:] for line in header.splitlines() if line.startswith("@SQ") for f in line.split("\t")
            if f.startswith(f"SN:{locus['contig']}_") and f.endswith("_alt")]
    regions = [f"{locus['contig']}:{s - 500}-{e + 500}" for s, e in locus["genes"].values()]
    regions += [f"{v.LOCI['SMN']['contig']}:{s + 1}-{e}" for s, e in CONTROL] + alts
    one, two = (v.words(w) for w in windows.values())
    group = {w: "gene" for w in one if w in two}
    group.update((w, "control") for c in controls for w in v.words(c) if w not in group)
    either = {x: w for w in group for x in (w, v.revcomp(w))}
    seen = Counter()
    view = subprocess.Popen(["samtools", "view", "-u", "-F", "0xF00", "-T", str(genome), url, *regions],
                            stdout=subprocess.PIPE)
    fastq = subprocess.Popen(["samtools", "fastq", "-"], stdin=view.stdout, stdout=subprocess.PIPE,
                             stderr=subprocess.DEVNULL, text=True)
    for n, line in enumerate(fastq.stdout):
        if n % 4 == 1:
            line = line.strip()
            seen.update(either[w] for i in range(len(line) - v.K + 1) if (w := line[i:i + v.K]) in either)
    if view.wait() or fastq.wait():
        raise RuntimeError("reads not complete")
    middle = {k: statistics.median(seen[w] for w, g in group.items() if g == k) for k in ("gene", "control")}
    return donor, 2 * middle["gene"] / middle["control"]


def copies_agree(assembly, reads):
    """{person: copies by reads, rounded}, and the correction. assembly, reads: {person: number of copies}.

    GC content and shared words elsewhere shift the read count alike for everyone, so it is divided by the median of
    reads / assembly over all people. That needs at least five, and most assemblies must be right.
    """
    both = sorted(set(assembly) & set(reads))
    if len(both) < 5:
        return {}, None
    shift = statistics.median(reads[p] / assembly[p] for p in both)
    # a count within HALF of the assembly's number agrees with it, any other is rounded
    return {p: assembly[p] if abs(reads[p] / shift - assembly[p]) < HALF else round(reads[p] / shift)
            for p in both}, shift


def describe(name, haps, repeats, total):
    """One person at one locus, without names: {"mask": {gene: intervals}, "mask_reason", "copies", "changes"}."""
    genes = v.LOCI[name]["genes"]
    copies = [{"label": f"{h}.{n}", "gene": c[0], "flags": c[2], "diffs": c[3], "callable": r}
              for h, hap in enumerate(haps, 1) for n, (c, r) in enumerate(zip(hap["copies"], hap["readable"]), 1)]
    mask, reason = reference.callable_mask({g: list(w) for g, w in genes.items()}, [], copies, total)
    if any(h["extra"] for h in haps):
        mask, reason = {g: [] for g in genes}, "copy_not_annotated"
    mask = {g: reference.subtract(mask[g], repeats[g]) for g in genes}
    found = defaultdict(list)
    for c in copies:
        for x, a, b, why in c["diffs"]:
            if why != "50_bases_or_more" and x + len(a) <= genes[c["gene"]][1]:
                found[(c["gene"], x, a, b)].append((c["label"], why, c["flags"]))
    return {"mask": mask, "mask_reason": reason, "changes": [[*k, w] for k, w in sorted(found.items())],
            "copies": [[c["label"], c["gene"], c["flags"]] for c in copies]}


def rows(name, code, person, windows, run_id):
    """(reference rows, mask row) of one person. windows: gene_windows()."""
    endpoint, mask_id = f"{name.lower()}.small_variant", f"{code}.{name}.1"
    common = {"schema_version": schema.SCHEMA_VERSION, "run_id": run_id, "specimen_key": code, "locus": name,
              "endpoint": endpoint, "callable_mask_id": mask_id, "evidence": reference.grade(FACTS),
              "evidence_group": f"{code}.assembly", "dependence": DEPENDENCE,
              "copy_level": "physical_copy", "phase_set": f"{code}.{name}", "version": "1"}
    wins = {w["copy_key"]: match.Window(w) for w in windows}
    merged = {}          # two copies may write one insertion or deletion at different bases of the same repeat
    for gene, x, a, b, carriers in person["changes"]:
        var = {"build": "GRCh38", "contig": wins[gene].contig, "start": x, "end": x + len(a), "ref": a, "alt": b,
               "strand": STRAND[name]}
        same = match.shifts(wins[gene].seq, match.trim(wins[gene], var))[0]
        merged.setdefault((gene, *same), (var, []))[1].extend(carriers)
    out = []
    for n, ((gene, *_), (var, carriers)) in enumerate(sorted(merged.items()), 1):
        reasons = {why for _, why, _ in carriers}
        labels = sorted({label for label, why, _ in carriers if why == "usable"})
        whole = any(s <= var["start"] and var["end"] <= e for s, e in person["mask"][gene])
        resolution = "out_of_scope" if "repeat" in reasons else "unresolved" if not labels else \
            "resolved" if whole else "partial"
        known = resolution in ("resolved", "partial")
        flags = sorted({f for _, _, fs in carriers for f in fs} | (reasons - {"usable"}))
        out.append({**common, "unit_key": f"{code}.{gene}.{n:04d}", "resolution": resolution,
                    "class": "positive" if known else "unknown", "value": "present" if known else None, "variant": var,
                    "dose": len(labels) if resolution == "resolved" else None, "copy_key": gene,
                    "haplotypes": labels or None, "uncertainty": ",".join(flags) or None})
    mask = {"specimen_key": code, "endpoint": endpoint, "callable_mask_id": mask_id,
            "intervals": [[wins[g].contig, s, e] for g in wins for s, e in person["mask"][g]]}
    return reference.check_reference(out, [mask]), mask


def build(a):
    outside_repo(a.out, Path(__file__).resolve().parents[4])
    a.out.mkdir(parents=True, exist_ok=True)
    donors, urls = sorted(set(a.donors.read_text().split())), {}
    if a.reads:
        with open(a.reads) as f:
            urls = dict(line.split() for line in f)
    bed = anchors.read_bed(io.TextIOWrapper(gzip.open(io.BytesIO(anchors.get(v.REPEATS)))))
    controls = [v.fetch(v.GRCH38, v.LOCI["SMN"]["contig"], s, e) for s, e in CONTROL]
    totals = {}
    with ProcessPoolExecutor() as pool, open(a.out / "people.jsonl", "w") as f:
        for name, locus in ((n, x) for n, x in v.LOCI.items() if a.locus in (None, n)):
            genes, flank = locus["genes"], locus["flank"]
            write_jsonl(a.out / f"windows_{name}.jsonl", gene_windows(name))
            windows = {g: v.fetch(v.GRCH38, locus["contig"], s - flank, e + flank) for g, (s, e) in genes.items()}
            repeats = {g: [(s, e) for s, e, _ in bed[locus["contig"]] if s < hi and e > lo]
                       for g, (lo, hi) in genes.items()}
            people = {d: h for d, h in pool.map(partial(v.person, locus, 20000, windows, repeats), donors)
                      if all(x["reason"] == "passes" for x in h)}
            assembly = {d: sum(len(h["copies"]) + h["extra"] for h in hs) for d, hs in people.items()}
            jobs = [(d, urls[d]) for d in people if d in urls]
            inner = {g: w[flank:-flank] for g, w in windows.items()}
            reads = dict(filter(None, pool.map(partial(try_reads, name, inner, controls, a.genome), jobs)))
            counted, shift = copies_agree(assembly, reads)
            described = {d: describe(name, hs, repeats, counted.get(d)) for d, hs in people.items()}
            for d, x in described.items():
                f.write(json.dumps({"id": d, "locus": name, "assembly_copies": assembly[d], "read_copies": reads.get(d),
                                    "read_shift": shift, **x}) + "\n")
            off = [reads[d] / shift - assembly[d] for d in counted]
            size = {g: hi - lo for g, (lo, hi) in genes.items()}
            totals[name] = {
                "people_with_both_haplotypes_anchored": len(people), "with_short_reads": len(jobs), "read": len(reads),
                "read_correction": shift and round(shift, 3), "copy_totals_that_agree": sum(abs(x) < HALF for x in off),
                "distance_in_copies": {k: round(x, 2) for k, x in zip(("min", "median", "max"),
                                       (min(off), statistics.median(off), max(off)))} if off else None,
                "masks": dict(Counter(x["mask_reason"] for x in described.values())),
                "open_bases": {g: {"of": size[g], **v.spread([sum(e - s for s, e in x["mask"][g])
                                                              for x in described.values()])} for g in genes}}
    print(json.dumps(totals, indent=1))


def write_jsonl(path, records):
    path.write_text("".join(json.dumps(r) + "\n" for r in records))


def with_role(a):
    with open(a.roles, newline="") as f:
        return sorted(r["id"] for r in csv.DictReader(f, delimiter="\t") if r["role"] == a.role)


def recode(a):
    """Folders are LOCUS/readout/ROLE/BUILD/RULE/PERSON. The rows do not name their rule, so rules stay apart."""
    outside_repo(a.out, Path(__file__).resolve().parents[4])
    codes = dict(line.split() for line in a.codes.read_text().splitlines())
    ids = with_role(a)
    for rule in sorted(a.calls.glob(f"*/readout/{a.role}/*/*")):
        if sorted(d.name for d in rule.iterdir()) != ids:
            raise ValueError(f"{rule}: not exactly the {a.role} people")
        for table in ("prediction", "execution"):
            out = []
            for i in ids:
                files = sorted((rule / i).glob(f"*.{table}{'s' * (table == 'prediction')}.jsonl"))
                if len(files) != 4:
                    raise ValueError(f"{rule}: a person has {len(files)} {table} files, not one for each of 4 arms")
                for r in (json.loads(x) for f in files for x in f.read_text().splitlines()):
                    if r["specimen_key"] != i:
                        raise ValueError(f"{rule}: a row belongs to someone else")
                    out.append({**r, "specimen_key": codes[i]})
            schema.validate_table(table, out)
            if any(i in json.dumps(r) for r in out for i in codes):
                raise ValueError(f"{rule}: an ID is left in the rows")
            where = a.out / rule.parts[-5] / rule.parts[-2]
            where.mkdir(parents=True, exist_ok=True)
            write_jsonl(where / f"{rule.name}.{table}.jsonl", out)


def hand_over(a):
    outside_repo(a.out, Path(__file__).resolve().parents[4])
    outside_repo(a.codes, Path(__file__).resolve().parents[4])
    ids = with_role(a)
    codes = dict(line.split() for line in a.codes.read_text().splitlines()) if a.codes.exists() else {}
    for i in ids:
        codes.setdefault(i, secrets.token_hex(4))
    a.codes.write_text("".join(f"{i}\t{c}\n" for i, c in codes.items()))
    people = {(p["id"], p["locus"]): p for p in map(json.loads, a.people.read_text().splitlines())}
    a.out.mkdir(parents=True, exist_ok=True)
    order = sorted(ids, key=codes.get)
    # pilot.py took no two people from one family, so each code is its own family
    write_jsonl(a.out / "cohort.jsonl", [{"specimen_key": codes[i], "donor_key": codes[i], "partition": "development",
                                          "family_cluster": f"family.{codes[i]}"} for i in order])
    for name in v.LOCI:
        windows = [json.loads(x) for x in (a.people.parent / f"windows_{name}.jsonl").read_text().splitlines()]
        got = [rows(name, codes[i], people[(i, name)], windows, a.run_id) for i in order]
        write_jsonl(a.out / f"windows_{name}.jsonl", windows)
        write_jsonl(a.out / f"reference_{name}.jsonl", [r for refs, _ in got for r in refs])
        write_jsonl(a.out / f"masks_{name}.jsonl", [m for _, m in got])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("build")
    p.add_argument("--donors", type=Path, required=True, help="people already used in the project, one ID per line")
    p.add_argument("--genome", type=Path, help="GRCh38 with its .fai, to read the CRAM files")
    p.add_argument("--reads", type=Path, help="person and CRAM address, one pair per line")
    p.add_argument("--locus", choices=v.LOCI, help="open this locus only")
    p.add_argument("--out", type=Path, required=True)
    p = sub.add_parser("hand-over")
    for x in ("people", "roles", "codes", "out"):
        p.add_argument(f"--{x}", type=Path, required=True)
    p.add_argument("--role", required=True)
    p.add_argument("--run-id", required=True)
    p = sub.add_parser("recode")
    for x in ("calls", "roles", "codes", "out"):
        p.add_argument(f"--{x}", type=Path, required=True)
    p.add_argument("--role", required=True)
    a = ap.parse_args()
    {"build": build, "hand-over": hand_over, "recode": recode}[a.cmd](a)


if __name__ == "__main__":
    main()
