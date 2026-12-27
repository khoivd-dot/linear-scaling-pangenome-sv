#!/usr/bin/env python3
"""SMN with long reads alone: one person's new HPRC nanopore runs, from the public files to variants per gene.

    smn_long_reads.py choose --people people.jsonl --roles pilot_people.tsv --listing files.tsv --index ont.csv \\
                             --genotyped 2504.idx 698.idx --key custodian.key --out private/ [--role panel]
    smn_long_reads.py targets --out DIR
    smn_long_reads.py stream URL SIZE ETAG LOG.json                     (the file goes to stdout)
    smn_long_reads.py fit < ALL.sam > RUN.sam
    smn_long_reads.py keep --out DIR RUN.sam ...
    smn_long_reads.py identity --person ID --genotypes calls.tsv --out FILE.json RUN.sam ...
    smn_long_reads.py name --out DIR SMN1.sam SMN2.sam
    smn_long_reads.py table --targets DIR --out FILE.tsv SMN1.vcf SMN2.vcf unknown.vcf [--named DIR]
    smn_long_reads.py compare --people people.jsonl --windows windows_SMN.jsonl --out private/ledger.jsonl DIR ...

The rules are in docs/frontier/FRONTIER_SMN_LONG_READS.md. Everything but `targets` is about one person: it belongs
outside the repository, and only sizes and times are for others. Positions are GRCh38, 0-based half-open.
"""
import argparse
import csv
import hashlib
import json
import random
import re
import subprocess
import sys
import time
from bisect import bisect_left
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gene_benchmark import eligibility as e, match, person_reference, variant_count as v  # noqa: E402

RERUNS = ("UCSC_HPRC_ONT_Year1_R10", "UCSC_HPRC_NANOPORE_YEAR2_R10", "UCSC_HPRC_NANOPORE_YEAR3_R10",
          "UCSC_HPRC_PLUS_nanopore_R10")                   # HPRC's R10.4.1 runs of people first read with R9.4.1
TOPUP = "HPRC_25X_100KB_TOPUP"
BUCKET = "https://s3-us-west-2.amazonaws.com/human-pangenomics/"
SMN = v.LOCI["SMN"]
SHARED, IDENTITY = 5000, 0.95       # bases of a molecule that must match a gene window, and how well
SHARE, SUPPORT = 0.15, 5           # least share (one copy in four is 25%) and least number of molecules with a change
PEOPLE, JUDGED, WRONG, FOUND = 8, 60, 0.05, 0.8  # the check: least people, least judged claims, most wrong, least found
CLOSER, PLACES = 0.03, 50           # how much closer another person may be to a run, and the least places compared
WRONG_CLAIM = "wrong_copy", "over_placed", "false_call"
STRAND = 0.05                       # least probability of the split over the two strands
PART = 64 << 20


def run_name(path):
    """A run's name without its base-calling, and the version of the base-caller."""
    name = path.rsplit("/", 1)[-1]
    version = re.search(r"_dorado(\d+(?:\.\d+)*)", name)
    return re.sub(r"_dorado.*|\.bam$", "", name), tuple(map(int, version[1].split("."))) if version else ()


def run_lists(listing, used):
    """{person: [(size, key)]} of the new R10.4.1 runs, for people with at least one rerun set.

    listing: [(size, key)]. used: names of the runs in the Release 2 index. Of two base-callings the newest counts.
    """
    best, rerun = defaultdict(dict), set()
    for size, key in listing:
        submission = key.split("--")[-1].split("/")[0]
        who = re.search(r"(?:HG|NA|GM)(\d{5})", key)
        if submission not in (*RERUNS, TOPUP) or not key.endswith(".bam") or not who:
            continue
        who = who[0].replace("GM", "NA")
        name, version = run_name(key)
        if name in used:
            raise ValueError("a run of a rerun set is in the Release 2 index")
        if submission != TOPUP:
            rerun.add(who)
        best[who][name] = max(best[who].get(name, ((), 0, "")), (version, size, key))
    return {who: [x[1:] for _, x in sorted(best[who].items())] for who in rerun}


def choose(anchored, roles, runs, genotyped, key):
    """The people the rule allows, in the order of their keyed digest."""
    return sorted((set(anchored) & set(runs) & set(genotyped)) - set(roles),
                  key=lambda i: e.keyed_digest(key, ["smn long reads", i]))


def do_choose(a):
    e.outside_repo(a.out, Path(__file__).resolve().parents[4])
    index = list(csv.DictReader(open(a.index)))
    if not index:
        raise ValueError("empty Release 2 index")
    listing = [(int(s), k) for s, k, *_ in csv.reader(open(a.listing), delimiter="\t")]
    runs = run_lists(listing, {run_name(r["filename"])[0] for r in index})
    first = defaultdict(set)
    for r in index:
        first[r["sample_id"]].add(r["sequencing_chemistry"])
    runs = {i: r for i, r in runs.items() if first[i] == {"R941"}}
    anchored = {p["id"] for p in map(json.loads, open(a.people)) if p["locus"] == "SMN"}
    role = dict(line.rstrip("\n").split("\t")[:2] for line in open(a.roles))
    if a.role:                       # people with this role in the old pilot, instead of those without any
        anchored &= {i for i, r in role.items() if r == a.role}
    roles = {i for i, r in role.items() if r != a.role}
    able = choose(anchored, roles, runs, set().union(*map(e.read_index, a.genotyped)), e.custodian_key(a.key))
    for n, who in enumerate(able, 1):
        lines = []
        for size, path in runs[who]:
            head = subprocess.run(["curl", "-sSfI", BUCKET + path], capture_output=True, text=True, check=True).stdout
            etag = re.search(r'(?im)^etag: "([^"]+)"', head)[1]
            if int(re.search(r"(?im)^content-length: (\d+)", head)[1]) != size:
                raise ValueError("a file has changed since it was listed")
            lines.append(f"{BUCKET}{path}\t{size}\t{etag}\n")
        (a.out / str(n)).mkdir(parents=True, exist_ok=True)
        (a.out / str(n) / "runs.tsv").write_text("".join(lines))
        (a.out / str(n) / "person.txt").write_text(who + "\n")
    print(json.dumps({"anchored_at_smn": len(anchored), "with_new_runs": len(anchored & set(runs)),
                      "allowed_by_the_rule": len(able), "people_with_new_runs": len(runs)}))


def window(gene):
    s, t = SMN["genes"][gene]
    return s - SMN["flank"], t + SMN["flank"]


def do_targets(a):
    """GENE.fa for each gene with 10 kb on both sides, and find.fa: these and single-copy sequence beside SMN."""
    a.out.mkdir(parents=True, exist_ok=True)
    every = ""
    places = {g: window(g) for g in SMN["genes"]} | {f"beside{n}": x for n, x in enumerate(SMN["sides"])}
    for name, (s, t) in places.items():
        fasta = f">{name}\n{v.fetch(v.GRCH38, SMN['contig'], s, t)}\n"
        (a.out / f"{name}.fa").write_text(fasta)
        every += fasta
    (a.out / "find.fa").write_text(every)


def read_fasta(path):
    name, *lines = Path(path).read_text().split("\n")
    return name[1:], "".join(lines)


def do_stream(a, out=sys.stdout.buffer):
    """One file in parts, fetched side by side and written in order. Stops when the file is not the listed one."""
    def part(at):
        end = min(at + PART, a.size) - 1
        for wait in (1, 5, 20, 60, 0):
            got = subprocess.run(["curl", "-sSf", "--max-time", "300", "-H", f'If-Match: "{a.etag}"',
                                  "-r", f"{at}-{end}", a.url], capture_output=True)
            if got.returncode == 0 and len(got.stdout) == end - at + 1:
                return got.stdout
            time.sleep(wait)
        raise RuntimeError(f"part at {at} not complete: {got.stderr.decode()[-200:]}")
    start, digest, waiting, todo = time.time(), hashlib.sha256(), [], iter(range(0, a.size, PART))
    with ThreadPoolExecutor(a.threads) as pool:
        while True:
            while len(waiting) < 2 * a.threads and (at := next(todo, None)) is not None:
                waiting.append(pool.submit(part, at))
            if not waiting:
                break
            data = waiting.pop(0).result()
            digest.update(data)
            out.write(data)
    out.flush()
    a.log.write_text(json.dumps({"bytes": a.size, "seconds": round(time.time() - start), "sha256": digest.hexdigest()}))


class Alignment:
    """One line of a SAM file with = and X in its CIGAR."""

    def __init__(self, line):
        f = line.rstrip("\n").split("\t")
        self.fields, self.name, self.flag, self.target = f, f[0], int(f[1]), f[2]
        self.start, self.seq = int(f[3]) - 1, f[9]
        self.steps = [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", f[5])]

    def walk(self):
        """(operation, position in the target, position in the read as written, length)"""
        t, q = self.start, 0
        for n, op in self.steps:
            yield op, t, q, n
            t += n * (op in "=XMDN")
            q += n * (op in "=XMISH")

    def covers(self, at):
        return self.start <= at < self.start + sum(n for n, op in self.steps if op in "=XMDN")

    def matches(self):
        return sum(n for n, op in self.steps if op == "=")

    def identity(self):
        """Matches over matches, changed bases, and insertions and deletions counted once each."""
        return self.matches() / max(1, sum(n if op in "=X" else 1 for n, op in self.steps if op in "=XID"))

    def span(self):
        got = [(q, q + n) for op, _, q, n in self.walk() if op == "="]
        return got[0][0], got[-1][1]

    def stretch(self, lo, hi):
        """The part of the read that lies on [lo, hi) of the target, or None."""
        got = [(q + max(0, lo - t), q + min(n, hi - t)) for op, t, q, n in self.walk()
               if op in "=X" and t < hi and t + n > lo]
        return (got[0][0], got[-1][1]) if got else None

    def differences(self, a, b):
        """Changed bases, insertions and deletions between two positions of the read. An indel is one."""
        return sum(max(0, min(q + n, b) - max(q, a)) if op == "X" else a <= q < b
                   for op, _, q, n in self.walk() if op in "XID")

    def bases(self, places):
        """{place: base} at the sorted places of the target that the read covers."""
        return {at: self.seq[q + at - t] for op, t, q, n in self.walk() if op in "=X"
                for at in places[bisect_left(places, t):bisect_left(places, t + n)]}


def alignments(paths):
    for path in paths:
        with open(path) as f:
            for line in f:
                if line[0] != "@" and line.split("\t", 3)[2] != "*":
                    yield Alignment(line)


def fits(x):
    return x.matches() >= SHARED and x.identity() >= IDENTITY


def do_fit(a):
    """Only the alignments that fit. Repeats that also lie elsewhere in the genome would fill the disk."""
    for line in sys.stdin:
        if line[0] != "@" and line.split("\t", 3)[2] != "*" and fits(Alignment(line)):
            sys.stdout.write(line)


def do_keep(a):
    """reads.fq with every molecule that has a part fitting a window of any gene sought. Takes the output of `fit`."""
    genes, kept, bases, depth = SMN["genes"], {}, 0, defaultdict(int)
    for x in alignments(a.sam):
        depth[x.target] += x.matches()
        if x.target[:6] != "beside" and x.name not in kept:    # every line holds the whole molecule (minimap2 -Y)
            seq, qual = (v.revcomp(x.seq), x.fields[10][::-1]) if x.flag & 16 else (x.seq, x.fields[10])
            kept[x.name] = f"@{x.name}\n{seq}\n+\n{qual}\n"
            bases += len(seq)
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "reads.fq").write_text("".join(kept.values()))
    beside = [depth[f"beside{n}"] / (t - s) for n, (s, t) in enumerate(SMN["sides"])]
    copies = 2 * sum(depth[g] / (window(g)[1] - window(g)[0]) for g in genes) / max(1e-9, sum(beside) / len(beside))
    print(json.dumps({"molecules": len(kept), "bases": bases, "depth_beside_smn": [round(d, 1) for d in beside],
                      "copies_by_depth": round(copies, 2)}))


def closest(counts, genotypes):
    """{person: mean distance between the share of the second base in the reads and the person's genotype}.

    counts: {position: (first, second)}. genotypes: {position: {person: copies of the second base, 0 to 2}}.
    """
    off = defaultdict(list)
    for at, (one, two) in counts.items():
        if one + two >= 5:
            for who, n in genotypes[at].items():
                off[who].append(abs(two / (one + two) - n / 2))
    return {who: sum(x) / len(x) for who, x in off.items()}


def belongs(off, person, places):
    """Is this run the person's? off: closest(). Nobody else may fit it better by more than CLOSER."""
    return places >= PLACES and person in off and off[person] <= min(off.values()) + CLOSER


def do_identity(a):
    """For each run, how far it is from the person's published genotypes, how many people are closer, and if it is used."""
    lines = csv.reader(open(a.genotypes), delimiter="\t")
    people, site = next(lines)[3:], {}
    for pos, one, two, *g in lines:
        n = [x.count("1") for x in g]
        if len(one) == len(two) == 1 and 0.05 <= sum(n) / (2 * len(n)) <= 0.95:
            site[int(pos) - 1] = (one, two, dict(zip(people, n)))
    out = {}
    for path in a.sam:
        counts = defaultdict(lambda: [0, 0])
        for x in alignments([path]):
            if x.target.startswith("beside") and fits(x):
                s, t = SMN["sides"][int(x.target[6:])]
                for at, b in x.bases(sorted(p - s for p in site if s <= p < t)).items():
                    if b in site[at + s][:2]:
                        counts[at + s][b == site[at + s][1]] += 1
        off = closest(counts, {at: g for at, (_, _, g) in site.items()})
        own, places = off.get(a.person), sum(sum(c) >= 5 for c in counts.values())
        out[Path(path).name] = {"usable": belongs(off, a.person, places), "places": places, "distance": own,
                                "people_closer": own is not None and sum(d < own for d in off.values()),
                                "next_distance": min((d for w, d in off.items() if w != a.person), default=None)}
    a.out.write_text(json.dumps(out, indent=1))


def name_molecule(one, two):
    """"SMN1", "SMN2" or None: the gene with at least MARGIN fewer differences over the part of the 10 kb after the gene
    that the molecule covers. one, two: the same molecule on the window of SMN1 and on that of SMN2."""
    cover = []
    for x, gene in ((one, "SMN1"), (two, "SMN2")):
        s, t = SMN["genes"][gene]
        cover.append(x.stretch(SMN["flank"] + t - s, 2 * SMN["flank"] + t - s))
    if None in cover:
        return None
    a, b = max(c[0] for c in cover), min(c[1] for c in cover)
    n = one.differences(a, b), two.differences(a, b)
    return "SMN1" if n[0] + v.MARGIN <= n[1] else "SMN2" if n[1] + v.MARGIN <= n[0] else None


def pairs(one, two):
    """Every fitting part of a molecule on SMN1's window, with the part on SMN2's that shares most of its bases."""
    other = defaultdict(list)
    for x in two:
        if fits(x):
            other[x.name, x.flag & 16].append((x.span(), x))
    for x in one:
        if fits(x):
            (s, t), best = x.span(), (0, None)
            for (a, b), y in other[x.name, x.flag & 16]:
                best = max(best, (min(t, b) - max(s, a), y), key=lambda z: z[0])
            if best[1]:
                yield x, best[1]


def do_name(a):
    """GENE.sam and unknown.sam (on SMN1's window). A molecule that holds two copies of the gene becomes two reads."""
    size = {g: window(g)[1] - window(g)[0] for g in SMN["genes"]}
    out = {k: [f"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:{g}\tLN:{size[g]}\n@RG\tID:1\tSM:person\n"]
           for k, g in (("SMN1", "SMN1"), ("SMN2", "SMN2"), ("unknown", "SMN1"))}
    seen, count, after = defaultdict(int), defaultdict(int), defaultdict(int)
    for one, two in pairs(*(list(alignments([p])) for p in (a.smn1, a.smn2))):
        gene = name_molecule(one, two)
        f = list((two if gene == "SMN2" else one).fields)
        seen[f[0]] += 1
        f[0], f[1], f[4] = f"{f[0]}/{seen[f[0]]}", str(int(f[1]) & 16), "60"
        out[gene or "unknown"].append("\t".join([*f[:11], "RG:Z:1"]) + "\n")
        count[gene or "unknown"] += 1
        s, t = SMN["genes"]["SMN1"]
        covered = one.stretch(SMN["flank"] + t - s, 2 * SMN["flank"] + t - s)
        after["none of the 10 kb" if not covered else "part of the 10 kb"] += gene is None
    a.out.mkdir(parents=True, exist_ok=True)
    for k, lines in out.items():
        (a.out / f"{k}.sam").write_text("".join(lines))
    print(json.dumps({"parts_named": dict(count), "unnamed_with": dict(after),
                      "molecules_with_two_copies": sum(n > 1 for n in seen.values())}))


def plain(seq, at, ref, alt):
    """The change without shared bases, an insertion or deletion moved left as far as it goes: variant_count's form."""
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        at, ref, alt = at + 1, ref[1:], alt[1:]
    while bool(ref) != bool(alt) and at and seq[at - 1] == (ref or alt)[-1]:
        at -= 1
        ref, alt = (seq[at] + x[:-1] if x else x for x in (ref, alt))
    return at, ref, alt


def one_strand(support, cover):
    """Whether a change sits on one strand's molecules more than chance explains (Fisher's exact test, two-sided).

    The base-caller makes some errors on one strand only. Molecules of the gene itself come from both alike.
    """
    n, k = len(cover), len(support)
    f, a = sum(not x.flag & 16 for x in cover), sum(not x.flag & 16 for x in support)
    p = [comb(f, i) * comb(n - f, k - i) for i in range(k + 1)]
    return sum(x for x in p if x <= p[a]) < STRAND * comb(n, k)


def counted_bases(seq, molecules, lo, hi):
    """{(position, ref, alt): (molecules with it, molecules there)}: changed bases by count alone, on [lo, hi).

    The caller allows for two sequences. A gene with three or four copies can have more, and it then leaves some out.
    """
    there, seen = defaultdict(list), defaultdict(list)
    for x in molecules:
        for op, t, q, n in x.walk():
            if op in "=X":
                for i in range(max(0, lo - t), min(n, hi - t)):
                    there[t + i].append(x)
                    if op == "X":
                        seen[t + i, seq[t + i], x.seq[q + i]].append(x)
    return {k: (len(m), len(there[k[0]])) for k, m in seen.items()
            if len(m) >= max(SUPPORT, SHARE * len(there[k[0]])) and not one_strand(m, there[k[0]])}


def gene_rows(gene, seq, at0, lo, hi, vcf, molecules):
    """Rows of `table` for one gene. seq: its window, which starts at position at0. The gene lies on [lo, hi) of it."""
    rows, called, by_name = [], set(), {x.name: x for x in molecules}
    for line in vcf:
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        sample = dict(zip(f[8].split(":"), f[9].split(":")))
        depths = sample["AD"].split(",")
        for n, alt in enumerate(f[4].split(","), 1):
            if str(n) not in re.split(r"[/|]", sample["GT"]) or not set(alt) <= set("ACGT"):
                continue
            at, ref, new = plain(seq, int(f[1]) - 1, f[3], alt)
            called.add((at, ref, new))
            if molecules and len(ref) != len(new) and "," not in f[4]:
                support = [by_name[i] for i in sample["ALTREADS"].split(",")]
                if one_strand(support, {*support, *(x for x in molecules if x.covers(at))}):
                    continue
            if lo <= at and at + len(ref) <= hi:
                rows.append([gene, at0 + at, ref, new, depths[n], sum(map(int, depths)), sample["GT"], f[6]])
    for (at, ref, new), n in counted_bases(seq, molecules, lo, hi).items():
        if (at, ref, new) not in called:
            rows.append([gene, at0 + at, ref, new, *n, "", "COUNTED"])
    return rows


def write_table(path, rows):
    with open(path, "w", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(["gene", "position", "ref", "alt", "molecules", "molecules_here", "genotype", "filter"])
        out.writerows(sorted(rows))


def do_table(a):
    """One row per change inside a gene, with its molecules. Gene "unknown": unnamed molecules, at SMN1's position.

    With --named (what `name` wrote), bases the caller leaves out are added by count, and insertions and deletions of
    one strand dropped. The caller then has to write the names of the molecules (longcallD --out-var-rnames).
    """
    rows = []
    for gene, path in (("SMN1", a.smn1), ("SMN2", a.smn2), ("unknown", a.unknown)):
        frame = "SMN1" if gene == "unknown" else gene
        seq, (s, t) = read_fasta(a.targets / f"{frame}.fa")[1], SMN["genes"][frame]
        molecules = list(alignments([a.named / f"{gene}.sam"])) if a.named else []
        with open(path) as vcf:
            rows += gene_rows(gene, seq, window(frame)[0], SMN["flank"], SMN["flank"] + t - s, vcf, molecules)
    write_table(a.out, rows)


def other_gene_reads_so(change, x, y, others=()):
    """Whether gene x with the change reads like gene y at the same place, so that the change only names the gene.
    others: changes that are made as well where they lie in the 15 bases on either side."""
    lo, hi = max(0, change[0] - 15), change[0] + len(change[1]) + 15
    here = sorted({change, *(c for c in others if lo <= c[0] and c[0] + len(c[1]) <= hi)})
    if any(b[0] < a[0] + len(a[1]) or b[0] == a[0] and not b[1] for a, b in zip(here, here[1:])):
        return False          # two of them can't stand on one molecule
    while others and lo and y.from_frame.get(x.to_frame.get(lo)) is None:
        lo -= 1               # the place itself is missing in the other gene
    at = y.from_frame.get(x.to_frame.get(lo))
    return at is not None and match.spell(x.seq, here, lo, hi) in y.seq[max(0, at - 20):at + hi - lo + v.SMALL + 20]


def as_predictions(calls, wins, together=False):
    """Rows of `table` in the form match.py reads. An unnamed molecule's change has no copy and lies on the first gene.

    Unnamed molecules only add what named ones do not show. Where the genes differ, their base says nothing new.
    together: ask this also of unnamed changes that lie close together. The SMN study was counted without it.
    """
    out, first = [], next(iter(wins))
    for n, r in enumerate(calls):
        at, contig = int(r["position"]), wins[first if r["gene"] == "unknown" else r["gene"]].contig
        if max(len(r["ref"]), len(r["alt"])) < v.SMALL:
            out.append({"prediction_key": f"{r['gene']}.{n:04d}", "endpoint": "smn.small_variant", "value": "present",
                        "status": "called", "dose": None, "phase_set": None, "haplotypes": None,
                        "copy_key": None if r["gene"] == "unknown" else r["gene"],
                        "variant": {"build": "GRCh38", "contig": contig, "start": at, "end": at + len(r["ref"]),
                                    "ref": r["ref"], "alt": r["alt"], "strand": "+"}})
    image = {}
    near = [match.trim(wins[first], p["variant"]) for p in out if not p["copy_key"]] if together else []
    for p in out:
        w = wins[p["copy_key"] or first]
        change = match.trim(w, p["variant"])
        moved = {g: match.transfer(change, w, y) for g, y in wins.items() if y is w or p["copy_key"] or not (
            other_gene_reads_so(change, w, y) or near and other_gene_reads_so(change, w, y, near))}
        image[p["prediction_key"]] = {(g, match.shifts(wins[g].seq, x)[0]) for g, x in moved.items() if x}
    named = set().union(*(image[p["prediction_key"]] for p in out if p["copy_key"]))
    return [p for p in out if p["copy_key"] or len(image[p["prediction_key"]]) == len(wins)
            and not image[p["prediction_key"]] & named]


def compare(person, calls, windows):
    """match.py's rows for one person's table against their assembly, each with "indel" or "one base"."""
    reference, mask = person_reference.rows("SMN", "person", person, windows, "smn_long_reads")
    wins = {w["copy_key"]: match.Window(w) for w in windows}
    predictions = as_predictions(calls, wins)
    variant = {r[k]: r["variant"] for k, rs in (("unit_key", reference), ("prediction_key", predictions)) for r in rs}
    out = match.match_window(wins, reference, predictions, mask["intervals"])
    for r in out:
        x = [variant[k] for k in r["truth_keys"] or r["prediction_keys"]]
        r["kind"] = "one base" if all(len(y["ref"]) == len(y["alt"]) == 1 for y in x) else "indel"
    return out


def in_reference(kind):
    """Whether a class of match.py stands for a change that the reference has on a known gene."""
    return kind.startswith("missed") or kind in ("correct_copy", "wrong_copy", "over_placed", "unassigned",
                                                 "placement_unverified")


def gate(people):
    """The check of FRONTIER_SMN_LONG_READS.md. people: for each person the classes of `compare` and their copies."""
    right, wrong, checkable, crowded = [], [], [], 0
    for classes, copies in people:
        n = Counter(classes)
        right.append(n["correct_copy"])
        wrong.append(sum(n[c] for c in WRONG_CLAIM))
        checkable.append(sum(k for c, k in n.items() if in_reference(c)))
        crowded += max(Counter(c[1] for c in copies).values()) > 2
    return {**verdict(right, wrong, checkable),
            "people_with_three_copies_of_a_gene": crowded if crowded > 4 else "too few to say"}


def verdict(right, wrong, checkable):
    """The two numbers with their intervals over people. One count for each person in each list."""

    def shares(who):
        judged, found = sum(right[i] + wrong[i] for i in who), [right[i] / checkable[i] for i in who if checkable[i]]
        return sum(wrong[i] for i in who) / max(judged, 1), sum(found) / max(len(found), 1)

    n, rng = len(right), random.Random(1)
    drawn = zip(*(shares(rng.choices(range(n), k=n)) for _ in range(10000)))
    limits = [[round(x, 4) for x in (sorted(d)[250], sorted(d)[9749])] for d in map(list, drawn)]
    bad, found = shares(range(n))
    judged = sum(right) + sum(wrong)
    result = "pass" if bad <= WRONG and found >= FOUND else "fail"
    return {"result": "open" if n < PEOPLE or judged < JUDGED else result, "people": n,
            "judged_claims": judged, "wrong": round(bad, 4), "wrong_interval": limits[0],
            "found": round(found, 4), "found_interval": limits[1]}


def do_compare(a):
    """Counts over all people together. DIR: what one run left, with person.txt. Rows per person go to --out."""
    e.outside_repo(a.out, Path(__file__).resolve().parents[4])
    people = {p["id"]: p for p in map(json.loads, open(a.people)) if p["locus"] == "SMN"}
    windows = [json.loads(line) for line in open(a.windows)]
    kinds, seen, absent = {"one base": Counter(), "indel": Counter()}, Counter(), Counter()
    judged = []
    with open(a.out, "w") as f:
        for d in map(Path, a.dir):
            person = people[(d / "person.txt").read_text().strip()]
            rows = compare(person, csv.DictReader(open(d / "calls.tsv"), delimiter="\t"), windows)
            if person["mask_reason"] == "complete":
                judged.append(([r["class"] for r in rows], person["copies"]))
            for r in rows:
                kinds[r["kind"]][r["class"]] += 1
                f.write(json.dumps({"dir": d.name, **r}) + "\n")
            named = json.loads((d / "name.json").read_text())["parts_named"]
            seen.update(named)
            if person["mask_reason"] == "complete":       # every copy of a gene is known
                absent.update({g: named.get(g, 0) for g in set(SMN["genes"]) - {c[1] for c in person["copies"]}})
    print(json.dumps({"people": len(a.dir), "changes": kinds, "molecules_named": seen,
                      "molecules_named_for_a_gene_the_person_lacks": sum(absent.values()),
                      "check": gate(judged)}, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="what", required=True)
    parts = {k: sub.add_parser(k) for k in ("choose", "targets", "stream", "fit", "keep", "identity", "name", "table",
                                                "compare")}
    for k, names in {"choose": ("people", "roles", "listing", "index", "key", "out"), "targets": ("out",),
                     "keep": ("out",), "identity": ("genotypes", "out"), "name": ("out",),
                     "table": ("targets", "out"), "compare": ("people", "windows", "out")}.items():
        for n in names:
            parts[k].add_argument(f"--{n}", type=Path, required=True)
    parts["choose"].add_argument("--role")
    parts["choose"].add_argument("--genotyped", type=Path, nargs="+", required=True)
    parts["identity"].add_argument("--person", required=True)
    for n, kind in (("url", str), ("size", int), ("etag", str), ("log", Path)):
        parts["stream"].add_argument(n, type=kind)
    parts["stream"].add_argument("--threads", type=int, default=8)
    for k in ("keep", "identity"):
        parts[k].add_argument("sam", nargs="+")
    parts["compare"].add_argument("dir", nargs="+")
    parts["table"].add_argument("--named", type=Path)
    for k in ("name", "table"):
        for n in ("smn1", "smn2", *(["unknown"] if k == "table" else [])):
            parts[k].add_argument(n, type=Path)
    a = ap.parse_args()
    globals()[f"do_{a.what}"](a)


if __name__ == "__main__":
    main()
