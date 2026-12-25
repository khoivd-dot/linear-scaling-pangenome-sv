#!/usr/bin/env python3
"""Gene benchmark B06: match one arm's calls to an independent reference at duplicated gene copies.

Used by score.py. The rules are fixed in docs/frontier/FRONTIER_GENE_SCORING.md:
  1. a change is compared as sequence, by applying it to a local window between vetted anchors, so shifted,
     split and merged records of one allele are equal;
  2. sequence matches are found on every homologous copy before the copy a method claims is looked at;
  3. copies are then settled one to one. A method that reports a change on more copies than carry it gets
     detection credit and no copy credit (over_placed).
Takes schema.py "reference" and "prediction" rows and returns "match" rows. The class field is one of
  per reference unit   correct_copy  wrong_copy  over_placed  placement_unverified  unassigned
                       detected (the reference does not know the copy)  missed.<reason>
                       negative: confirmed_negative  false_positive  negative_unanswered.<reason>
                       no label: positive_unverified  unresolved  out_of_scope
  per leftover claim   false_call  unverified_call  conflict_call  out_of_scope
"""
import collections
import itertools

COMP = str.maketrans("ACGTN", "TGCAN")
SV_MIN = 50        # bp; the longer allele decides small variant or SV
# the next three were chosen on 22q11.2 development calls (FRONTIER_GENE_SCORING.md) and are checked again on SMN
CLUSTER_GAP = 10   # bp; changes further apart than this (after shifting) are never matched jointly
MAX_ITEMS = 6      # changes per side in one joint search; larger clusters are flagged, never guessed
JOIN_GAP = 10      # unmatched calls this close on one copy count as one false call
SV_RULE = {"refdist": 500, "pctsize": 0.7, "pctseq": 0.7}   # the repository's Truvari settings, here one to one
ALSO = "also_on_a_gene_without_position"   # copy_evidence.py: read on another gene too, where the change has no place
FOUND = ("correct_copy", "wrong_copy", "over_placed", "placement_unverified", "unassigned", "detected")


def must(ok, why):
    if not ok:
        raise ValueError(why)


def revcomp(s):
    return s.translate(COMP)[::-1]


class Window:
    """One copy of a homologous window. blocks are ungapped [local start, frame start, length] pieces that place
    this copy in the frame its homologous copies share; strand '-' runs against the frame."""

    def __init__(self, row):
        self.copy, self.contig, self.start = row["copy_key"], row["contig"], row["start"]
        self.seq, self.flip = row["sequence"].upper(), row["strand"] == "-"
        self.end = self.start + len(self.seq)
        must(self.seq and set(self.seq) <= set("ACGTN"), f"window {self.copy}: sequence must be ACGTN")
        self.to_frame, self.from_frame = {}, {}
        for a, f, n in row["blocks"]:
            must(n > 0 <= a and a + n <= len(self.seq), f"window {self.copy}: block outside the window")
            for i in range(n):
                p, q = a + i, f + (n - 1 - i if self.flip else i)
                must(p not in self.to_frame and q not in self.from_frame, f"window {self.copy}: blocks overlap")
                self.to_frame[p], self.from_frame[q] = q, p


# ---- one change as (local start, ref, alt) ----

def trim(w, v):
    """A schema variant in window w's local coordinates, without shared ends."""
    ref, alt, s = v["ref"].upper(), v["alt"].upper(), v["start"] - w.start
    must(w.seq[s:s + len(ref)] == ref, f"reference allele mismatch at {v['contig']}:{v['start']}")
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt, s = ref[1:], alt[1:], s + 1
    return s, ref, alt


def shifts(seq, e):
    """Every equivalent placement of a pure insertion or deletion, leftmost first."""
    s, ref, alt = e
    if ref and alt:
        return [e]
    x = ref or alt
    while s > 0 and seq[s - 1] == x[-1]:
        x, s = x[-1] + x[:-1], s - 1
    out = []
    while True:
        out.append((s, x, "") if ref else (s, "", x))
        end = s + len(ref)
        if end >= len(seq) or seq[end] != x[0]:
            return out
        x, s = x[1:] + x[0], s + 1


def overlap(a, b):
    """Whether two changes on one haplotype contradict each other."""
    (s, r, _), (t, q, _) = sorted((a, b), key=lambda e: (e[0], len(e[1])))
    if not r:
        return s == t and not q   # two insertions between the same bases have no defined order
    return t < s + len(r)


def spell(seq, edits, lo=0, hi=None):
    """seq[lo:hi] with non-overlapping edits applied."""
    out, p = [], lo
    for s, ref, alt in sorted(edits, key=lambda e: (e[0], len(e[1]))):
        out += [seq[p:s], alt]
        p = s + len(ref)
    return "".join(out) + seq[p:hi]


def transfer(e, x, y, loose=False):
    """Change e of copy x at the homologous place of copy y, or None where the copies do not align or their
    reference bases differ. loose (SVs) asks only that both ends align."""
    if x is y:
        return e
    for s, ref, alt in shifts(x.seq, e):
        n = len(ref)
        want = [p for p in range(s, s + n)] if ref else [p for p in (s - 1, s) if 0 <= p < len(x.seq)]
        got = [y.from_frame.get(x.to_frame.get(p)) for p in (want[:1] + want[-1:] if loose and ref else want)]
        if x.flip != y.flip:
            got.reverse()
            alt = revcomp(alt)
            ref = revcomp(ref)
        if None in got:
            continue
        if loose and ref:
            if got[0] <= got[-1]:
                return got[0], y.seq[got[0]:got[-1] + 1], alt
        elif ref:
            if got == list(range(got[0], got[0] + n)) and y.seq[got[0]:got[0] + n] == ref:
                return got[0], ref, alt
        elif len(got) == 1:   # insertion at the very end of a window
            return (0 if got[0] == 0 else len(y.seq)), "", alt
        elif got[1] - got[0] == 1:
            return got[1], "", alt
    return None


def span(seq, e):
    """Local interval any equivalent placement can touch; an insertion needs both its flanking bases."""
    p = shifts(seq, e)
    lo, hi = p[0][0], p[-1][0] + len(e[1])
    return (lo, hi) if e[1] else (max(0, lo - 1), min(len(seq), hi + 1))


# ---- SV similarity ----

def edit_distance(a, b):
    """Levenshtein distance, bit-parallel (Myers 1999, Hyyro 2003) on Python integers."""
    if not a or not b:
        return len(a) + len(b)
    peq, full, top = collections.defaultdict(int), (1 << len(a)) - 1, 1 << (len(a) - 1)
    for i, c in enumerate(a):
        peq[c] |= 1 << i
    pv, mv, d = full, 0, len(a)
    for c in b:
        eq = peq[c]
        xv, xh = eq | mv, ((((eq & pv) + pv) ^ pv) | eq) & full
        ph, mh = (mv | ~(xh | pv)) & full, pv & xh
        d += bool(ph & top) - bool(mh & top)
        ph, mh = ((ph << 1) | 1) & full, (mh << 1) & full
        pv, mv = (mh | ~(xv | ph)) & full, ph & xv
    return d


def similar(a, b, least):
    n = max(len(a), len(b))
    return n == 0 or 1 - edit_distance(a, b) / n >= least


def sv_kind(e, least):
    _, ref, alt = e
    if ref and alt and similar(revcomp(ref), alt, least) and not similar(ref, alt, least):
        return "INV"
    return "DEL" if len(ref) > len(alt) else "INS" if len(alt) > len(ref) else "SUB"


def sv_close(seq, a, b, rule):
    """Distance if two SVs are the same event under the tolerant rule, else None."""
    a, b = shifts(seq, a)[0], shifts(seq, b)[0]
    far = max(abs(a[0] - b[0]), abs(a[0] + len(a[1]) - b[0] - len(b[1])))
    if far > rule["refdist"] or sv_kind(a, rule["pctseq"]) != sv_kind(b, rule["pctseq"]):
        return None
    for x, y in ((a[1], b[1]), (a[2], b[2])):
        if min(len(x), len(y)) < rule["pctsize"] * max(len(x), len(y)) or not similar(x, y, rule["pctseq"]):
            return None
    return far


def one_to_one(edges):
    """Largest one-to-one set of (distance, truth key, call key) edges, nearest tried first."""
    near, took = collections.defaultdict(list), {}
    for _, t, c in sorted(edges):
        near[t].append(c)

    def place(t, seen):
        for c in near[t]:
            if c not in seen:
                seen.add(c)
                if c not in took or place(took[c], seen):
                    took[c] = t
                    return True
        return False

    for t in dict.fromkeys(t for _, t, _ in sorted(edges)):
        place(t, set())
    return [(t, c) for c, t in took.items()]


# ---- sequence matching on one strand ----

def together(items):
    """Whether records share a haplotype: True, False, or None when nobody knows (no phase, or different phase sets)."""
    known = [i["haps"] for i in items if i["haps"] and "*" not in i["haps"]]
    if known and not set.intersection(*known):
        inside = collections.defaultdict(list)   # labels of two phase sets cannot be compared
        for haps in known:
            if len({s for s, _ in haps}) == 1:
                inside[min(haps)[0]].append(haps)
        return False if any(not set.intersection(*x) for x in inside.values()) else None
    return None if any(not i["haps"] for i in items) else True


def subsets(items, seq, lo, hi):
    """Sequence spelled -> [(records that jointly spell it, whether their phase is known)]."""
    out = collections.defaultdict(list)
    for k in range(1, len(items) + 1):
        for c in itertools.combinations(items, k):
            phase = k == 1 or together(c)
            if phase is not False and not any(overlap(a["at"], b["at"]) for a, b in itertools.combinations(c, 2)):
                out[spell(seq, [i["at"] for i in c], lo, hi)].append((frozenset(i["key"] for i in c), phase))
    return out


def whole(items, seq, lo, hi):
    """What all records of a cluster spell together, or None if they cannot sit on one haplotype."""
    if together(items) is False or any(overlap(a["at"], b["at"]) for a, b in itertools.combinations(items, 2)):
        return None
    return spell(seq, [i["at"] for i in items], lo, hi)


def pair_up(truth, calls, seq, rule=None):
    """Disjoint, smallest groups of reference units and call records that spell the same sequence. Records without a
    known phase are only taken together when they are all the arm has in the cluster and spell all the reference has.

    Returns [(unit keys, call keys, equivalence rule)] and {(side, key): why it could not be settled}."""
    groups, open_, clusters, end = [], {}, [], None
    for lo, hi, side, i in sorted(((*span(seq, i["at"]), side, i) for side, rows in enumerate((truth, calls))
                                   for i in rows), key=lambda x: (*x[:3], x[3]["key"])):
        if end is None or lo > end + CLUSTER_GAP:
            clusters.append(([], [], [lo, hi]))
        cl = clusters[-1]
        cl[side].append(i)
        cl[2][1] = end = max(hi, cl[2][1])
    for ts, cs, (lo, hi) in clusters:
        every = tuple(ts), tuple(cs)
        one = {shifts(seq, c["at"])[0]: c for c in reversed(cs)}
        done = len(groups)
        for t in list(ts):   # plain matches first, so a dense cluster still gets them
            c = one.pop(shifts(seq, t["at"])[0], None)
            if c:
                groups.append((frozenset([t["key"]]), frozenset([c["key"]]), "same_change"))
                ts.remove(t)
                cs.remove(c)
        if not ts or not cs:
            continue
        # what the plain matches leave over, all of it together; if that fails, the whole cluster without them
        agree = next(((rows, at) for rows, at in (((ts, cs), len(groups)), (every, done))
                      for x in [whole(rows[0], seq, lo, hi)] if x is not None and x == whole(rows[1], seq, lo, hi)), None)
        if agree:
            groups[agree[1]:] = [(*(frozenset(i["key"] for i in rows) for rows in agree[0]), "whole_cluster")]
            continue
        if max(len(ts), len(cs)) > MAX_ITEMS:
            open_.update({(side, i["key"]): "search_limit" for side, rows in enumerate((ts, cs)) for i in rows})
            continue
        a, b, used = subsets(ts, seq, lo, hi), subsets(cs, seq, lo, hi), set()
        found = [(not (p and q), len(t) + len(c), sorted(t), sorted(c)) for h in a.keys() & b.keys()
                 for t, p in a[h] for c, q in b[h]]
        for unphased, _, t, c in sorted(found):
            t, c = frozenset(t), frozenset(c)
            mine = {(0, k) for k in t} | {(1, k) for k in c}
            if mine & used:
                continue
            if unphased:   # it would match if the records were on one haplotype, which nobody has shown
                open_.update({k: "unphased" for k in mine})
            else:
                groups.append((t, c, "joint_sequence"))
                used |= mine
    if rule:
        done = {k for t, _, _ in groups for k in t}, {k for _, c, _ in groups for k in c}
        edges = [(d, t["key"], c["key"]) for t in truth if t["key"] not in done[0]
                 for c in calls if c["key"] not in done[1]
                 for d in [sv_close(seq, t["at"], c["at"], rule)] if d is not None]
        groups += [(frozenset([t]), frozenset([c]), "sv_tolerant") for t, c in one_to_one(edges)]
    return groups, open_


# ---- one window ----

def locate(v, wins):
    """The copy whose window holds a variant, or None."""
    return next((c for c, w in wins.items() if w.contig == v["contig"] and w.start <= v["start"] and v["end"] <= w.end),
                None)


def item(row, key, coords, wins, sv):
    """A row as a change with its images on every homologous copy. coords is the copy its position lies in."""
    w = wins[coords]
    e = trim(w, row["variant"])
    must((max(len(e[1]), len(e[2])) >= SV_MIN) == sv, f"{row[key]}: size does not fit endpoint {row['endpoint']}")
    haps = row["haplotypes"]
    return {"key": row[key], "copy": row["copy_key"], "coords": coords, "e": e, "dose": row["dose"], "row": row,
            "haps": {"*"} if haps == ["*"] else {(row["phase_set"], h) for h in haps or []},
            "image": {c: shifts(y.seq, m)[0] for c, y in wins.items() for m in [transfer(e, w, y, sv)] if m}}


def collapse(calls):
    """Merge records of one change on one copy; find different changes that contradict each other on a haplotype."""
    kept, twin, bad = {}, collections.defaultdict(list), set()
    for c in calls:
        k = (c["copy"], c["coords"], c["image"][c["coords"]])
        a = kept.setdefault(k, c)
        if a is c:
            continue
        twin[a["key"]].append(c["key"])
        apart = a["haps"] and c["haps"] and "*" not in a["haps"] | c["haps"] and not a["haps"] & c["haps"]
        if apart:   # two haplotypes carry it, unless the labels come from two phase sets and may name one haplotype
            one_set = len({s for s, _ in a["haps"] | c["haps"]}) == 1
            a["dose"] = a["dose"] + c["dose"] if one_set and a["dose"] and c["dose"] else None
        elif a["dose"] != c["dose"]:
            a["dose"] = None
        a["haps"] = a["haps"] | c["haps"]
    by = collections.defaultdict(list)
    for c in kept.values():
        by[(c["copy"], c["coords"])].append(c)
    for cs in by.values():
        cs.sort(key=lambda c: c["e"][0])
        for i, a in enumerate(cs):
            for b in cs[i + 1:]:
                if b["e"][0] > a["e"][0] + len(a["e"][1]):
                    break
                if together((a, b)) and overlap(a["e"], b["e"]):
                    bad |= {a["key"], b["key"]}
    return list(kept.values()), twin, bad


def match_window(wins, reference, predictions, masks, status="called", sv=False, rule=None):
    """Match rows (without the identifying columns) for one specimen, endpoint, arm and homologous window.

    wins         copy key -> Window
    reference    schema rows; a variant is placed by its coordinates, its owner is copy_key
    predictions  schema rows of one arm; rows that are not a positive call say why nothing was called there
    masks        [contig, start, end] where the reference is complete, so any other change is false
    status       the arm's execution status for this specimen
    sv, rule     an SV endpoint, and its tolerance (None = exact sequence only)
    """

    def items(rows, key):
        return [item(r, key, locate(r["variant"], wins), wins, sv) for r in rows]

    units = items(reference, "unit_key")
    said = items(predictions, "prediction_key")
    must(status == "called" or not said, f"an arm with status {status} has predictions")
    settled = [u for u in units if u["row"]["resolution"] in ("resolved", "partial")]
    truth = [u for u in settled if u["row"]["value"] == "present"]
    negative = [u for u in settled if u["row"]["value"] == "absent"]
    unknown = [u for u in units if u not in truth and u not in negative]
    must(all(u["copy"] for u in negative), "a verified absence needs its copy")

    def same(a, b):
        """Whether two items are the same change, on whichever copies."""
        return any(b["image"].get(c) == e or rule and c in b["image"] and
                   sv_close(wins[c].seq, e, b["image"][c], rule) is not None for c, e in a["image"].items())

    calls, twin, bad = collapse([p for p in said if p["row"]["value"] == "present"])
    quiet = [p for p in said if p["row"]["value"] != "present"]
    marked = {p["key"] for p in said if ALSO in (p["row"].get("qc_flags") or ())}
    must(not any(q["row"]["value"] == "absent" and q["copy"] in (None, c["copy"]) and q["coords"] == c["coords"]
                 and same(q, c) for q in quiet for c in calls), "one change is called both present and absent")

    # 1. sequence, on every strand (claimed copy, coordinates used) against every copy of the reference
    hit, open_ = collections.defaultdict(dict), {}   # unit key -> {strand: group}
    for strand in sorted({(c["copy"], c["coords"]) for c in calls}, key=str):
        mine = [c for c in calls if (c["copy"], c["coords"]) == strand and c["key"] not in bad]
        found = []
        for owner, y in sorted({(t["copy"], t["coords"]) for t in truth}, key=str):
            moved = [{**c, "at": m} for c in mine
                     for m in [transfer(c["e"], wins[strand[1]], wins[y], sv)] if m]
            ts = [{**t, "at": t["e"]} for t in truth if (t["copy"], t["coords"]) == (owner, y)]
            groups, why = pair_up(ts, moved, wins[y].seq, rule)
            found += groups
            open_.update(why)
        taken = {}   # a call may stand for one change only, on however many copies the reference has it
        for g in sorted(found, key=lambda g: (len(g[1]), len(g[0]), sorted(g[1]), sorted(g[0]))):
            if all(taken.get(c, g[1]) == g[1] for c in g[1]):
                taken.update({c: g[1] for c in g[1]})
                for t in g[0]:
                    hit[t][strand] = g

    def absent(i, copy):
        """Whether the reference shows that this change is not on this copy."""
        if copy not in i["image"] or any(same(i, u) for u in unknown):
            return False
        if any(n["copy"] == copy and same(i, n) for n in negative):
            return True
        w = wins[copy]
        lo, hi = span(w.seq, i["image"][copy])
        return any(c == w.contig and a <= w.start + lo and w.start + hi <= b for c, a, b in masks)

    def silence(u):
        """Why an arm reported nothing for a unit."""
        if status != "called":
            return status
        if any(c["key"] in bad and same(c, u) for c in calls):
            return "conflict"
        if (0, u["key"]) in open_:
            return open_[(0, u["key"])]
        lo, hi = span(wins[u["coords"]].seq, u["e"])
        found = set()
        for q in quiet:
            if q["coords"] == u["coords"] and q["copy"] in (None, u["copy"]):
                a, b = span(wins[q["coords"]].seq, q["e"])
                if same(q, u) or q["row"]["status"] != "called" and a <= lo and hi <= b:
                    found.add("absent" if q["row"]["status"] == "called" else q["row"]["status"])
        return next((s for s in ("failed", "unsupported", "no_call", "absent") if s in found), "no_record")

    out = []
    dose = {c["key"]: c["dose"] for c in calls}

    def emit(cls, unit=None, group=None, keys=()):
        keys = sorted({x for k in (group[1] if group else keys) for x in [k, *twin.get(k, ())]})
        seen = cls in FOUND
        d = {dose[k] for k in group[1]} if group else set()
        out.append({
            "event_group": f"unit:{unit['key']}" if unit else f"call:{keys[0]}",
            "truth_keys": [unit["key"]] if unit else [], "prediction_keys": keys,
            "equivalence_rule": group[2] if group else "none", "class": cls,
            "location_supported": True if seen else False if cls in ("false_call", "false_positive") else None,
            "copy_supported": {"correct_copy": True, "wrong_copy": False, "false_call": False}.get(cls),
            "dosage_supported": d == {unit["dose"]} if cls == "correct_copy" and unit["dose"] and len(d) == 1
            and None not in d else None,
            "phase_supported": None,
            "evidence_state": "unverified" if cls in ("placement_unverified", "unverified_call", "positive_unverified",
                                                      "unresolved") else "verified"})

    # 2. copies, one to one inside each change
    kinds, late = [], {}   # late: calls on a copy too many and their class, joined with their neighbours in step 3
    for t in truth:
        here = [u for u in truth if u["copy"] == t["copy"] is not None and u is not t]
        must(not any(u["coords"] == t["coords"] and u["image"][u["coords"]] == t["image"][t["coords"]] for u in here),
             f"{t['key']}: repeats a change on one copy; give its dose instead")
        # two changes of one copy can look the same on another copy, where the base between them is missing; they stay two changes
        k = next((k for k in kinds if same(k[0], t) and not any(u is x for u in k for x in here)), None)
        if k is None:
            kinds.append([t])
        else:
            k.append(t)
    for k in kinds:
        at = {t["copy"]: t for t in k if t["copy"]}
        loose = [t for t in k if not t["copy"]]

        def group(t, copy, coords=None):
            return next((g for (c, y), g in sorted(hit[t["key"]].items(), key=str)
                         if c == copy and coords in (None, y)), None)

        claimed = {copy for t in k for copy, _ in hit[t["key"]] if copy}
        spare = sorted({y for t in k for copy, y in hit[t["key"]] if not copy})   # calls without a copy
        own = sorted(c for c in at if group(at[c], c))
        extra, unsure = [], []
        for c in sorted(claimed - set(own)):
            (extra if not loose and (c in at or absent(k[0], c)) else unsure).append(c)

        def leftover(copy, coords=None):
            return {x for t in k for (c, y), g in hit[t["key"]].items() if c == copy and coords in (None, y) for x in g[1]}

        for c in sorted(set(at) - set(own)):
            t = at[c]
            for pool, cls in ((extra, "wrong_copy"), (unsure, "placement_unverified")):
                x = next((x for x in pool if group(t, x)), None)
                if x:
                    pool.remove(x)
                    emit(cls, t, group(t, x))
                    break
            else:
                y = next((y for y in spare if group(t, None, y)), None)
                if y:
                    spare.remove(y)
                    emit("unassigned", t, group(t, None, y))
                else:
                    emit("missed." + silence(t), t)
        for c in own:   # with one placement too many, nothing says which one the method got right
            also = not loose and len(at) == 1 and marked & {x for k1 in group(at[c], c)[1] for x in (k1, *twin.get(k1, ()))} \
                and any(o != c and m[0] == w.contig and m[1] < w.end and w.start < m[2] for o, w in wins.items() for m in masks)
            emit("over_placed" if extra or also else "correct_copy", at[c], group(at[c], c))
        for t in loose:
            x = next((x for x in unsure if group(t, x)), None)
            y = next((y for y in spare if group(t, None, y)), None)
            if x:
                unsure.remove(x)
                emit("detected", t, group(t, x))
            elif y:
                spare.remove(y)
                emit("detected", t, group(t, None, y))
            else:
                emit("missed." + silence(t), t)
        late.update(dict.fromkeys((x for c in unsure for x in leftover(c)), "unverified_call"))
        late.update(dict.fromkeys((x for c in extra for x in leftover(c)), "false_call"))
        for y in spare:
            sure = not loose and all(c in at or absent(k[0], c) for c in wins)
            late.update(dict.fromkeys(leftover(None, y), "false_call" if sure else "unverified_call"))

    # 3. calls that match no reference unit on any copy, and those on a copy too many
    used, rest = {x for r in out for x in r["prediction_keys"]}, collections.defaultdict(list)
    for c in calls:
        if c["key"] in late or c["key"] not in used:
            if c["key"] in late:
                cls = late[c["key"]]
            elif any(u["row"]["resolution"] == "out_of_scope" and same(c, u) for u in unknown):
                cls = "out_of_scope"
            elif c["key"] in bad:
                cls = "conflict_call"
            else:
                sure = (1, c["key"]) not in open_ and all(absent(c, w) for w in ([c["copy"]] if c["copy"] else wins))
                cls = "false_call" if sure else "unverified_call"
            rest[(c["copy"], c["coords"], cls)].append(c)
    for (copy, coords, cls), cs in sorted(rest.items(), key=str):
        near, end = [], None
        for lo, hi, x in sorted((*span(wins[coords].seq, c["e"]), c["key"]) for c in cs):
            if near and lo > end + JOIN_GAP:
                emit(cls, keys=near)
                near, end = [], None
            near.append(x)
            end = hi if end is None else max(end, hi)
        emit(cls, keys=near)

    # 4. verified absences and units without a label
    for n in negative:
        hits = [c for c in calls if same(c, n) and (c["copy"] == n["copy"] or c["copy"] is None and any(
            r["class"] == "false_call" and c["key"] in r["prediction_keys"] for r in out))]
        why = silence(n)
        cls = "false_positive" if hits else "confirmed_negative" if why == "absent" else "negative_unanswered." + why
        emit(cls, n, keys=[c["key"] for c in hits])
    for u in unknown:
        hits = [c["key"] for c in calls if same(c, u)]
        scope = u["row"]["resolution"] == "out_of_scope"
        emit("out_of_scope" if scope else "positive_unverified" if hits else "unresolved", u, keys=[] if scope else hits)
    return out
