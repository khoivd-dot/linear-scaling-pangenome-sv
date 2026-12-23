#!/usr/bin/env python3
"""B01 of the gene benchmark (SMN1/SMN2, CYP2D6): which people can support which endpoint, and why the rest cannot.

    eligibility.py fetch  --data DIR                      download the public source files and check their hashes
    eligibility.py screen --data DIR --out DIR --key FILE --run-id ID
        [--reviews TSV] [--aliases TSV] [--exposure TSV] [--expect roster_counts.json]
        prints aggregate counts; writes the identity and eligibility tables (schema.py) to --out as JSON Lines

Custodian only. The source files hold reference labels, so --data, --out and --key must lie outside the repository;
this script reads identifiers from them, never an assay value or a diplotype. It prints counts only. identity.jsonl
links public sample IDs to pseudonyms and stays with the custodian. The key is made on first use; keep it, because
pseudonyms and split digests change without it.

Every check has one of four states: pass, fail, unknown, na (does not apply to the endpoint). An identifier found in
two files says nothing about specimen, coverage or kinship, so those checks stay unknown until a reviewer records a
decision with its evidence. Each stage is therefore counted twice: `confirmed` (every check so far passed) and
`possible` (no check so far failed). Only confirmed units are eligible.

Reviewer files are tab-separated with a header:
  reviews   id, endpoint, check, state, reason, evidence   (id or endpoint may be *; pass and fail need evidence)
  aliases   alias, id, evidence                            (a verified same-donor link, e.g. a GM cell line)
  exposure  used_by, id                                    (who used this person before: `project` for a use in this
            project outside the repository's sample lists, which rules the family out of the final set, or a specialist
            tool, which is only counted; id * means everyone in the 2,504-person index)
"""
import argparse
import csv
import hashlib
import hmac
import json
import os
import re
import secrets
import subprocess
import sys
import urllib.request
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gene_benchmark import schema  # noqa: E402

MANIFEST = Path(__file__).with_name("roster_sources.json")
ID = re.compile(r"(?:NA|HG)\d{5}")
ANY_ID = re.compile(r"\b(?:NA|HG|GM)\d{5}\b|\bHG00[1-7]\b")
# GIAB names of Coriell cell lines: https://github.com/genome-in-a-bottle/about_GIAB (README, read 2026-12-23).
GIAB = {"HG001": "NA12878", "HG002": "NA24385", "HG003": "NA24149", "HG004": "NA24143",
        "HG005": "NA24631", "HG006": "NA24694", "HG007": "NA24695"}
CHECKS = schema.FLOW[1:schema.FLOW.index("eligible")]
REFERENCE_CHECKS = {"orthogonal_evidence_available", "copy_resolved"}
# (source, endpoint), then the states the source's type alone settles: orthogonal_evidence_available, copy_resolved.
# MLPA is an independent assay of combined SMN1+SMN2 dosage, so it needs no copy resolution and gives none. The GeT-RM
# consensus calls and the HPRC assemblies need a per-label review of what they rest on.
SOURCES = {
    ("smn_mlpa", "smn.block_dosage"): (("pass", ""), ("na", "")),
    ("smn_get_rm", "smn.gene_cn"): (("unknown", "consensus_basis_unreviewed"), ("unknown", "label_unreviewed")),
    ("cyp2d6_get_rm", "cyp2d6.diplotype"): (("unknown", "consensus_basis_unreviewed"), ("unknown", "label_unreviewed")),
    ("hprc", "smn.small_variant"): (("unknown", "assembly_not_verified"), ("unknown", "locus_unreviewed")),
    ("hprc", "cyp2d6.small_variant"): (("unknown", "assembly_not_verified"), ("unknown", "locus_unreviewed")),
}
NOT_PEOPLE = {"CHM13", "GRCh38"}


# ---- source files -------------------------------------------------------------------------------------------------
def check_hash(path, digest):
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != digest:
        raise ValueError(f"file changed: {Path(path).name}; review it and version the manifest")


def outside_repo(path, repo):
    path, repo = Path(path).resolve(), Path(repo).resolve()
    if path == repo or repo in path.parents:
        raise ValueError(f"{path} is inside the repository; reference files and per-person rows must stay out of it")
    return path


def fetch(data):
    data.mkdir(parents=True, exist_ok=True)
    for name, src in json.loads(MANIFEST.read_text())["sources"].items():
        dest = data / name
        if not dest.exists():
            with urllib.request.urlopen(src["url"], timeout=120) as r:
                dest.write_bytes(r.read())
        check_hash(dest, src["sha256"])
        print("ok", name)


def read_index(path):
    return {l.split("\t")[9].strip() for l in open(path) if l.strip() and not l.startswith("#")}


def read_tsv(path, fields):
    with open(path) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if rows and set(fields) - set(rows[0]):
        raise ValueError(f"{Path(path).name}: expected columns {', '.join(fields)}")
    return rows


def read_pedigree(path):
    """{id: ids it is linked to}. Uncertain relationships count too: over-grouping families is the safe error."""
    with open(path) as f:
        rows = list(csv.reader(f, delimiter="\t"))[1:]
    links = {}
    for r in rows:
        links[r[1]] = {f"family:{r[0]}"} | set(ANY_ID.findall(" ".join(r[2:4] + r[8:12])))
    return links


def read_rosters(data, repo):
    """Identifiers per source. Column choices and expected sizes are those of the kit's tools/audit_rosters.py."""
    from openpyxl import load_workbook
    manifest = json.loads(MANIFEST.read_text())
    for name, src in manifest["sources"].items():
        check_hash(data / name, src["sha256"])
    lists = set()
    for name, digest in manifest["panel_lists"].items():
        check_hash(repo / name, digest)
        with open(repo / name) as f:
            lists |= {r["sample"].strip() for r in csv.DictReader((l for l in f if l[0] != "#"), delimiter="\t")}

    def column(name, **where):
        book = load_workbook(data / name, read_only=True, data_only=True)
        for sheet in book.worksheets if name == "mlpa.xlsx" else book.worksheets[:1]:
            yield from sheet.iter_rows(values_only=True, **where)
        book.close()

    cyp = {str(v).strip() for v, in column("cyp.xlsx", max_col=1)}
    mlpa = [str(v).strip() for v, in column("mlpa.xlsx", min_row=2, min_col=2, max_col=2)]
    parascopy = []
    for locus, sample in column("para.xlsx", min_row=3, max_col=2):
        if locus is None and sample is None:  # the sheet claims a million rows
            break
        if locus == "SMN1/2":
            parascopy.append(str(sample).strip())
    text = subprocess.check_output(["pdftotext", "-layout", str(data / "smn.pdf"), "-"], text=True)
    with open(data / "hprc.csv") as f:
        hprc = {r["sample_id"].strip() for r in csv.DictReader(f)}
    out = {"main": read_index(data / "2504.idx"), "extra": read_index(data / "698.idx"), "hprc": hprc, "lists": lists,
           "cyp2d6_get_rm": {s for s in cyp if ID.fullmatch(s)},
           "smn_get_rm": set(re.findall(r"\b(?:HG|GM|NA)\d{5}\b", text)),
           "mlpa_rows": mlpa, "parascopy": set(parascopy)}
    sizes = [len(out[k]) for k in ("smn_get_rm", "cyp2d6_get_rm", "mlpa_rows", "parascopy")] + [len(parascopy)]
    if sizes != [15, 179, 1255, 1109, 1109] or any(not ID.fullmatch(s) for s in mlpa):
        raise ValueError(f"unexpected extraction: {sizes}")
    return out


def repo_mentions(repo, revision):
    """Every sample ID in any tracked file at `revision`: the seven sample lists do not exhaust what was looked at."""
    text = subprocess.check_output(["git", "-C", str(repo), "grep", "-ahoE",
                                    r"\b((NA|HG)[0-9]{5}|HG00[1-7])\b", revision], text=True)
    return set(text.split())


def roster_counts(r, as_of):
    """The exact-ID joins, in the layout of the kit's evidence/roster_counts.json."""
    main, extra, hprc, lists = r["main"], r["extra"], r["hprc"], r["lists"]
    if main & extra or "" in main | extra | hprc | lists:
        raise ValueError("unexpected index overlap or missing ID")
    n = Counter(r["mlpa_rows"])
    single = {s for s, k in n.items() if k == 1}
    alias = {"NA" + s[2:] for s in r["smn_get_rm"] if s.startswith("GM")} - r["smn_get_rm"]

    def row(ids):
        wgs = ids & (main | extra)
        return {"unique_ids": len(ids), "main": len(ids & main), "additional": len(ids & extra), "wgs": len(wgs),
                "wgs_hprc": len(wgs & hprc), "wgs_hprc_outside_checked_lists": len((wgs & hprc) - lists)}
    pools = {"cyp2d6_get_rm": r["cyp2d6_get_rm"], "smn_get_rm": r["smn_get_rm"],
             "smn_unverified_alias_candidates_only": alias, "smn_mlpa_before_duplicate_filter": set(n),
             "smn_mlpa_singletons": single, "smn_parascopy_source_table1_related": r["parascopy"],
             "smn_mlpa_singletons_in_related_table": single & r["parascopy"],
             "cyp_and_smn_mlpa_singletons": r["cyp2d6_get_rm"] & single, "all_hprc": hprc}
    return {"as_of": as_of, "interpretation": "Roster intersections only. No labels scored, aliases accepted, "
            "kinship or callability verified.", "main": len(main), "extra": len(extra), "hprc": len(hprc),
            "repository_list_ids": len(lists),
            "mlpa": {"rows": sum(n.values()), "unique_ids": len(n), "quarantined_ids": len(n) - len(single),
                     "quarantined_rows": sum(n.values()) - len(single)},
            "matches": {k: row(v) for k, v in pools.items()}}


# ---- identity and families ----------------------------------------------------------------------------------------
def alias_map(rows=()):
    """{alias: donor id} from GIAB's names plus reviewed rows. A link without evidence, or to two donors, is refused."""
    out = dict(GIAB)
    for r in rows:
        if not r["evidence"].strip():
            raise ValueError("alias without evidence")
        target = GIAB.get(r["id"], r["id"])
        if out.setdefault(r["alias"], target) != target:
            raise ValueError("alias linked to two donors")
    if set(out) & set(out.values()):
        raise ValueError("alias chain: point every alias at the final donor id")
    return out


def family_clusters(ids, links):
    """{id: cluster name}: connected components of `links` ({id: linked ids}), through people outside `ids` too."""
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for a, others in links.items():
        for b in others:
            ra, rb = find(a), find(b)
            parent[max(ra, rb)] = min(ra, rb)
    return {i: find(i) for i in ids}


# ---- eligibility --------------------------------------------------------------------------------------------------
def apply_reviews(units, reviews):
    """Fill unknown checks from reviewer decisions. A computed pass, fail or na is not reviewable, and an unverified
    alias is settled only by an entry in the aliases file, so that a blanket review cannot accept it."""
    seen = set()
    for r in reviews:
        if r["check"] not in CHECKS or r["state"] not in ("pass", "fail"):
            raise ValueError(f"bad review: {r['check']} {r['state']}")
        if not r["evidence"].strip():
            raise ValueError(f"review of {r['check']} without evidence")
        key = (r["id"], r["endpoint"], r["check"])
        if key in seen:
            raise ValueError(f"two reviews of {r['check']} for one person and endpoint")
        seen.add(key)
    # A named person's review is applied after, and so wins over, a blanket one.
    decided = {}
    for r in sorted(reviews, key=lambda r: (r["id"] != "*", r["endpoint"] != "*")):
        for i, u in enumerate(units):
            if r["id"] in ("*", u["id"]) and r["endpoint"] in ("*", u["endpoint"]):
                decided[i, r["check"]] = (r["state"], r["reason"] or "review")
    for (i, check), value in decided.items():
        if units[i]["checks"][check][0] == "unknown" and units[i]["checks"][check][1] != "unverified_alias":
            units[i]["checks"][check] = value
    return units


def build_units(rosters, pedigree, mentions=(), aliases=None, reviews=(), used=()):
    """One unit per person and endpoint, with a (state, reason) for every check. Returns (units, {id: family}).

    `used`: people this project has used outside the seven sample lists, for example in a software check.
    """
    aliases = aliases or alias_map()

    def canon(ids):
        return {aliases.get(i, i) for i in ids}
    wgs, lists, mentions = canon(rosters["main"] | rosters["extra"]), canon(rosters["lists"]), canon(mentions)
    used = canon(used) | lists
    repeated = {s for s, n in Counter(aliases.get(i, i) for i in rosters["mlpa_rows"]).items() if n > 1}
    pools = {"smn_mlpa": canon(rosters["mlpa_rows"]), "smn_get_rm": canon(rosters["smn_get_rm"]),
             "cyp2d6_get_rm": canon(rosters["cyp2d6_get_rm"]), "hprc": canon(rosters["hprc"] - NOT_PEOPLE)}
    everyone = set().union(wgs, used, mentions, *pools.values())
    links = {aliases.get(i, i): canon(o) for i, o in pedigree.items()}
    in_pedigree = set(links)
    # An unverified GM-to-NA alias is not an identity match, but the two may be one donor, so they share a family.
    for i in everyone:
        if i.startswith("GM"):
            links[i] = links.get(i, set()) | {"NA" + i[2:]}
    family = family_clusters(everyone, links)
    exposed = {family[i] for i in used}
    mentioned = {family[i] for i in mentions}
    units = []
    for (source, endpoint), (orthogonal, copy) in SOURCES.items():
        for i in sorted(pools[source]):
            unverified_alias = i.startswith("GM")
            if source == "smn_mlpa" and i in repeated:
                same = ("fail", "repeated_id_in_source")
            else:
                same = ("unknown", "unverified_alias" if unverified_alias else "id_match_only")
            if i in wgs:
                usable = ("unknown", "index_entry_only")
            else:
                usable = ("unknown", "unverified_alias") if unverified_alias else ("fail", "not_in_wgs_index")
            if family[i] in exposed:
                kin = ("fail", "person_used_in_project" if i in used else "relative_used_in_project")
            elif family[i] in mentioned:
                kin = ("unknown", "family_named_elsewhere_in_repo")
            else:
                kin = ("unknown", "pedigree_only" if i in in_pedigree else "not_in_pedigree")
            checks = dict(zip(CHECKS, (("unknown", "not_reviewed"), same, usable, orthogonal, copy, kin)))
            units.append({"id": i, "family": family[i], "source": source, "endpoint": endpoint, "checks": checks})
    return apply_reviews(units, reviews), family


def loss_class(check):
    return "unresolved_reference" if check in REFERENCE_CHECKS else "excluded_before_enrollment"


def waterfall(units):
    """Counts per stage for one endpoint's units, with the reason for every loss and every open check."""
    def size(us):
        return {"people": len(us), "families": len({u["family"] for u in us})}
    confirmed = possible = units
    out = [{"stage": "candidate", "confirmed": size(units), "possible": size(units)}]
    for c in CHECKS:
        lost = Counter(u["checks"][c][1] for u in possible if u["checks"][c][0] == "fail")
        possible = [u for u in possible if u["checks"][c][0] != "fail"]
        confirmed = [u for u in confirmed if u["checks"][c][0] in ("pass", "na")]
        out.append({"stage": c, "confirmed": size(confirmed), "possible": size(possible),
                    "loss_class": loss_class(c),
                    "lost": dict(sorted(lost.items())),
                    "open": dict(sorted(Counter(u["checks"][c][1] for u in possible
                                                if u["checks"][c][0] == "unknown").items()))})
    out.append({"stage": "eligible", "confirmed": size(confirmed), "possible": size(possible)})
    return out


def outcome_flow(enrolled, status, resolved):
    """Counts after enrollment for one arm. `status`: {unit: execution status}; every enrolled unit needs one."""
    enrolled = set(enrolled)
    if set(status) != enrolled:
        raise ValueError(f"{len(enrolled - set(status))} enrolled units without a status, "
                         f"{len(set(status) - enrolled)} statuses for units never enrolled")
    if set(status.values()) - set(schema.PREDICTION_STATUS):
        raise ValueError("unknown execution status")
    returned = {u for u in enrolled if status[u] == "called"}
    return {"eligible": len(enrolled), "attempted": len(status), "returned": len(returned),
            "scored": len(returned & set(resolved)),
            "technical_failure": dict(sorted(Counter(s for s in status.values() if s != "called").items())),
            "unresolved_reference": len(returned - set(resolved))}


# ---- partitions and digests ---------------------------------------------------------------------------------------
def keyed_digest(key, items):
    """HMAC-SHA256 of a sorted list. A plain hash of public sample IDs could be reversed by trying them all."""
    if len(key) < 32:
        raise ValueError("the custodian key needs at least 32 bytes")
    return hmac.new(key, "\n".join(sorted(items)).encode(), hashlib.sha256).hexdigest()


def assign_partitions(family, exposed, reserved, quarantined, sizes, key):
    """{id: partition}, whole families at a time and the same for both genes. Takes no outcome of any method.

    family: {id: cluster}. exposed: ids used before in this project, never calibration or final. reserved: scarce ids
    with copy-resolved evidence, kept for final. quarantined: ids with unresolved identity or kinship. sizes: families
    wanted for panel (from exposed), development (extra, unexposed) and calibration; the remaining families are final.
    """
    if set(sizes) != {"panel", "development", "calibration"}:
        raise ValueError("sizes needs panel, development and calibration")
    touched = {name: {family[i] for i in ids}
               for name, ids in (("exposed", exposed), ("reserved", reserved), ("quarantined", quarantined))}
    order = sorted(set(family.values()), key=lambda f: keyed_digest(key, [f]))
    order = [f for f in order if f not in touched["quarantined"]]
    old = [f for f in order if f in touched["exposed"]]
    free = [f for f in order if f not in touched["exposed"] | touched["reserved"]]
    d, c = sizes["development"], sizes["calibration"]
    if len(old) < sizes["panel"] or len(free) < d + c:
        raise ValueError(f"too few families: {len(old)} exposed and {len(free)} unreserved for {sizes}")
    part = {f: "quarantine" for f in touched["quarantined"]}
    part.update({f: "final" for f in order})
    part.update({f: "panel" if k < sizes["panel"] else "development" for k, f in enumerate(old)})
    part.update({f: "development" if k < d else "calibration" for k, f in enumerate(free[:d + c])})
    return {i: part[f] for i, f in family.items()}


def check_partitions(partition, family):
    """Raise when a family crosses partitions. Run it on any split, including one edited by hand."""
    seen = {}
    for i, p in partition.items():
        if seen.setdefault(family[i], p) != p:
            raise ValueError("a family crosses partitions")


# ---- private tables -----------------------------------------------------------------------------------------------
def tables(units, rosters, aliases, exposure, key, run_id, partition=None):
    """The identity and eligibility rows of schema.py. `exposure`: {what used them: ids}."""
    def name(kind, i):
        return kind[0] + keyed_digest(key, [f"{kind}:{i}"])[:24]
    common = {"schema_version": schema.SCHEMA_VERSION, "run_id": run_id}
    by_person, rows = {}, []
    for u in units:
        by_person.setdefault((u["source"], u["id"]), []).append(u)
        states = [(c, *u["checks"][c]) for c in CHECKS if u["checks"][c][0] not in ("pass", "na")]
        reached = schema.FLOW[schema.FLOW.index(states[0][0]) - 1] if states else "eligible"
        lost = next((x for x in states if x[1] == "fail"), None)
        reason = (lost or states[0])[2] if states else None
        rows.append(dict(common, specimen_key=name("specimen", u["id"]), locus=schema.ENDPOINTS[u["endpoint"]][0],
                         endpoint=u["endpoint"], partition=(partition or {}).get(u["id"]), panel_id=None,
                         build_digest=None, assay=u["source"], coverage_policy=None, eligibility=reached,
                         loss=loss_class(lost[0]) if lost else None, exclusion_reason=reason, permission_id=None))
    members = {"smn_mlpa": rosters["mlpa_rows"], "smn_get_rm": rosters["smn_get_rm"],
               "cyp2d6_get_rm": rosters["cyp2d6_get_rm"], "hprc": rosters["hprc"] - NOT_PEOPLE}
    identity = []
    for source, ids in members.items():
        for raw in sorted(set(ids)):
            i = aliases.get(raw, raw)
            checks = [u["checks"] for u in by_person[source, i]]
            states = {c["same_specimen_confirmed"][0] for c in checks} | {c["family_cleared"][0] for c in checks}
            identity.append(dict(
                common, source=source, source_key=raw, donor_key=name("donor", i), specimen_key=name("specimen", i),
                family_cluster=name("family", by_person[source, i][0]["family"]),
                linkage_evidence="verified_alias" if raw in aliases else None,
                permission=checks[0]["permission_cleared"][0],
                prior_exposure=",".join(sorted(t for t, us in exposure.items() if i in us)) or None,
                review_state="fail" if "fail" in states else "open" if "unknown" in states else "cleared"))
    return schema.validate_table("identity", identity), schema.validate_table("eligibility", rows)


# ---- command line -------------------------------------------------------------------------------------------------
def custodian_key(path):
    if not path.exists():
        with open(os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600), "wb") as f:
            f.write(secrets.token_bytes(32))
    return path.read_bytes()


def screen(a):
    repo = a.repo.resolve()
    data, out, key_file = (outside_repo(p, repo) for p in (a.data, a.out, a.key))
    manifest = json.loads(MANIFEST.read_text())
    rosters = read_rosters(data, repo)
    counts = roster_counts(rosters, manifest["as_of"])
    aliases = alias_map(read_tsv(a.aliases, ("alias", "id", "evidence")) if a.aliases else ())
    reviews = read_tsv(a.reviews, ("id", "endpoint", "check", "state", "reason", "evidence")) if a.reviews else ()
    mentions = repo_mentions(repo, manifest["repo"])
    exposure = {"repo_sample_lists": rosters["lists"], "repo_mentions": mentions,
                "parascopy_table1": rosters["parascopy"]}
    for r in read_tsv(a.exposure, ("used_by", "id")) if a.exposure else ():
        ids = rosters["main"] if r["id"] == "*" else {r["id"]}
        exposure.setdefault(r["used_by"], set()).update(ids)
    exposure = {t: {aliases.get(i, i) for i in ids} for t, ids in exposure.items()}
    units, _ = build_units(rosters, read_pedigree(data / "g1k.ped"), mentions, aliases, reviews,
                           exposure.get("project", ()))
    identity, eligibility = tables(units, rosters, aliases, exposure, custodian_key(key_file), a.run_id)
    result = {"schema_version": schema.SCHEMA_VERSION, "run_id": a.run_id, "roster_counts": counts, "endpoints": {}}
    if a.expect:
        result["matches_expected_roster_counts"] = json.loads(a.expect.read_text()) == counts
    for source, endpoint in SOURCES:
        us = [u for u in units if u["endpoint"] == endpoint]
        left = {u["id"] for u in us if all(s != "fail" for s, _ in u["checks"].values())}
        result["endpoints"][endpoint] = {"source": source, "flow": waterfall(us),
                                         "possible_already_used_by": {t: len(left & ids) for t, ids in
                                                                      sorted(exposure.items())}}
    out.mkdir(parents=True, exist_ok=True)
    os.chmod(out, 0o700)
    for name, rows in (("identity", identity), ("eligibility", eligibility)):
        (out / f"{name}.jsonl").write_text("".join(json.dumps(r, sort_keys=True) + "\n" for r in rows))
        result[f"{name}_sha256"] = hashlib.sha256((out / f"{name}.jsonl").read_bytes()).hexdigest()
    print(json.dumps(result, indent=2))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fetch")
    s = sub.add_parser("screen")
    for q in (f, s):
        q.add_argument("--data", type=Path, required=True)
        q.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[4])
    s.add_argument("--out", type=Path, required=True)
    s.add_argument("--key", type=Path, required=True)
    s.add_argument("--run-id", required=True)
    for name in ("reviews", "aliases", "exposure", "expect"):
        s.add_argument(f"--{name}", type=Path)
    a = p.parse_args(argv)
    if a.cmd == "fetch":
        fetch(outside_repo(a.data, a.repo))
    else:
        screen(a)


if __name__ == "__main__":
    main()
