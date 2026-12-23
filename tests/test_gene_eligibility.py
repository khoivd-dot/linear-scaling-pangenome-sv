"""Gene benchmark B01: identity, families, eligibility flow, partitions and digests. Every person here is made up."""
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "pipeline" / "benchmark" / "frontier"))
from gene_benchmark import eligibility as e, schema  # noqa: E402

KEY = b"k" * 32
A, B, C, D, E, F = (f"NA9999{i}" for i in range(6))
PED = "Family ID\tIndividual ID\tPaternal ID\tMaternal ID\tGender\tPhenotype\tPopulation\tRelationship\tSiblings\t" \
      "Second Order\tThird Order\tOther Comments\n"


def rosters(**kw):
    r = dict(main={A, B, C, D}, extra={E}, hprc={A, B, "GRCh38"}, lists={B}, smn_get_rm=set(), cyp2d6_get_rm={C, F},
             mlpa_rows=[C, D, D, E], parascopy={C})
    return dict(r, **kw)


def unit(units, i, endpoint):
    return next(u for u in units if (u["id"], u["endpoint"]) == (i, endpoint))["checks"]


def review(check, i="*", endpoint="*", state="pass", evidence="record 1", reason=""):
    return dict(id=i, endpoint=endpoint, check=check, state=state, evidence=evidence, reason=reason)


def test_sources_name_real_endpoints_and_checks_follow_the_shared_flow():
    assert {ep for _, ep in e.SOURCES} <= set(schema.ENDPOINTS)
    assert e.CHECKS == ("permission_cleared", "same_specimen_confirmed", "wgs_usable", "orthogonal_evidence_available",
                        "copy_resolved", "family_cleared")


def test_roster_counts_join_exact_ids_and_drop_repeated_mlpa_rows():
    r = e.roster_counts(rosters(smn_get_rm={"GM99990"}), "x")
    assert r["mlpa"] == {"rows": 4, "unique_ids": 3, "quarantined_ids": 1, "quarantined_rows": 2}
    assert r["matches"]["smn_mlpa_singletons"]["wgs"] == 2 and r["matches"]["smn_get_rm"]["wgs"] == 0
    assert r["matches"]["smn_unverified_alias_candidates_only"]["wgs"] == 1
    assert r["matches"]["all_hprc"]["wgs_hprc_outside_checked_lists"] == 1
    with pytest.raises(ValueError, match="overlap"):
        e.roster_counts(rosters(extra={A}), "x")


def test_an_id_match_alone_makes_nobody_eligible():
    units, _ = e.build_units(rosters(), {A: {"family:1"}})
    flow = e.waterfall([u for u in units if u["endpoint"] == "smn.small_variant"])
    assert flow[-1] == {"stage": "eligible", "confirmed": {"people": 0, "families": 0},
                        "possible": {"people": 1, "families": 1}}
    c = unit(units, A, "smn.small_variant")
    assert c["same_specimen_confirmed"] == ("unknown", "id_match_only") and c["family_cleared"][1] == "pedigree_only"
    assert unit(units, D, "smn.block_dosage")["same_specimen_confirmed"] == ("fail", "repeated_id_in_source")
    assert unit(units, F, "cyp2d6.diplotype")["wgs_usable"] == ("fail", "not_in_wgs_index")
    assert not any(u["id"] == "GRCh38" for u in units)


def test_waterfall_accounts_for_every_loss():
    units, _ = e.build_units(rosters(), {})
    for ep in ("smn.block_dosage", "cyp2d6.diplotype", "smn.small_variant"):
        flow = e.waterfall([u for u in units if u["endpoint"] == ep])
        for before, after in zip(flow, flow[1:]):
            lost = sum(after.get("lost", {}).values())
            assert before["possible"]["people"] - after["possible"]["people"] == lost
            assert after["confirmed"]["people"] <= after["possible"]["people"]


def test_relative_of_a_used_person_is_excluded_through_someone_outside_the_rosters(tmp_path):
    ped = tmp_path / "p"
    rows = [("f1", A, "HG99990", "0", "0", "0"), ("f2", B, "HG99990", "0", "0", "0"), ("f3", C, "0", "0", "0", E)]
    ped.write_text(PED + "".join(f"{f}\t{i}\t{p}\t{m}\t1\t0\tX\tchild\t{s}\t{o}\t0\t0\n" for f, i, p, m, s, o in rows))
    units, family = e.build_units(rosters(), e.read_pedigree(ped))
    assert family[A] == family[B] != family[C] == family[E]
    assert unit(units, B, "smn.small_variant")["family_cleared"] == ("fail", "person_used_in_project")
    assert unit(units, A, "smn.small_variant")["family_cleared"] == ("fail", "relative_used_in_project")
    units, _ = e.build_units(rosters(), {}, used={A})
    assert unit(units, A, "smn.small_variant")["family_cleared"] == ("fail", "person_used_in_project")
    units, _ = e.build_units(rosters(), {}, mentions={A})
    assert unit(units, A, "smn.small_variant")["family_cleared"] == ("unknown", "family_named_elsewhere_in_repo")


def test_unverified_alias_is_no_match_but_shares_a_family():
    r = rosters(smn_get_rm={"GM99991"})
    units, family = e.build_units(r, {})
    c = unit(units, "GM99991", "smn.gene_cn")
    assert c["same_specimen_confirmed"] == c["wgs_usable"] == ("unknown", "unverified_alias")
    assert family["GM99991"] == family[B] and c["family_cleared"][0] == "fail"
    units, _ = e.build_units(r, {}, reviews=[review("same_specimen_confirmed")])
    assert unit(units, "GM99991", "smn.gene_cn")["same_specimen_confirmed"] == ("unknown", "unverified_alias")
    known = e.alias_map([{"alias": "GM99991", "id": B, "evidence": "repository record"}])
    units, _ = e.build_units(r, {}, aliases=known)
    assert unit(units, B, "smn.gene_cn")["wgs_usable"] == ("unknown", "index_entry_only")


def test_giab_names_and_bad_aliases():
    units, _ = e.build_units(rosters(hprc={"HG002"}, lists={"NA24385"}), {})
    assert unit(units, "NA24385", "smn.small_variant")["family_cleared"] == ("fail", "person_used_in_project")
    row = {"alias": "GM99990", "id": A, "evidence": "r"}
    with pytest.raises(ValueError, match="without evidence"):
        e.alias_map([dict(row, evidence=" ")])
    with pytest.raises(ValueError, match="two donors"):
        e.alias_map([row, dict(row, id=B)])
    with pytest.raises(ValueError, match="chain"):
        e.alias_map([row, {"alias": A, "id": B, "evidence": "r"}])


def test_reviews_need_evidence_and_never_overturn_a_computed_failure():
    everything = [review(c) for c in e.CHECKS]
    units, _ = e.build_units(rosters(), {}, reviews=everything)
    flow = {ep: e.waterfall([u for u in units if u["endpoint"] == ep])[-1]["confirmed"]["people"]
            for _, ep in e.SOURCES}
    assert flow == {"smn.block_dosage": 2, "smn.gene_cn": 0, "cyp2d6.diplotype": 1, "smn.small_variant": 1,
                    "cyp2d6.small_variant": 1}
    units, _ = e.build_units(rosters(), {}, reviews=everything + [
        review("wgs_usable", A, "smn.small_variant", "fail", reason="low_coverage")])
    assert unit(units, A, "smn.small_variant")["wgs_usable"] == ("fail", "low_coverage")
    assert unit(units, A, "cyp2d6.small_variant")["wgs_usable"][0] == "pass"
    for bad, match in ((review("wgs_usable", evidence=""), "without evidence"), (review("nope"), "bad review"),
                       (review("wgs_usable", state="unknown"), "bad review")):
        with pytest.raises(ValueError, match=match):
            e.build_units(rosters(), {}, reviews=[bad])
    with pytest.raises(ValueError, match="two reviews"):
        e.build_units(rosters(), {}, reviews=[review("wgs_usable"), review("wgs_usable", state="fail")])


def test_private_tables_match_the_shared_contract_and_hide_ids():
    r = rosters(smn_get_rm={"GM99991"})
    units, _ = e.build_units(r, {}, reviews=[review("permission_cleared")])
    identity, rows = e.tables(units, r, e.alias_map(), {"lists": {B}}, KEY, "run")
    assert not any(i in json.dumps(rows) for i in (A, B, C, D, E, F, "GM99991"))
    keys = {i["source_key"]: i for i in identity if i["source"] == "hprc"}
    row = {(x["specimen_key"], x["endpoint"]): x for x in rows}
    lost = row[keys[B]["specimen_key"], "smn.small_variant"]
    assert (lost["eligibility"], lost["loss"], lost["exclusion_reason"]) == (
        "permission_cleared", "excluded_before_enrollment", "person_used_in_project")
    still_open = row[keys[A]["specimen_key"], "smn.small_variant"]
    assert still_open["loss"] is still_open["partition"] is None
    assert still_open["exclusion_reason"] == "id_match_only"
    assert keys[B]["prior_exposure"] == "lists" and keys[B]["review_state"] == "fail"


def test_every_enrolled_unit_stays_in_the_flow_after_the_run():
    flow = e.outcome_flow("abcd", {"a": "called", "b": "no_call", "c": "failed", "d": "called"}, resolved="ab")
    assert flow == {"eligible": 4, "attempted": 4, "returned": 2, "scored": 1,
                    "technical_failure": {"failed": 1, "no_call": 1}, "unresolved_reference": 1}
    with pytest.raises(ValueError, match="1 enrolled units without a status"):
        e.outcome_flow("ab", {"a": "called"}, "a")
    with pytest.raises(ValueError, match="never enrolled"):
        e.outcome_flow("a", {"a": "called", "z": "called"}, "a")


def test_partitions_keep_families_whole_and_used_people_out_of_the_final_set():
    family = {f"p{i}": f"f{i // 2}" for i in range(40)}   # 20 families of two
    sizes = {"panel": 2, "development": 3, "calibration": 4}
    args = dict(exposed=["p0", "p2", "p4"], reserved=["p6"], quarantined=["p8"], sizes=sizes)
    part = e.assign_partitions(family, key=KEY, **args)
    e.check_partitions(part, family)
    fams = {p: {family[i] for i in part if part[i] == p} for p in schema.PARTITION}
    assert {p: len(v) for p, v in fams.items()} == {"panel": 2, "development": 4, "calibration": 4, "final": 9,
                                                    "quarantine": 1}
    assert fams["quarantine"] == {"f4"} and "f3" in fams["final"]
    assert not {"f0", "f1", "f2"} & (fams["final"] | fams["calibration"])
    assert part == e.assign_partitions(family, key=KEY, **args) != e.assign_partitions(family, key=b"q" * 32, **args)
    with pytest.raises(ValueError, match="too few families"):
        e.assign_partitions(family, key=KEY, **dict(args, sizes=dict(sizes, panel=4)))
    with pytest.raises(ValueError, match="crosses"):
        e.check_partitions(dict(part, p6="development"), family)


def test_digest_is_keyed_and_order_free():
    assert e.keyed_digest(KEY, [A, B]) == e.keyed_digest(KEY, [B, A]) != e.keyed_digest(b"q" * 32, [A, B])
    with pytest.raises(ValueError, match="32 bytes"):
        e.keyed_digest(b"short", [A])


def test_changed_source_or_a_path_inside_the_repo_stops_the_run(tmp_path):
    f = tmp_path / "x"
    f.write_text("a")
    with pytest.raises(ValueError, match="file changed"):
        e.check_hash(f, "0" * 64)
    with pytest.raises(ValueError, match="inside the repository"):
        e.outside_repo(tmp_path / "private", tmp_path)


def test_screen_end_to_end_on_made_up_files(tmp_path, monkeypatch, capsys):
    openpyxl = pytest.importorskip("openpyxl")
    data, repo, out = tmp_path / "data", tmp_path / "repo", tmp_path / "out"
    data.mkdir(), repo.mkdir()

    def book(name, rows):
        b = openpyxl.Workbook()
        for r in rows:
            b.active.append(r)
        b.save(data / name)
    many = [f"NA{80000 + i}" for i in range(1109)]
    index = "#h\n" + "".join("\t".join(["x"] * 9 + [i]) + "\n" for i in many)
    book("cyp.xlsx", [["Sample", "Call"]] + [[i, "LABEL"] for i in many[:179]])
    book("mlpa.xlsx", [["n", "id", "v"]] + [[0, i, "LABEL"] for i in many + [f"HG{90000 + i}" for i in range(146)]])
    book("para.xlsx", [["t"], ["Locus", "Sample"]] + [["SMN1/2", i] for i in many])
    (data / "2504.idx").write_text(index)
    (data / "698.idx").write_text("#h\n")
    (data / "hprc.csv").write_text("sample_id\n" + "\n".join(many[:5]) + "\n")
    (data / "g1k.ped").write_text(PED)
    (data / "smn.pdf").write_text("")
    (repo / "list.tsv").write_text("sample\n" + many[0] + "\n")
    subprocess.run("git init -q . && git add . && git -c user.name=t -c user.email=t@example.org commit -qm t",
                   shell=True, check=True, cwd=repo)
    sha = e.hashlib.sha256
    listed = {"list.tsv": sha((repo / "list.tsv").read_bytes()).hexdigest()}
    manifest = {"as_of": "x", "repo": "HEAD", "panel_lists": listed,
                "sources": {f.name: {"url": "", "sha256": sha(f.read_bytes()).hexdigest()} for f in data.iterdir()}}
    (tmp_path / "m.json").write_text(json.dumps(manifest))
    monkeypatch.setattr(e, "MANIFEST", tmp_path / "m.json")
    real = subprocess.check_output
    monkeypatch.setattr(e.subprocess, "check_output", lambda cmd, **k: " ".join(f"GM{70000 + i}" for i in range(15))
                        if cmd[0] == "pdftotext" else real(cmd, **k))
    (tmp_path / "exposure.tsv").write_text(f"used_by\tid\nproject\t{many[1]}\nsome_tool\t*\n")
    e.main(["screen", "--exposure", str(tmp_path / "exposure.tsv"), "--data", str(data),
            "--repo", str(repo), "--out", str(out), "--key", str(tmp_path / "key"), "--run-id", "t"])
    text = capsys.readouterr().out
    result = json.loads(text)
    assert not any(i in text for i in many) and "LABEL" not in text + (out / "identity.jsonl").read_text()
    assert result["roster_counts"]["matches"]["cyp2d6_get_rm"]["wgs"] == 179
    variant = result["endpoints"]["smn.small_variant"]
    assert variant["possible_already_used_by"] == {"parascopy_table1": 3, "project": 0, "repo_mentions": 0,
                                                   "repo_sample_lists": 0, "some_tool": 3}
    assert variant["flow"][-1]["possible"]["people"] == 3 and variant["flow"][-1]["confirmed"]["people"] == 0
    assert (tmp_path / "key").stat().st_mode & 0o777 == 0o600
