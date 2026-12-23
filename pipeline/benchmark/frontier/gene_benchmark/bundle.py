#!/usr/bin/env python3
"""Gene benchmark B08: join the private tables of every module into one score.py bundle.

    bundle, left_out = build(protocol, identity, eligibility, windows, masks, reference, prediction, execution)

Donors enter per endpoint, so all endpoints in protocol["plan"] must have the same eligible donors; score the others in
a bundle of their own. Rows that belong to another endpoint, donor or arm of the study are left out and counted by
reason. A real call from an arm the plan does not name stops the run, and so does a specimen nobody registered.

SMN1 can be counted by its marker bases (MLPA, the callers) or by its place in the genome, and conversion makes the two
differ. A bundle with smn.gene_cn therefore sets protocol["counted_by"] to "marker" or "location", and every settled
reference row must say the same in its uncertainty field, as counted_by_marker or counted_by_location.
"""
import collections

from . import schema


def _one(table, field, rows):
    """{specimen: value} for a field that must be the same in all of a specimen's rows."""
    out = {}
    for r in rows:
        if out.setdefault(r["specimen_key"], r[field]) != r[field]:
            raise ValueError(f"{table}: one specimen has two values of {field}")
    return out


def build(protocol, identity, eligibility, windows, masks, reference, prediction, execution, cannot_report=None):
    schema.validate_table("identity", identity)
    schema.validate_table("eligibility", eligibility)
    plan, part = protocol["plan"], _one("eligibility", "partition", eligibility)
    donor, family = (_one("identity", f, identity) for f in ("donor_key", "family_cluster"))
    if set(part) - set(donor):
        raise ValueError("an eligibility row has no identity row")
    ready = {e: {r["specimen_key"] for r in eligibility if r["endpoint"] == e and r["eligibility"] == "eligible"
                 and r["partition"] == protocol["partition"]} for e in plan}
    scored = next(iter(ready.values()))
    if any(x != scored for x in ready.values()):
        raise ValueError("the planned endpoints have different eligible donors; build one bundle per endpoint")
    if not scored:
        raise ValueError("no eligible donor in this partition")
    left_out = collections.Counter()

    def keep(name, rows):
        out = []
        for r in rows:
            if r["specimen_key"] not in donor:
                raise ValueError(f"{name}: a specimen has no identity row")
            why = "other_endpoint" if r["endpoint"] not in plan else "donor_not_scored" if r["specimen_key"] not in scored \
                else "arm_without_this_endpoint" if r.get("status") == "unsupported" and r["arm"] not in plan[r["endpoint"]] \
                else None
            if why:
                left_out[f"{name}.{why}"] += 1
            else:
                out.append(r)
        return out

    if "smn.gene_cn" in plan:
        said = {r["uncertainty"] for r in reference if r["endpoint"] == "smn.gene_cn" and r["value"] is not None}
        if protocol.get("counted_by") not in ("marker", "location") or said - {f"counted_by_{protocol['counted_by']}"}:
            raise ValueError("smn.gene_cn: the protocol and every reference row must name the same way of counting")
    # people of the scored partition who are not eligible are left out; everyone else stays for the family check
    cohort = [dict(specimen_key=s, donor_key=donor[s], family_cluster=family[s], partition=p) for s, p in sorted(part.items())
              if s in scored or p not in (None, protocol["partition"])]
    left_out["cohort.not_eligible_or_unassigned"] = len(part) - len(cohort)
    out = dict(protocol=protocol, cohort=cohort, windows=windows, masks=keep("masks", masks),
               reference=keep("reference", reference), prediction=keep("prediction", prediction),
               execution=keep("execution", execution))
    if cannot_report:
        out["cannot_report"] = cannot_report
    return out, dict(left_out)
