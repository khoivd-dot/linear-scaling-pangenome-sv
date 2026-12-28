#!/usr/bin/env python3
"""Rebuild the results tables of README.md (short) and docs/RESULTS.md (all) from the committed result files.

Each table sits between two marker comments. No number in it is typed by hand, so a changed
result file changes the table. Standard library only.

    python3 scripts/readme_glance.py            # rewrite the tables
    python3 scripts/readme_glance.py --check    # exit 1 if a table is out of date
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "docs" / "results"
START, END = "<!-- glance:start (scripts/readme_glance.py) -->", "<!-- glance:end -->"


def load(rel):
    return json.loads((RES / rel).read_text())


def rows():
    reps = load("tier1_controls.json")["replicates"]
    lap = [reps[r]["windows"]["excess_bp"] for r in ("rep1", "rep2", "rep3")]
    rand = [v["excess_bp"] for k, v in reps["rep1"].items() if k.startswith("random_")]
    yield ("Do chunk seams add sequence?", "Only when chunks overlap",
           f"{min(lap):+,} to {max(lap):+,} bp with 50 kb overlap; {min(rand):+} to {max(rand):+} bp over "
           f"{len(rand)} random zero-overlap cut sets", "[1a](#figure-1)", "[Tier 1](docs/tiers/TIER1_CONTROLS.md)")

    arm = {n: load(f"tier4_runs/tier4_arm_n{n}_p90_rep1.json")["graphs"] for n in (6, 40)}
    gb = {n: arm[n]["arm.hotspots1m"]["cost"]["max_peak_rss_mb"] / 1000 for n in arm}
    assert arm[40]["arm.mono"]["missing"]
    yield ("Does chunking save memory on a 31 Mb arm?", "Yes",
           f"6 haplotypes: {gb[6]:.2f} GB per chunk against {arm[6]['arm.mono']['cost']['max_peak_rss_mb'] / 1000:.1f} GB. "
           f"40 haplotypes: {gb[40]:.2f} GB per chunk; the monolithic build gave no result on a 16 GB runner",
           "[1d](#figure-1)", "[Tier 4](docs/tiers/TIER4.md)")

    cuts = [load(f"tier4_runs/tier4_cuts_n6_p98_rep{r}.json")["graphs"] for r in (1, 2)]
    f1 = {g: [c[f"r22.{g}"]["truth_a10k"]["all"]["sd"]["f1"] for c in cuts] for g in ("mono", "windows0")}
    yield ("Are chunked graphs worse inside duplications?", "No, better under `vg deconstruct`",
           f"22q11.2, `-p 98`, in-SD F1 {' and '.join(f'{v:.3f}' for v in f1['windows0'])} chunked, "
           f"{' and '.join(f'{v:.3f}' for v in f1['mono'])} monolithic (two replicates)",
           "[2a](#figure-2)", "[Tier 5](docs/tiers/TIER5.md)")

    for name, rel, verdict, fig, doc in (
            ("first test", "frontier_realistic_combined.json", "Claim dropped", "none", "FRONTIER_REALISTIC.md"),
            ("second test, region-masked index", "frontier_realistic_rept2.json", "Claim survives", "[2c-d](#figure-2)",
             "FRONTIER_REALISTIC2.md")):
        an = load(f"frontier_runs/{rel}")["analysis"]
        gain, (lo, hi) = an["paired_in_sd_f1_gain"], an["bootstrap_ci95_mean"]
        yield (f"Do path-walk panels genotype duplications better? Pre-registered, {name}", verdict,
               f"Better in {sum(v > 0 for v in gain.values())} of {len(gain)} held-out people; median F1 gain "
               f"{an['median_gain'] + 1e-9:+.3f}, 95% interval of the mean {lo:+.3f} to {hi:+.3f}", fig,
               f"[Realistic {'1' if fig == 'none' else '2'}](docs/frontier/{doc})")

    e3 = load("frontier_runs/frontier_e3_p95k79_rep1.json")
    yield ("Can a filter on the alignments reduce paralog merging without chunking? Pre-registered", e3["verdict"].capitalize(),
           f"Median in-SD F1 gain {e3['arms']['r17.F']['pathwalk_refill.f1_sd']['median']:+.3f} at 17q21.31; the rule asked for +0.05",
           "[3a](#figure-3)", "[E3](docs/frontier/FRONTIER_E3.md)")

    e4 = load("frontier_runs/frontier_e4_rep1.json")["primary"]
    yield ("Does a map of excess copies mark the windows with most call errors? Pre-registered",
           "Passes narrowly, adds nothing over the SD annotation",
           f"AUC {e4['auc']:.3f} (bar 0.70); the SD annotation alone gives {e4['other_auc']:.3f}", "[3b](#figure-3)",
           "[E4](docs/frontier/FRONTIER_E4.md)")

    g = load("frontier_runs/frontier_e6.json")["graphs"]
    cpu = sorted(g[r]["monox"]["cpu_s"] / g[r]["mono"]["cpu_s"] for r in g)
    mem = [g[r]["windows0"]["max_peak_rss_mb"] / g[r]["mono"]["max_peak_rss_mb"] for r in g]
    yield ("What saves resources at 100 haplotypes?", "Chunking saves memory, `-x auto` saves time",
           f"Chunks peak at {' and '.join(f'{m:.2f}' for m in mem)} of the monolithic memory; `-x auto` uses "
           f"{' and '.join(f'{c:.2f}' for c in cpu)} of its CPU time (two replicates)", "[3c](#figure-3)",
           "[E6](docs/frontier/FRONTIER_E6.md)")

    gate = load("gene_benchmark/pilot_gate_cyp2d6.json")["rules"]["k51m3"]
    a, b = (gate["arms"][0][k] for k in ("A+", "B+"))
    yield ("Does path-walk place CYP2D6 variants on the right gene copy more often? Pilot",
           f"Open: {b['people']} people cannot show a gain",
           f"{b['claims']['correct']} variants on the correct copy against {a['claims']['correct']}, a mean gain of "
           f"{100 * (b['recovery'] - a['recovery']):.1f} points", "[4a](#figure-4)",
           "[Pilot](docs/frontier/FRONTIER_GENE_PILOT_GATE.md#result-at-cyp2d6)")

    smn = load("gene_benchmark/marker_limits.json")["SMN build 1"]["sources"]["assemblies"]
    marks = [k[g]["marks"] for k in smn["named_by_the_rule"].values() for g in ("SMN1", "SMN2")]
    assert not any(marks)
    yield ("Can short reads place a variant on SMN1 or SMN2?", "Not with this readout",
           f"No sequence of 31, 51 or 71 bases is in 90% of one gene's copies and in none of the other's "
           f"({smn['copies']} assembled copies)", "[4b](#figure-4)",
           "[Gene arms](docs/frontier/FRONTIER_GENE_ARMS.md#no-k-mer-inside-the-genes-tells-smn1-from-smn2)")

    reach = load("gene_benchmark/molecule_reach.json")
    sets = [reach[b]["read_sets"][f"N50 100 kb, spread 0.7, depth 15, errors {e}"]
            for b in ("graph_build_1", "graph_build_2") for e in ("0.01", "0.05")]
    alone = min(s["ways"]["flank"]["right"] for s in sets)
    lead = max(s["pairs"][f"B against A, margin {m}"]["only_first"] for s in sets for m in (1, 3, 5))
    assert alone > 0.99 and lead < 0.01  # the answer below
    yield ("Does the graph help place SMN variants when reads are long? Simulated", "No, long reads name the gene without it",
           f"Molecules with N50 100 kb place {100 * alone:.2f}% of variants with no panel; the path-walk panel places at most "
           f"{100 * lead:.2f}% that the standard panel does not (cut from the assembled copies of "
           f"{reach['graph_build_1']['people']} people, no real read opened)", "[5a-b](#figure-5)",
           "[Long-read arms](docs/frontier/FRONTIER_GENE_LONG_READS_ARMS.md)")

    d = load("gene_benchmark/smn_long_reads_check.json")
    named, plain = (d["readings"][k] for k in ("named", "ordinary_mapping_without_names"))
    n = d["changes_that_can_be_checked"]
    wider = load("gene_benchmark/gene_pairs_count.json")["assemblies"]["SMN"]
    assert d["check"]["result"] == "pass" and named["wrong_gene"] == 0 < plain["wrong_gene"]  # the answer below
    main = load("gene_benchmark/smn_long_reads_main.json")
    best, usual = (main["readings"][k] for k in ("all molecules", "ordinary mapping, no names"))
    found, judged = best["changes"], sum(best["changes"].values())
    share = best["mean_over_people_percent"]["right gene"]
    assert found["wrong gene"] == 0 < usual["changes"]["wrong gene"] and share[1] > 99  # the answer below
    yield ("Do real long reads put SMN variants on the right gene, without a graph? Main result, compared once by rules fixed before",
           f"Yes, in {main['people']} new people",
           f"{found['right gene']:,} of {judged:,} checkable changes on the right gene, {found['wrong gene']} on the wrong one, {sum(best['false_calls'].values())} false calls. "
           f"Mean over people {share[0]}%, 95% interval {share[1]} to {share[2]:.0f}%. Ordinary mapping of the same reads: {usual['changes']['right gene']:,} right and {usual['changes']['wrong gene']} wrong. "
           f"In {wider['named_by_the_next_40_kb_too'] - wider['same_name_there']} of {wider['named_by_the_next_40_kb_too']} assembled copies of other people the wider "
           "surroundings name the other gene, an uncertainty that these numbers leave out", "[11](#figure-11)",
           "[SMN long reads](docs/frontier/FRONTIER_SMN_LONG_READS.md#result-in-32-new-people)")
    yield ("The check before it, on people the steps had not seen. Limits fixed before the reads were opened", "Passed",
           f"{named['right_gene']} of {n} checkable changes on the right gene and {named['wrong_gene']} on the wrong one in {d['check']['people']} people; "
           f"ordinary mapping of the same reads: {plain['right_gene']} and {plain['wrong_gene']}. Changes in repeats are not counted, and the "
           "people are not a random sample", "[8](#figure-8)",
           "[SMN long reads](docs/frontier/FRONTIER_SMN_LONG_READS.md#result-pass)")

    d = load("region_screen.json")
    assert d["controls_ok"]
    yield ("Which duplicated regions can short reads test at all? Rule fixed before the run",
           "Most, judged by the reference alone",
           f"{sum(r['passes'] for r in d['regions'])} of {len(d['regions'])} regions have a readable share of at least "
           f"{100 * d['rule']['cutoff']:.0f}%; all {len(d['controls'])} places with a known answer came out as expected. "
           "It does not show whether path-walk helps there", "[6](#figure-6)",
           "[Region screen](docs/frontier/FRONTIER_DUPLICATED_REGIONS.md)")

    pieces, main = {}, load("region_panels_main.json")
    for region in main.values():
        for name, panel in region["panels"].items():
            pieces.setdefault(name, []).append((panel["changed_pieces"]["recovered"], panel["changed_pieces"]["all"]))
    kept = {k: 100 * sum(ok for ok, _ in v) / sum(n for _, n in v) for k, v in pieces.items()}
    assert 0 < kept["pathwalk_exact"] - kept["mc"] < 1 < kept["mc"] - kept["standard"]  # the answer below
    yield (f"Which panel keeps most of what the assemblies carry in duplicated regions? {len(main)} regions of the main test",
           "Path-walk with `--exact` and HPRC's route keep nearly the same; the standard export loses more",
           f"Changed pieces spelled exactly: {kept['pathwalk_exact']:.1f}% (path-walk `--exact`), {kept['mc']:.1f}% (HPRC's route), {kept['standard']:.1f}% "
           "(standard export). Counted without reads, so this does not show which one genotypes best", "[7c](#figure-7)",
           "[Region panels](docs/frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md#result-the-62-regions-of-the-main-test)")

    steps = {x["against"]: x for x in load("region_scores_main.json")["score"]["steps"] if x["claim"] == "no worse" or x["against"] != "mc"}
    first, export = steps["mc"], steps["standard"]
    assert first["tested"] and not first["shown"] and not export["tested"] and export["interval"][0] < 0 < export["interval"][1]  # the answer below
    yield (f"Is a path-walk panel no worse than HPRC's route for short reads, across {first['regions']} random duplicated regions? Main test, rules fixed before",
           "Not settled, so not shown",
           f"Mean F1 difference over {first['people']} new people {first['gain']:+.1f} points, 95% interval {first['interval'][0]:+.1f} to {first['interval'][1]:+.1f}; the whole interval had to lie above -1. "
           f"Path-walk is ahead in {first['regions_ahead']} regions and behind in {first['regions_behind']}. Against the standard export, described only: {export['gain']:+.1f} "
           f"({export['interval'][0]:+.1f} to {export['interval'][1]:+.1f}), so no gain may be claimed", "[12](#figure-12)",
           "[Main test](docs/frontier/FRONTIER_DUPLICATED_REGIONS_RESULT.md)")

    for tool, name, part, figure, level, anchor in (("locityper", "main", "in the genes of the main test", 15, "about as many", ""),
                                                    ("ctyper", "ctyper", "in the genes that it covers", 18, "there is no clear difference", "#ctyper")):
        d = load(f"region_tools_genes_{name}.json")["computed_a_second_time_and_described"]["random regions"]
        reading = {}
        for k, own in (("path-walk with limit 10", "own"), ("path-walk with limit 0", "none")):
            right, wrong = d[k]["right copy"], d[k]["wrong share of findings"]
            reading[own] = (f"{100 * right['difference']:+.1f} points", f"{100 * wrong[tool]:.1f}% wrong findings against {100 * wrong['path-walk']:.1f}%")
        tool = tool.replace("loc", "Loc")
        yield (f"Does another program, {tool}, do better than path-walk {part}? {d['genes']} genes, 25 people",
               "No sign that it is better",
               f"{tool} puts more changes on the right copy when each method has its own quality limit ({reading['own'][0]}, {reading['own'][1]}), and {level} "
               f"without a limit ({reading['none'][0]}, {reading['none'][1]})" + (". Parascopy is still to come" if tool == "ctyper" else ""), f"[{figure}](#figure-{figure})",
               f"[Other tools](docs/frontier/FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md{anchor})")

    d = load("region_cut_development.json")
    assert d["taken"] == "cut10000"  # the answer below
    step = {k: d["new"][k]["same_run"] for k in ("cut10000", "mc_cut10000")}
    lost = min(step["cut10000"]["by_region"].values())
    yield (f"Does path-walk's panel gain if rare calls over 10 kb are set aside? Development only: ten people used before, {d['regions']} regions picked for it",
           "Yes there, and HPRC's panel gains too",
           f"Mean F1 {step['cut10000']['mean']:+.1f} points for path-walk's panel (95% interval over regions {step['cut10000']['interval_over_regions'][0]:+.1f} to "
           f"{step['cut10000']['interval_over_regions'][1]:+.1f}) and {step['mc_cut10000']['mean']:+.1f} for HPRC's. One region loses {-lost:.1f} points. "
           "It does not change the main test and supports no claim about other regions or people", "[14](#figure-14)",
           "[Smaller sites](docs/frontier/FRONTIER_DUPLICATED_REGIONS_SITES.md#result)")

    d = load("region_joined_development.json")
    d, by = d["arms"]["cut10000_joined"], d["arms"]["cut10000_joined"]["same_run"]["by_region"]
    assert not d["holds"]  # the answer below
    yield ("Does it help to join the two files of that step into one? Same people and regions", "No, not taken",
           f"One region gains {max(by.values()):.1f} points and another loses {-min(by.values()):.1f}, where the deletions themselves were called wrongly. Mean {d['same_run']['mean']:+.1f} points",
           "[16](#figure-16)", "[Joined file](docs/frontier/FRONTIER_DUPLICATED_REGIONS_JOINED.md#result)")

    d = load("region_missing_development.json")
    run = d["standard_without_the_limit"]["same_run"]
    assert run["answer"] == "open"  # the answer below
    yield (f"Does the standard export lose accuracy because sites with over 20% missing genotypes are dropped? Development only: ten people used before, {d['regions_of_the_sample']} regions",
           "Open",
           f"Without the limit it gains {run['mean']:.2f} points of F1 on average (95% interval {run['interval_over_regions'][0]:+.2f} to {run['interval_over_regions'][1]:+.2f}), "
           f"but the median region gains {run['median_region']:.2f}. The limit stays", "[16](#figure-16)", "[Missing genotypes](docs/frontier/FRONTIER_DUPLICATED_REGIONS_MISSING.md#result)")

    d = load("region_larger_development.json")
    none = d["mean_percent_in_none"]
    assert d["answer"] == "build" and d["fall_mean"] >= 2 and d["fall_median"] >= 1  # the answer below
    yield (f"Would a panel of 100 haplotypes hold more of a person's changes than one of 40? Development only: ten people used before, {len(d['regions'])} regions",
           "Yes, by a count without reads",
           f"The share of true single-base changes that no panel haplotype has falls from {none['40']:.2f}% to {none['100']:.2f}%, by {d['fall_mean']:.2f} points on average and {d['fall_median']:.2f} in "
           "the median region (the rules asked for 2 and 1). It does not show that genotypes get better", "[17](#figure-17)",
           "[Larger panel](docs/frontier/FRONTIER_DUPLICATED_REGIONS_LARGER_PANEL.md#result)")

    d = load("region_scores_development.json")["spelling_in_small_groups"]
    gain = {o: d["differences"][f"pathwalk_exact minus {o}"] for o in ("mc", "standard")}
    assert abs(gain["mc"]["mean"]) < 0.5 < gain["standard"]["mean"] < 1.5  # the answer below
    yield ("Which panel genotypes duplicated regions best from short reads? Development only, three regions",
           "Path-walk with `--exact` and HPRC's route were level; no evidence for a panel",
           f"Mean F1 difference over ten people: {gain['mc']['mean']:+.1f} points against HPRC's route and {gain['standard']['mean']:+.1f} "
           "against the standard export. The main test did not confirm the lead over the export", "[9](#figure-9)",
           "[Region scoring](docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-ten-development-people-show)")

    d = load("gene_benchmark/gene_pairs_count.json")["assemblies"]
    chosen = [g for g in d if d[g]["read"]]
    left = [g for g in d if g != "SMN" and g not in chosen]
    assert left == ["HBA2", "NCF1"] and not d["HBA2"]["meets"]["changes"] and not d["NCF1"]["meets"]["confirmed"]  # the reasons below
    yield ("At which other disease genes with a near-identical copy can the long-read method of SMN be tried? Rule fixed before the count",
           f"{len(chosen)} of {len(chosen) + len(left)}, judged by assemblies alone",
           f"{', '.join(f'*{g}*' for g in chosen[:-1])} and *{chosen[-1]}*. *HBA2* has only {d['HBA2']['their_changes']} changes to check, and at *NCF1* the "
           "surroundings disagree about the gene's name. This count does not show how well the method works there",
           "[10](#figure-10)", "[Gene pairs](docs/frontier/FRONTIER_GENE_PAIRS.md#result-of-the-count)")

    d = {g: x for g, x in load("gene_benchmark/gene_pairs_reads_first.json")["genes"].items() if g != "SMN"}
    kept, missed = ([g for g in d if d[g]["all"]["result"] == r] for r in ("pass", "fail"))
    assert len(kept) + len(missed) == len(d) == 8  # the answer below
    wrong = {g: 100 * d[g]["all"]["wrong"] for g in d}
    after = {g: load("gene_benchmark/gene_pairs_reads_second.json")["genes"][g] for g in d}
    alone = [g for g in d if after[g]["disease_gene"]["result"] != "pass"]
    assert all(after[g]["all"]["result"] == "pass" for g in d) and alone == ["GBA1"]  # the answer below
    yield ("Does the long-read method of SMN work at these eight genes? Development only, twelve people, before and after two repairs",
           f"At {len(kept)} yes, in these people. The other {len(missed)} are within the limits only after the repairs",
           f"Wrong claims, first: {min(wrong[g] for g in kept):.1f} to {max(wrong[g] for g in kept):.1f}% at {', '.join(f'*{g}*' for g in kept)}; {min(wrong[g] for g in missed):.1f} to "
           f"{max(wrong[g] for g in missed):.1f}% at {', '.join(f'*{g}*' for g in missed)} (limit 5%). After the repairs: {min(100 * after[g]['all']['wrong'] for g in d):.1f} to "
           f"{max(100 * after[g]['all']['wrong'] for g in d):.1f}%, but {100 * after['GBA1']['disease_gene']['wrong']:.1f}% on *GBA1* itself. The faults were found in the same people, so new people are needed",
           "[13](#figure-13)", "[Gene pairs](docs/frontier/FRONTIER_GENE_PAIRS.md#second-comparison-after-the-repair)")


def headlines():
    """The short table of the top-level README, in plain words."""
    arm = {n: load(f"tier4_runs/tier4_arm_n{n}_p90_rep1.json")["graphs"] for n in (6, 20, 40)}
    whole, pieces = (arm[6][g] for g in ("arm.mono", "arm.hotspots1m"))
    f1 = [g["truth_a10k"]["all"]["total"]["f1"] for g in (whole, pieces)]
    assert abs(f1[0] - f1[1]) < 0.001 and arm[20]["arm.mono"]["missing"] and arm[40]["arm.mono"]["missing"]  # the answer below
    yield ("Can a graph be built in pieces?", "**Yes**",
           f"On an arm of chromosome 21, accuracy is {f1[0]:.3f} in one go and {f1[1]:.3f} in pieces. Peak memory falls from "
           f"{whole['cost']['max_peak_rss_mb'] / 1000:.1f} to {pieces['cost']['max_peak_rss_mb'] / 1000:.1f} GB", "[1](#part-1-a-graph-can-be-built-in-pieces)")

    hard = load("tier4_runs/tier4_hard_n6_p98_repe1.json")["graphs"]
    sd = {k: t["all"]["sd"]["f1"] for k, t in (("whole", hard["r22.mono"]["truth_a10k"]), ("pieces", hard["r22.windows0"]["truth_a10k"]),
                                               ("walk", hard["r22.mono"]["truth_pathwalk"]))}
    assert min(sd["pieces"], sd["walk"]) - sd["whole"] > 0.05
    yield ("How are variants in duplicated DNA read best?", "**From a graph built in pieces, or with path-walk**",
           f"Accuracy {sd['whole']:.2f} in one go with the standard export, {sd['pieces']:.2f} in pieces, {sd['walk']:.2f} in one go with path-walk (one region)",
           "[2](#part-2-path-walk-better-at-one-duplicated-region-no-gain-shown-across-60)")

    first, second = (load(f"frontier_runs/frontier_realistic_{r}.json")["analysis"]["paired_in_sd_f1_gain"] for r in ("combined", "rept2"))
    better = [f"{sum(v > 0 for v in g.values())} of {len(g)}" for g in (first, second)]
    assert better == ["8 of 11", "11 of 11"]
    yield ("Does path-walk also help to genotype new people?", "**At one region, in the second of two tests**",
           f"Better in {better[1]} people. The first test, with {better[0]}, had missed its rule", "[2](#part-2-path-walk-better-at-one-duplicated-region-no-gain-shown-across-60)")

    step = next(x for x in load("region_scores_main.json")["score"]["steps"] if x["tested"])
    assert step["against"] == "mc" and step["claim"] == "no worse" and not step["shown"]
    yield ("Does path-walk help across many duplicated regions?", "**Not shown**",
           f"In {step['regions']} random regions and {step['people']} new people it is {-step['gain']:.1f} points behind the route of the Human Pangenome Reference Consortium on "
           f"average. The 95% interval, {-step['interval'][0]:.1f} behind to {step['interval'][1]:.1f} ahead, is too wide to call it \"no worse\"", "[2](#part-2-path-walk-better-at-one-duplicated-region-no-gain-shown-across-60)")

    d = load("gene_benchmark/smn_long_reads_main.json")
    named = d["readings"]["all molecules"]["changes"]
    assert named["wrong gene"] == 0 and d["readings"]["all molecules"]["mean_over_people_percent"]["right gene"][1] > 99
    yield ("Can long reads put a change on the right one of two near-identical genes?", "**Yes at *SMN1* and *SMN2***",
           f"{named['right gene']:,} of {sum(named.values()):,} changes on the right gene, none on the wrong one, in {d['people']} new people",
           "[3](#part-3-long-reads-find-the-right-gene-copy-at-smn)")


def table(header, rows):
    return "\n".join([header, "|" + "---|" * (header.count("|") - 1)] + ["| " + " | ".join(r) + " |" for r in rows])


def pages():
    """Each page with the table that belongs between its markers."""
    yield ROOT / "README.md", table("| Question | Answer so far | What it rests on | Part |", headlines())
    full = table("| Question | Answer | Numbers | Figure | Write-up |", rows())
    yield ROOT / "docs" / "RESULTS.md", full.replace("](docs/", "](")


def main():
    for page, new_table in pages():
        text = page.read_text()
        head, rest = text.split(START)
        new = f"{head}{START}\n{new_table}\n{END}{rest.split(END)[1]}"
        if new == text:
            continue
        if "--check" in sys.argv[1:]:
            sys.exit(f"{page.relative_to(ROOT)}: table is out of date, run python3 scripts/readme_glance.py")
        page.write_text(new)


if __name__ == "__main__":
    main()
