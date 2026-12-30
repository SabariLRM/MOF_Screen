"""The main report of a screen run, in Markdown. It repeats numbers from the tables and explains them; it computes nothing new except the comparison with measured selectivity."""
from __future__ import annotations
import json, math, statistics
from collections import Counter
from .. import literature, prov
from . import evidence, feed, heavy, judge, order, pores
from .settings import cfg, limit

FOUR = ("UiO-66", "HKUST-1", "MIL-100(Al)", "MOF-808")             # the reference selectivities named in the project's brief
LANDING = ("NU-1000", "UiO-66", "ZIF-8", "HKUST-1")                # frameworks whose place is always reported
num = lambda x, d=2: "none" if x is None else f"{x:,.{d}f}"
md = lambda head, rows: ["| " + " | ".join(head) + " |", "|" + "---|" * len(head), *("| " + " | ".join(str(c).replace("|", "/") for c in r) + " |" for r in rows), ""]
link = lambda d: f"[{d}](https://doi.org/{d})" if d else "none"
called = lambda x: x["name"] or x["source_identifier"] or x["mof_id"]          # x: a row of ranking.csv


def where(s, name) -> dict:
    """What became of a named framework: every structure of it, the one that stands for it, and its row in the ranking."""
    core = (s.refs.get(name) or {}).get("core"); mine = [i for i in s.of if s.is_a(i, name)]
    if not mine: return dict(name=name, found=0)
    r = next((r for r in [*s.ranking, *s.unranked] if r["core"] == core), None); i = r["id"] if r else min(mine, key=lambda i: ((judge.PASS, judge.REVIEW, judge.OPEN, judge.FAIL).index(s.verdicts[i]["status"]), s.order_of(s.of[i][0])))
    return dict(name=name, found=len(mine), id=i, row=r, verdict=s.verdicts[i], source=sorted(s.of[i], key=s.order_of)[0])


def absent(s, name=None) -> str:
    """Why a named framework has no row, in a pilot and in a full run."""
    n = sum(map(len, s.of.values()))
    if why := (cfg().get("no_reference") or {}).get(name): return why
    return f"not among the {n} files drawn for this pilot" if n < len(s.files) else "no open crystal structure of it was identified among the supplied files; none was put in its place"


def selectivity(s) -> list:
    """Measured selectivity for HMF over levulinic acid beside the calculated comparison of shapes. The two are different quantities."""
    P = {(p["adsorbent"], p["other"]): p for p in literature.pairs()}; out = []
    for n in FOUR:
        p = P.get((n, "levulinic_acid")); w = where(s, n); a = (w.get("row") or {}).get("props", {}).get("acid", {}) if w["found"] else {}
        b = heavy.found(s, w["id"]) if w["found"] else {}; e = [b.get(g, {}).get("energy_kJ_mol") for g in ("HMF", "levulinic_acid")]
        out.append(dict(name=n, measured=p["alpha"] if p else None, doi=p and p["doi"], how=p and p["how"], T=p and p["T"], time=p and p["time"], pH=p and p["pH"], together=p and p["together"], note=p and p["note"], ratio=a.get("fit_ratio"), ratio_error=a.get("fit_ratio_error"), energy_difference=e[0] - e[1] if None not in e else None,
                        structure=f"{w['source']['dataset']}: {w['source']['path']}" if w["found"] else None, status=w["verdict"]["status"] if w["found"] else None, why=None if w["found"] else absent(s, n)))
    return out


span = lambda m: f"{m['low_mg_g']:.0f}" if round(m["low_mg_g"]) == round(m["high_mg_g"]) else f"{m['low_mg_g']:.0f} to {m['high_mg_g']:.0f}"          # a measured uptake at the feed's concentration, mg/g


def measured_frameworks(s) -> list:
    """Every framework with a published HMF uptake: the crystal file that stands for it, how it was identified, and what became of it."""
    how = cfg().get("references") or {}; out = []
    for n, m in s.tested.items():
        w = where(s, n); r = w.get("row"); up = "none at the feed's concentration" if m["low_mg_g"] is None else span(m)
        if not w["found"]: out.append([n, up, link(m["doi"]), "none", absent(s, n), "none", "none"]); continue
        i = w["id"]; out.append([n, up, link(m["doi"]), f"{w['source']['dataset']}: {w['source']['name']}, {w['found']} structure{'s' if w['found'] > 1 else ''}", how[n]["identified_by"] if n in how else "listed under this name in config/stability.yaml or config/benchmark.yaml, with its database entry", w["verdict"]["status"] + (f" ({w['verdict']['reason'][:160]})" if w["verdict"]["reason"] and w["verdict"]["status"] != judge.PASS else ""), f"{r['rank']}, by {r['ranked_by']}" if r and r.get("rank") else "none"])
    return md(["framework", "measured HMF uptake at 5 g/L (mg/g)", "paper", "crystal file", "how it was identified, or why there is none", "status", "rank"], out)


def agreement(x) -> str:
    if x["structure"] is None: return x["why"]
    if x["ratio"] is None: return "no calculated ratio: " + ("the framework did not pass, so it was not calculated" if x["status"] != judge.PASS else "one of the two molecules never fitted")
    if x["measured"] is None: return "no measured value"
    a, b = x["measured"] > 1.1, x["ratio"] > 1.1; c, d = x["measured"] < 0.9, x["ratio"] < 0.9
    return "both favour HMF" if a and b else "both favour levulinic acid" if c and d else "both close to 1" if not (a or b or c or d) else "they disagree"


def candidate(s, r, x) -> list:
    """One of the first ten, in words. r: ranking row; x: the same row as in ranking.csv."""
    w, o = r.get("weights") or {}, r.get("other_charges") or {}; b = heavy.found(s, r["id"]); e = {g: b.get(g, {}).get("energy_kJ_mol") for g in heavy.GUESTS}; m = r["measured"]; title = called(x)
    L = [f"### {r['rank']}. {title}", "", f"- **Source:** {x['source']}, `{x['original_filename']}`; {x['source_files']} source file{'s' if x['source_files'] > 1 else ''}; identifier {r['id']}; formula {x['formula']}.", f"- **Made?** {x['synthesis_status']}. {x['synthesis_evidence']}",
         f"- **Place:** rank {r['rank']}{', placed ' if r['ranked_by'].startswith('last') else ' by '}{r['ranked_by'].replace('last: ', 'last because ')}; unweighted tier {r['tier']}; rank {r['equal_weight_rank'] or 'none'} by the equal-weight score and {r['rank_without_hydrophobicity'] or 'none'} without hydrophobicity; pH 2.2 {'rank ' + str(r['rank_A']) if r.get('rank_A') else x['status_pH_2.2']}, pH 7 {'rank ' + str(r['rank_B']) if r.get('rank_B') else x['status_pH_7']}."]
    if m and m["low_mg_g"] is not None: L.append(f"- **Measured HMF uptake:** {span(m)} mg/g at the feed's HMF concentration, {link(m['doi'])}. {m['not_ranked_because'] or m['warning']}")
    L += [f"- **Calculated:** opening {num(x['limiting_pore_diameter_A'])} A, largest cavity {num(x['largest_cavity_diameter_A'])} A, {'no channel wide enough for HMF in the rigid crystal' if x['channel_directions'] == 'none wide enough' else 'channels along ' + str(x['channel_directions'])}; geometric packing {num(x['HMF_packing_capacity_mg_g'], 0)} mg/g; {num(x['aromatic_faces_mmol_g'])} mmol/g aromatic faces, {num(x['HBD_mmol_g'])} hydrogen-bond donors, {num(x['HBA_mmol_g'])} acceptors within reach; hydrophobicity {num(r['dry'])} with PACMAN's and {num(r['dry_eqeq'])} with EQeq's charges.",
          f"- **Stability in water:** {x['stability_evidence']}" + (f" Main source: {', '.join(map(link, x['stability_doi']))}." if x["stability_doi"] else ""),
          f"- **HMF against levulinic acid:** fit ratio {num(x['HMF_advantage_over_levulinic_acid_fit_ratio'])} (shape only).",
          "- **Binding:** " + (f"{heavy.LABEL}, HMF {e['HMF']:.0f}, levulinic acid {e['levulinic_acid']:.0f}, water {e['water']:.0f} kJ/mol. The differences say nothing about selectivity, because better places may have been missed" + (f". More than adsorption: {x['binding_that_is_more_than_adsorption']}" if x["binding_that_is_more_than_adsorption"] else "") if None not in e.values() else f"not estimated: {heavy.hopeless(s, r['id']) or 'the queue has not come to it'}") + ".",
          f"- **Warnings:** {x['warnings'] or 'none raised'}.", f"- **How steady is its place?** In the first ten in {num(w.get('percent_in_top_10'), 1)}% of 5,000 random weightings ({f"always rank {w.get('best_rank')}" if w.get('best_rank') == w.get('worst_rank') else f"ranks {w.get('best_rank')} to {w.get('worst_rank')}"}); " + ((f"with EQeq's charges it moves {'down' if o['moves_by'] > 0 else 'up'} by {abs(o['moves_by']):,} {'place' if abs(o['moves_by']) == 1 else 'places'}." if o["moves_by"] else "with EQeq's charges it keeps its place.") if o else "EQeq gives it no charges, so there is no second value.")]
    return L + [""]


def shortlist(L, row, key) -> list:
    """A table of the first ten by one of the ranks."""
    return md(["rank", "framework", "metals", "opening (A)", "room (mg/g)", "stability in water, pH 2.2 / pH 7", "warnings"], [[r[key], f"{called(row[r['id']])}", row[r["id"]]["metals"], num(row[r["id"]]["limiting_pore_diameter_A"]), num(r["room"], 0), f"{row[r['id']]['stability_pH_2.2']} / {row[r['id']]['stability_pH_7']}", (row[r["id"]]["warning_kinds"] or "none").replace(" ", ", ").replace("_", " ")] for r in sorted((r for r in L if r.get(key)), key=lambda r: r[key])[:10]])


def known(s, L, row, n=10) -> list:
    """The same order, only frameworks that a paper reports as made and as surviving, first in acid like the feed's and then in water near pH 7: where an experiment can start with the least preparation."""
    tested = lambda p: "to".join(f" {x:g} " for x in p).strip() if isinstance(p, list) else p or "not stated"; out = []
    for k, col, what, where in (("A", "stability_pH_2.2", "survives acid", "in acid like the feed's: in strong acid, or over a range of pH that includes 2.2"), ("B", "stability_pH_7", "survives water", "in water near pH 7")):
        if G := [r for r in L if r.get(f"rank_{k}") and row[r["id"]]["synthesis_status"] == "made" and row[r["id"]][col] == "supported"]:
            out += [f"The same order, but only frameworks that a paper reports as made and that are published as surviving {where} ({len(G):,} here)." + (" The others are not worse, only less known: they need a synthesis or a stability test first. A sibling is another framework of the same series, such as one with another metal or a longer linker." if not out else ""), "",
                    *md(["rank", "framework", "metals", "opening (A)", "room (mg/g)", "made in", what, "tested on", "tested at pH", "at pH 7" if k == "A" else "at pH 2.2", "warnings"], [[r["rank"], called(x := row[r["id"]]) + (", already tested with HMF" if r["measured"] else ""), x["metals"], num(x["limiting_pore_diameter_A"]), num(r["room"], 0), link(x["structure_doi"] or (s.reported.get(s.core(r["id"])) or {}).get("doi") or (r["measured"] or {}).get("doi")), link(e["doi"]), "this framework" if e["evidence"] == "this_framework" else "a sibling", tested(e.get("pH_tested")), x["status_pH_7" if k == "A" else "status_pH_2.2"], (x["warning_kinds"] or "none").replace(" ", ", ").replace("_", " ")] for r in G[:n] for e in [s.stability(r["id"])[k]]])]
    return out


def feed_table(s) -> list:
    """The two feeds, and the molecules as they were verified."""
    a, b = feed.case("A"), feed.case("B"); f = lambda x: f"{100 * x:.1f}%"
    return ["## Feed and molecules", "", *md(["", "pH 2.2, as received", "pH 7, neutralised"], [["pH", a["pH"], b["pH"]], ["levulinic acid present as levulinate", f(a["fraction_ionised"]["levulinic_acid"]), f(b["fraction_ionised"]["levulinic_acid"])], ["formic acid present as formate", f(a["fraction_ionised"]["formic_acid"]), f(b["fraction_ionised"]["formic_acid"])], ["strong base needed (mol/L)", "none", f"{b['strong_base_needed_mol_per_L']:.2f}"]]),
            f"Both contain {a['concentrations_g_per_L']['HMF']:g} g/L HMF, {a['concentrations_g_per_L']['levulinic_acid']:g} g/L levulinic acid, {a['concentrations_g_per_L']['formic_acid']:g} g/L formic acid and {a['concentrations_g_per_L']['glucose']:g} g/L glucose at {a['temperature_K']} K ({link(a['feed_source_doi'])}). The settings of each case are in `operating_pH_2.2.yaml` and `operating_pH_7.yaml`.", "",
            *md(["molecule", "PubChem", "InChIKey", "PubChem, 3D record and SMILES agree"], [[n.replace("_", " "), v["pubchem_cid"], v.get("inchikey_rdkit_from_3d_record", "none"), "yes" if v["verified"] else "NO: " + str(v.get("reason") or v.get("shapes_that_are_another_molecule"))] for n, v in s.molecules.items()])] if s.molecules else []


def shared(r) -> str:
    """What the final check found out about duplicates, in words."""
    L = r["duplicates_with_another_verdict_alone"]; n = Counter(f"{own} instead of {both}" for _, _, both, own in L); return f"files that count as duplicates take the pore verdict of one of them. Of {r['duplicates_measured_alone']} random ones whose opening lies close to a limit, {len(L)} would have got another verdict on their own" + (f" ({', '.join(f'{v} {k}' for k, v in n.most_common())})" if n else "") + "."


def short_bonds(r) -> str:
    """What the final check found out about the hydrogens in X-ray structures, in words."""
    a, n, k = r["passing_by_less_than_0_3_A"], r["measured_with_normal_hydrogens"], len(r["narrower_than_HMF_then"])
    return f"Zeo++ takes hydrogens where the file has them. X-rays place them about 0.14 A too close to their atoms, so openings read slightly wide. {a:,} ranked frameworks pass by less than 0.3 A. Of {n:,} random ones, {k:,} would be narrower than HMF with the bond lengths from neutron diffraction (10.1107/S0108768110012048), and would be in review" + (f". That makes about {int(round(k / n * a, -1 if a > 100 else 0)):,} of all ranked frameworks." if k else ".")


def closing(s, c, show=50) -> str:
    """What a full run shows at its end: the nine items the brief asks for."""
    D = [d for d in c["datasets"] if d["cifs_in_this_run"]]; Q = c["status"]; S = ("PASS", "FAIL", "REVIEW", "COULD NOT ASSESS"); low = lambda k: k.lower().replace(" ", "_"); p = heavy.progress(s); row = {r["mof_id"]: r for r in outputs_rows(s)}; done = []
    for r in s.ranking:
        b, f = heavy.found(s, r["id"]), {g: s.st.get(f"dft_{g}", r["id"]) if s.heavy_have["dft", g].get(r["id"]) == s.heavy_keys["dft", g] else None for g in heavy.GUESTS}; x = [*(b.get(g) for g in heavy.GUESTS), *f.values()]
        if any(x): done.append([r["rank"], called(row[r["id"]]), *("not run" if v is None else f"{v['energy_kJ_mol']:.0f}" if "energy_kJ_mol" in v else v.get("kind", "failed") for v in x)])
    prints = lambda n, what: [f"## {n}. {what}", ""]; lost = [r for r in s.verdicts.values() if r["status"] == judge.OPEN]; v = s.out / "validation"; read = lambda f: (v / f).read_text().partition("\n")[2].strip() if (v / f).exists() else "Not run."
    L = ["# End of the run", "", *prints(1, "Collections"), *md(["collection", "folder", "CIFs", "provenance"], [[d["name"], f"`{d['directory']}`", f"{d['cifs_in_this_run']:,}", d["provenance"]] for d in D]),
         *prints(2, "Files and structures"), f"{c['files']:,} CIFs, {c['distinct_contents']:,} distinct contents, {c['structures']:,} distinct structures. {c['duplicate_files']:,} files repeat a structure; {c['in_more_than_one_dataset']:,} structures occur in more than one collection.", "",
         *prints(3, "Results"), *md(["", *S], [["all collections", *(f"{Q['overall'][k]:,}" for k in S)], *([f"all collections, {judge.CASE[a]}", *(f"{Q[a][k]:,}" for k in S)] for a in judge.CASE), *([d["name"] + f" ({d['dataset']})", *(f"{d['structures_' + low(k)]:,}" for k in S)] for d in D)]),
         *prints(4, "Recommended experimental testing order"), f"{len(s.ranking):,} frameworks. The first {min(show, len(s.ranking))} are here and all of them in `ranking.csv`, each with its source files and collections.", "", *md(["rank", "framework", "made?", "pH 2.2 / pH 7", "tier", "source"], [[r["rank"], called(x), x["synthesis_status"], f"{x['status_pH_2.2']} / {x['status_pH_7']}", r["tier"], f"{x['source']}: {x['original_filename']}"] for r in s.ranking[:show] for x in [row[r["id"]]]]),
         *prints(5, f"Heavy calculations, kJ/mol ({heavy.LABEL})"), *((*md(["rank", "framework", *(f"UMA, {g.replace('_', ' ')}" for g in heavy.GUESTS), *(f"DFT, {g.replace('_', ' ')}" for g in heavy.GUESTS)], done), heavy.agreed(heavy.agreement(s)), "", heavy.STARTS, "") if done else ["None was run.", ""]),
         *prints(6, "How far the heavy queue came"), f"Highest rank with every job finished: {p['highest_rank_complete'] or 'none'}. " + (f"Next: rank {p['next']['rank']}, {p['next']['mof_id']}, {p['next']['task']}. It stopped because {(getattr(s, 'heavy_note', None) or {}).get('stopped_because', 'it was not run')}." if p["next"] else "Nothing is left to do."), "",
         *prints(7, "What is missing or uncertain"), f"- {len(lost):,} structures could not be assessed (`not_assessed.csv`), and {f'''{c['frameworks_passing_without_rank']:,} passing frameworks have no rank because a calculation is missing''' if c['frameworks_passing_without_rank'] else 'every passing framework has a rank'}.", f"- Stability in water is unknown for {c['unknown_stability']:,} structures that reached that check (`unknown_stability.csv`).", *(f"- Unresolved provenance: {d['name']}. {d['provenance_evidence']}" for d in D if d["provenance"] != "resolved"), f"- {heavy.no_gcmc()}", f"- {heavy.WHY_NOT['levulinate']}", "- No binding energy has been validated, and the order is not a prediction of uptake.", "",
         *prints(8, "Validation"), read("core2024.md"), "", *([read("core2024_full_run.md"), ""] if (v / "core2024_full_run.md").exists() else []), read("second_database.md"), "", *prints(9, "Protected files and original CIFs"), (s.out / "integrity.md").read_text().partition("\n")[2].strip() if (s.out / "integrity.md").exists() else "Not checked.", ""]
    return "\n".join(L)


def alone(s, check, what, kind=True) -> int:
    """How many structures are in review only because of one check and one reason."""
    return sum(v[what] == kind and v["status"] == judge.REVIEW and not any(t[1] == judge.REVIEW and t[0] != check for t in v["cases"]["B"]["steps"]) for v in s.verdicts.values())


def outputs_rows(s) -> list:
    from . import outputs
    return [outputs.listed(s, r) for r in s.ranking]


def bound_water(s) -> str:
    """How far the order depends on water that a file has lost."""
    P = s.dried; lost = {n: sum("stripped_water" in s.warned.get(r["id"], {}) for r in s.ranking[:n]) for n in (100, 1000)}
    if not P: return "- **Water on the metals.** No framework passes both with its water and as a dried file, so nothing shows what a missing water does to the order."
    up = [(a, b) for a, b in P if b["rank"] <= 100]; both = [(a["dry"], b["dry"]) for a, b in up if None not in (a["dry"], b["dry"])]; r = [a["rank"] for a, b in up]
    L = [f"- **Water on the metals.** {len(P):,} frameworks stand in the order with the water on their metals and pass as a dried file as well. If the dried files stood for them, {len(up)} of them would be among the first 100, against {sum(a['rank'] <= 100 for a, b in P)} now."]
    if up: L += [f"With their water those {len(up)} have ranks from {min(r):,} to {max(r):,}, {statistics.median(r):,.0f} at the median. {sum(a['room'] < b['room'] for a, b in up)} of them have less room than when dried, and {sum(a < b for a, b in both)} attract water more strongly. In the classical model a bare metal draws water less than the same metal with a water molecule on it, although the crystals show that water sits there."]
    return " ".join([*L, f"{lost[100]} of the first 100 frameworks, and {lost[1000]} of the first 1,000, stand in it as files that lost such water (`stripped_water`), because no complete file of them passes with as few doubts. **They probably stand too high.** `validation/water_on_the_metals.csv` lists every pair."])


def lower_limit(s) -> list:
    """Frameworks that take up more HMF than the packed room holds."""
    M = [r for r in s.ranking if r["ranked_by"].startswith("measured")]; over = [r for r in M if r["measured"]["low_mg_g"] > r["room"]]
    return [f"The packed room is a lower limit and no capacity: rigid molecules placed at random leave gaps, and a rigid crystal cannot widen. {len(over)} of the {len(M)} frameworks ranked by their uptake take up more than it holds: " + ", ".join(f"{' or '.join(r['names'])} ({span(r['measured'])} mg/g against {r['room']:.0f})" for r in over) + ".", ""] if over else []


def main(s, out, c, ranked) -> str:
    q, T = c["status"], limit("pore_review_margin")["value_A"]; made = c["made"]; R = s.ranking; row = {r["mof_id"]: r for r in ranked}; Z = {k: v for k, v in c["gates"].items()}; name = lambda r: called(row[r["id"]])
    L = [f"# Screening of supplied MOF structures for recovering HMF from water{' (pilot)' if c['where'] != 'full' else ''}", "", "The order below is a **recommended experimental testing order**. It is not a prediction of which framework adsorbs best: no model here has passed every test against measured isotherms of HMF, and none enters the order.", "", "## Summary", "",
         *md(["", "count"], [["CIF files", f"{c['files']:,}"], ["distinct file contents", f"{c['distinct_contents']:,}"], ["distinct structures", f"{c['structures']:,}"], ["files that repeat a structure", f"{c['duplicate_files']:,}"], ["structures found in more than one collection", f"{c['in_more_than_one_dataset']:,}"], *([k, f"{v:,}"] for k, v in q["overall"].items()),
             ["reached the stability check, stability unknown", f"{c['unknown_stability']:,}"], ["made (a paper or database entry reports the crystal)", f"{made.get('made', 0):,}"], ["of these, the paper is known from another supplied file that shows the same crystal", f"{len(getattr(s, 'shared', {})):,}"], ["hypothetical", f"{made.get('hypothetical', 0):,}"], ["not established whether made", f"{made.get('unknown', 0):,}"], ["passing frameworks in the ranking (several structures of one framework count once)", f"{c['frameworks_ranked']:,}"], ["passing frameworks without a rank, because a calculation is missing", f"{c['frameworks_passing_without_rank']:,}"]]),
         "The overall status is the better of the two operating cases; where they differ, `status_differs_because` in the tables says how.", "", *md(["", "pH 2.2 (as received)", "pH 7 (neutralised)"], [[k, f"{q['A'][k]:,}", f"{q['B'][k]:,}"] for k in judge.CASE and q["overall"]]),
         "### Collections", "", *md(["collection", "CIFs", "distinct structures", "also elsewhere", *("PASS", "FAIL", "REVIEW", "COULD NOT ASSESS"), "ranked", "provenance"], [[d["name"] + (f", {d['database_version']}" if sum(x["name"] == d["name"] for x in c["datasets"]) > 1 else ""), f"{d['cifs_in_this_run']:,}", f"{d['unique_structures']:,}", f"{d['also_in_another_dataset']:,}", f"{d['structures_pass']:,}", f"{d['structures_fail']:,}", f"{d['structures_review']:,}", f"{d['structures_could_not_assess']:,}", f"{d['ranked']:,}", d["provenance"]] for d in c["datasets"] if d["cifs_in_this_run"]]),
         "## What each check did", "", "The checks run from the cheapest to the dearest, and a structure leaves at its first definitive failure. Only these checks can reject.", ""]
    for k, ph in judge.CASE.items(): L += [f"**{ph}**", "", *md(["check", "entering", "pass", "fail", "review", "not assessed", "skipped"], [[f"{g['check']} {g['name']}", *(f"{g[x]:,}" for x in ("entering", "passing", "failing", "review", "not_assessed", "skipped"))] for g in Z[k]])]
    L += [f"- **D** compares Zeo++'s limiting diameter with HMF's narrowest width, {pores.width():.2f} A. Up to {T:g} A below goes to review. That margin is a judgement call, not a physical constant.", *([f"- **Duplicates**: {shared(i)}"] if c["where"] == "full" and (f := s.out / "integrity.json").exists() and "duplicates_measured_alone" in (i := json.loads(f.read_text())) else []), *([f"- **Hydrogens**: {short_bonds(i)}"] if c["where"] == "full" and f.exists() and "measured_with_normal_hydrogens" in i else []), f"- **F** makes {limit('placement')['first']:,} and if needed {limit('placement')['most']:,} random placements of each HMF conformer. Running out is a failure within that budget, not a proof.", f"- **B** sends chains, layers and cages to review if they do not touch each other in the file: the space between them is then not shown to be a pore. {alone(s, 'B', 'apart'):,} structures are in review for this alone.", f"- **C** sends a file to review if ions that balance its framework are missing from it. That is so if its collection, its own paper or most crystals of the framework say that it is charged, if another file of the same crystal still holds the ions, or if its atoms have no room for the hydrogens that could balance the formula instead ({alone(s, 'C', 'missing', 'ions missing'):,} structures in review for this alone). The same holds if another source shows that a metal-bearing part of the crystal is missing ({alone(s, 'C', 'missing', 'part missing'):,}). The complete files are judged by themselves.", "- **G** fails a framework only on published breakdown in water at the feed's pH. Unknown stability is not a failure and not a confirmation; see `unknown_stability.csv`.",
          "- Published evidence that a framework opens for molecules of this size turns a failure of the rigid crystal at D, E or F into a pass, marked `flexibility_override`. "
          f"Where a framework is published as one that opens, but only for smaller guests, the failure becomes a review: {sum(v['opens_for_smaller_guests'] for v in s.verdicts.values()):,} structures.", "", "## The first ten to test", "", "By the overall order, which takes a framework that passes at either pH:", "", *shortlist(R, row, "rank"), "Only frameworks that pass at pH 2.2, where the feed is acidic as it comes. This is the list to use if the stream is not neutralised:", "", *shortlist(R, row, "rank_A"), *known(s, R, row), "The first ten of the overall order in detail:", ""]
    for r in R[:10]: L += candidate(s, r, row[r["id"]])
    if not R: L += ["No framework passed.", ""]
    L += ["### How the order is made", "", f"Frameworks with a measured HMF uptake come first, by that uptake ({sum(r['ranked_by'].startswith('measured') for r in R)} here). The others follow by unweighted tiers over packed room, aromatic faces, hydrogen-bonding sites and hydrophobicity: tier 1 holds those that no other framework matches or beats on all four. Inside a tier the equal-weight score settles the listing. Frameworks that HMF fits into only if atoms overlap by up to 0.4 A ({sum(r['ranked_by'].startswith('last') for r in R)} here) come last, because their rigid crystal has no room for it. Hydrophobicity's benefit is contested, so a ranking without it stands beside the score.", ""]
    L += ["## Frameworks with a measured HMF uptake", "", "Nothing was put in the place of a framework without a matching crystal file. An uptake is used for the order only where its paper supports it; `ranking.csv` says why not otherwise.", "", *measured_frameworks(s), *lower_limit(s)]
    L += ["## Comparison with experiment", "", "Measured: how much more HMF than levulinic acid a powder takes up from a mixture, per unit of starting concentration. Calculated: how much more often a random placement of HMF fits than one of levulinic acid. The second knows only shape. Agreement would not prove it right, and nothing was adjusted to improve it.", ""]
    X = selectivity(s); L += md(["framework", "measured selectivity", "source", "conditions", "calculated fit ratio", "binding, HMF minus levulinic acid (kJ/mol)", "structure used", "result"], [[x["name"], num(x["measured"], 3), link(x["doi"]), f"{x['T']}, {x['time']}, pH {x['pH'] or 'not stated'}; with {', '.join(x['together'] or []).replace('_', ' ')}" if x["doi"] else "none", f"{x['ratio']:.2f} ± {x['ratio_error']:.2f}" if x["ratio"] else "none", num(x["energy_difference"], 1), x["structure"] or "none", agreement(x)] for x in X])
    L += ["The mixtures were 20 g/L HMF with 5 g/L of each other solute at 30 C for 2 h. The screening feed has 5 g/L HMF beside 20 g/L levulinic acid at 25 C, so none of these values is directly comparable with it. The selectivities were worked out from printed uptakes and starting concentrations (supporting information only), except where the paper prints them.", "", "### Where four known frameworks land", ""]
    W = [where(s, n) for n in LANDING]; L += md(["framework", "structures", "status", "pH 2.2", "pH 7", "rank", "tier", "why, and warnings"], [[w["name"], w["found"], *((w["verdict"]["status"], w["verdict"]["cases"]["A"]["status"], w["verdict"]["cases"]["B"]["status"], w["row"]["rank"] if w["row"] else "none", w["row"]["tier"] if w["row"] else "none", "; ".join(x for x in (w["verdict"]["reason"], *(s.warned.get(w["id"], {}).values())) if x)[:600] or "no warning") if w["found"] else ("none",) * 5 + (absent(s, w["name"]),))] for w in W])
    q0 = [("with an element that is not in its table" if "table" in w else "too large for the memory" if "memory" in w else "for which its equations fail" if "equations" in w else "for which the calculation stopped") for i, r in s.st.all("eqeq", {r["id"] for r in R}) if (w := r.get("not_assessed"))]
    top = {n: order.robust(R, n) for n in order.LEVELS}; most = next((n for n, v in top.items() if v), None); both = [r for r in R if r["top_in_both"]]; n2 = [r for r in R if r["other_charges"]]; mv = sorted(abs(r["other_charges"]["moves_by"]) for r in n2)
    L += ["## How firm is the order?", "", f"- **Weights.** Of the first ten by the equal-weight score, the share of 5,000 random weightings that keep each in the first ten: " + (", ".join(f"{name(r)} {r['weights']['percent_in_top_10']:.0f}%" for r in sorted((r for r in R if r["weights"]), key=lambda r: r["equal_weight_rank"] or 1e9)[:10]) or "none") + ".",
          f"- **Without hydrophobicity.** In the first ten of the score both with and without it: " + (", ".join(map(name, both)) or "none") + ".", f"- **Other charges.** EQeq's charges give a second hydrophobicity for {len(n2):,} frameworks. The place in the equal-weight ranking moves by {mv[len(mv) // 2]:,} at the median and {mv[-1]:,} at most. Every value is in `ranking.csv`. EQeq (10.1021/jz3008485) is computed with converged sums, because the package's own sums depend on where the file puts the origin of the cell. " + (f"It has no charges for {len(q0):,} frameworks: " + "; ".join(f"{n:,} {w}" for w, n in Counter(q0).most_common()) + "." if q0 else "") if n2 else "- **Other charges.** No framework has a second value.",
          bound_water(s), "- **Frameworks that stay near the top whatever is chosen** (tiers, equal weights, without hydrophobicity, EQeq's charges, random weights): " + "; ".join(f"{len(v)} in the first {n:,}" + (f" ({', '.join(called(row[i]) for i in v[:12])}{' and others' if len(v) > 12 else ''})" if n == most else "") for n, v in top.items()) + f". For the first {order.TOP} places nine of ten random weightings count, for the others all of them. The column `stays_near_the_top` in `ranking.csv` marks them.", ""]
    L += feed_table(s); v = s.out / "validation"; L += ["## Do the databases reproduce?", ""]
    L += [(v / "core2024.md").read_text().partition("\n")[2].strip() if (v / "core2024.md").exists() else "The comparison with CoRE MOF 2024 has not been run.", ""]
    if c["where"] == "full" and (v / "core2024_full_run.md").exists(): L += [(v / "core2024_full_run.md").read_text().partition("\n")[2].strip(), ""]
    L += [(v / "second_database.md").read_text().partition("\n")[2].strip() if (v / "second_database.md").exists() else "The second database has not been run.", ""]
    L += ["## Heavy calculations", "", *(p := (out / "heavy_computation.md").read_text().splitlines()[2:] if (out / "heavy_computation.md").exists() else ["Not run."]), "", "## What can be trusted, and how far", "",
          *md(["kind", "what"], [["calculated directly", "pore diameters, surface and volume (Zeo++); whether a rigid HMF fits; contacts within reach; geometric packing; formula and charge balance"], ["measured, from papers", "HMF uptake and selectivity of the named frameworks, each with its DOI and conditions; most stability evidence"], ["supported by literature, not by a test of this framework", "stability taken from the metal-linker class; warnings on bare metals, open nodes and amines"],
              ["estimated", "water's affinity from a classical model with PACMAN's or EQeq's charges in a rigid dry pore; likely surface charge at pH 7; electrostatic potential"], ["not validated", "every binding energy; the ranking itself"], ["missing", "HMF isotherms for nearly all frameworks; simulated uptake and selectivity, because no model has passed every test against measured isotherms; levulinate at pH 7; kinetics and regeneration of untested frameworks"]]),
          "Little confidence should be placed in the exact order. The checks remove structures that cannot hold HMF or that are known to fall apart; the ranking says which of the remaining ones offer HMF more room and more contacts. It says nothing certain about how much HMF they take up from water beside four times as much levulinic acid.", "",
          *([f"{n:,} of the ranked frameworks let HMF in only while their metals are bare (`closed_by_water`). With water on the metals, as another crystal of them shows, the opening is too narrow or no room is left. In use the metals take up water again, unless HMF itself takes the site.", ""] if (n := sum("closed_by_water" in s.warned.get(r["id"], {}) for r in R)) else []),
          *([f"{n:,} more let HMF in only because something larger was taken off their metals, such as pyridine or dimethylformamide (`closed_as_made`). Another file of the same framework still holds it and is too narrow. Whether these frameworks survive its loss was not looked for.", ""] if (n := sum("closed_as_made" in s.warned.get(r["id"], {}) for r in R)) else []),
          "First experiments worth doing: powder diffraction before and after a day in the real feed at each pH; HMF uptake from water at 5 g/L; then the same with 20 g/L levulinic acid present, because that competitor decides whether the separation works." + (f" Read the warnings before making any of them: {n:,} of the ranked frameworks hold perchlorate, azide, silver acetylide or a linker whose dried frameworks can detonate (`energetic`). Other dangers of making or drying a framework were not looked for." if (n := sum("energetic" in s.warned.get(r["id"], {}) for r in R)) else ""), "", "## Files", "",
          "`structures/` holds the cleaned CIF, the copy used for calculations and the full record of the first ranked frameworks; `--export ID` writes any other.", "",
          "`ranking.csv`, `failed.csv`, `review.csv`, `unknown_stability.csv`, `stability_findings.csv` (every published finding used, with its conditions and level), `not_assessed.csv`, `structures.csv` (every structure with every source file), `dataset_manifest.csv`, `dataset_summary.csv`, `heavy_computation_queue.csv`, one folder per collection under `datasets/`. `store.sqlite` holds the cleaned structures, their audit trails and every stage's record with the hash of what it depends on. A `mof_id` is S and the first 15 digits of the SHA-256 of the cleaned CIF that was calculated.", ""]
    return "\n".join(L)
