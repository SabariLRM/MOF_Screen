"""The tables and reports of a screen run, all written from the stored results.

Empty cells are values that do not exist. Column names carry their units. Every table names a structure by the hash of its
cleaned atoms, and structures.csv links that name to every source file it came from.
"""
from __future__ import annotations
import csv, json, os, tempfile
from collections import Counter, defaultdict
from pathlib import Path
from .. import prov, stability
from . import evidence, heavy, judge, order, papers, pores, warn
from .settings import cfg, limit, say

STATUS = (judge.PASS, judge.FAIL, judge.REVIEW, judge.OPEN)
UNVALIDATED = "UNVALIDATED BINDING ESTIMATE"
NEEDED = {"B": "the ordered structure from the original paper, or a file in which the disorder is resolved", "C": "the counterions and hydrogens from the original paper, or a formula from chemical analysis",
          "D": "evidence that the framework flexes, a structure with a guest in it, or a flexible simulation of the opening", "E": "the same as for the opening", "F": "a longer placement search, or a flexible framework"}


def table(path, rows, columns=None) -> None:
    """Write a CSV in one step, so that a run that is stopped leaves the old file or the new one, never half of one."""
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True); columns = columns or list(dict.fromkeys(k for r in rows for k in r)) or ["empty"]
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False, newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, columns, extrasaction="ignore"); w.writeheader(); w.writerows({k: cell(r.get(k)) for k in columns} for r in rows)
    os.chmod(f.name, 0o644); os.replace(f.name, path)


def text(path, s) -> None:
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True); t = path.with_name(path.name + ".part"); t.write_text(s); os.replace(t, path)


def cell(v):
    if v is None: return ""
    if isinstance(v, bool): return "yes" if v else "no"
    if isinstance(v, float): return f"{v:.6g}"
    return "; ".join(map(str, v)) if isinstance(v, (list, tuple)) else " ".join(v.split()) if isinstance(v, str) else v


def manifest(s, log) -> None:
    """The inventory: collections, every file in them, and what the search left out. Written before anything is computed."""
    table(s.out / "dataset_manifest.csv", [dict(stable_id="F" + r["sha"][:15], dataset=r["dataset"], part=r["part"], file=r["path"], filename=r["name"], bytes=r["size"], sha256=r["sha"], source_identifier=r["ref"], doi=r["doi"], synthesis_status=r["made"], synthesis_evidence=r["evidence"], collection_says=r["label"]) for r in s.files])
    prov.write_json(s.out / "dataset_registry.json", dict(root=str(s.root), datasets=s.registry, log=log))


# ---- what the tables share
def source(s, i) -> dict:
    r = sorted(s.of[i], key=s.order_of)[0]; made, why, doi = s.made(i); c = s.fact(i)
    return dict(mof_id=i, name=", ".join(s.names.get(s.core(i), []) or sorted({x.split("named ")[1].split(";")[0] for r in s.of[i] if "named " in (x := r["label"] or "")})[:3]) or evidence.named_in_paper(doi, c), original_filename=r["name"], source=r["dataset"], source_file=r["path"], source_identifier=r["ref"], source_files=len(s.of[i]), other_datasets=sorted({x["dataset"] for x in s.of[i]} - {r["dataset"]}) or None,
                synthesis_status=made, synthesis_evidence=why, structure_doi=doi, formula=c.get("formula"), metals=" ".join(c["metals"]) if c.get("metals") else None, original_sha256=r["sha"])


def fingerprint(s, i) -> str | None:
    """Composition, bond graph, number of nets, and the mean distances to the 1st, 10th and 100th neighbour in A."""
    a = s.amd.get(s.sha_of[i]); c = s.fact(i); return f"{c['formula']} | {str(c['signature'])[:16]} | {c['nets']} net{'s' if c['nets'] != 1 else ''}" + (f" | {a[0]:.2f} {a[9]:.2f} {a[99]:.2f}" if a is not None else "") if c.get("signature") else None


def framework_id(s, i) -> str | None:
    """The same for every structure of one framework: surroundings, number of nets, net."""
    c = s.core(i); return (f"{c[0][:8]}-{c[1]}-{c[2][:8]}" if c[1] else c[0].split()[0]) if c else None          # without a bond graph, the name of the crystal


def states(v) -> dict: return {"status_pH_2.2": v["cases"]["A"]["status"], "status_pH_7": v["cases"]["B"]["status"], "overall_status": v["status"], "status_differs_because": v["differs"]}


def step(v, case, check): return next((x for x in v["cases"][case]["steps"] if x[0] == check), None)


def counts(s, ids=None) -> dict:
    """How many structures have each status, overall and at each pH."""
    V = [s.verdicts[i] for i in (ids if ids is not None else s.verdicts)]; f = lambda get: {k: n.get(k, 0) for k in STATUS} if (n := Counter(map(get, V))) is not None else {}
    return dict(overall=f(lambda v: v["status"]), A=f(lambda v: v["cases"]["A"]["status"]), B=f(lambda v: v["cases"]["B"]["status"]))


def gates(s, case) -> list:
    """What each check did, for one feed: entering, passing, failing, in review, open, and skipped because of an earlier result."""
    out = []
    for k, name in judge.CHECKS.items():
        n = Counter(x[1] for v in s.verdicts.values() if (x := step(v, case, k))); e = sum(n.values()); out.append(dict(check=k, name=name, entering=e, passing=n[judge.PASS], failing=n[judge.FAIL], review=n[judge.REVIEW], not_assessed=n[judge.OPEN], skipped=len(s.verdicts) - e))
    return out


# ---- ranking
def explain(s, r, b) -> str | None:
    """Why a value in this row is empty."""
    p, out = r["props"], []
    for k, name in (("geometry", "surface, volume and diameters"), ("contacts", "faces, donors and acceptors"), ("room", "packing capacity"), ("acid", "comparison with levulinic acid")):
        if why := p[k].get("not_assessed"): out.append(f"{name}: {why}")
    for k, name in (("water", "water affinity with PACMAN's charges"), ("water_eqeq", "water affinity with EQeq's charges")):
        if why := p[k].get("not_assessed"): out.append(f"{name}: {why}")
        elif not p[k].get("converged"): out.append(f"{name}: it did not settle, neither by uniform insertion nor by insertion around the strong sites")
    a = p["acid"]
    if "HMF" in a and "fit_ratio" not in a: out.append("fit ratio: " + " and ".join(n for n in ("HMF", "levulinic_acid") if not a[n]["fits"]).replace("_", " ") + f" never fitted in {a['HMF']['attempts']:,} random placements")
    if "potential_V" not in p["water"] and "not_assessed" not in p["water"]: out.append("electrostatic potential: HMF never fitted without a large overlap")
    if not r["measured"]: out.append("measured HMF uptake: none found")
    elif r["measured"]["low_mg_g"] is None: out.append(f"measured HMF uptake: {r['measured']['not_ranked_because']}")
    out.append("binding estimates: " + ("not reached by the heavy queue yet" if not b else "; ".join(f"{g}: {x['not_assessed']}" for g, x in b.items() if "not_assessed" in x) or "done")); return "; ".join(x for x in out if not x.endswith(": done")) or None


def listed(s, r) -> dict:
    """One row of ranking.csv."""
    i = r["id"]; v = s.verdicts[i]; c = s.fact(i); p = r["props"]; g, k, a, w, e = p["geometry"], p["contacts"], p["acid"], p["water"], p["water_eqeq"]; h, l = (a.get(n) or {} for n in ("HMF", "levulinic_acid")); m = r["measured"] or {}; S = s.stability(i); x = r.get("weights") or {}; o = r.get("other_charges") or {}
    st, so = k.get("strict") or {}, k.get("soft") or {}; hs, ls = h.get("surface") or {}, l.get("surface") or {}; pot = w.get("potential_V") or {}; b = heavy.found(s, i); f = s.flex.get(s.core(i)); num = lambda d, q: d.get(q) if "not_assessed" not in d else None; low = lambda n: (b.get(n) or {}).get("energy_kJ_mol"); charge, basis = s.surface.get(i, (None, None))
    row = dict(rank=r.get("rank"), ranked_by=r.get("ranked_by")) | source(s, i) | dict(structural_fingerprint=fingerprint(s, i), other_structures_of_this_framework=len(r["others"])) | states(v) | {
        "tier_unweighted": r.get("tier"), "rank_unweighted_tier": r.get("tier_rank"), "rank_pH_2.2": r.get("rank_A"), "rank_pH_7": r.get("rank_B"), "equal_weight_score_0_to_1": r.get("equal_weight_score"), "rank_equal_weight": r.get("equal_weight_rank"), "rank_without_hydrophobicity": r.get("rank_without_hydrophobicity"), "in_top_10_with_and_without_hydrophobicity": r.get("top_in_both"), "stays_near_the_top": s.steady.get(i),
        "weight_trials_in_top_10": x.get("times_in_top_10"), "weight_trials_in_top_10_percent": x.get("percent_in_top_10"), "weight_trials_mean_rank": x.get("mean_rank"), "weight_trials_best_rank": x.get("best_rank"), "weight_trials_worst_rank": x.get("worst_rank"),
        "measured_HMF_uptake_low_mg_g": m.get("low_mg_g"), "measured_HMF_uptake_high_mg_g": m.get("high_mg_g"), "measured_HMF_uptake_doi": m.get("doi"), "measured_HMF_uptake_conditions": m.get("conditions"), "measured_HMF_uptake_warning": (m.get("not_ranked_because") or m.get("warning")) if m else None,
        "aromatic_faces_mmol_g": st.get("faces_mmol_g"), "HBD_mmol_g": st.get("donors_mmol_g"), "HBA_mmol_g": st.get("acceptors_mmol_g"), "aromatic_faces_with_0.4_A_overlap_mmol_g": so.get("faces_mmol_g"), "HBD_with_0.4_A_overlap_mmol_g": so.get("donors_mmol_g"), "HBA_with_0.4_A_overlap_mmol_g": so.get("acceptors_mmol_g"),
        "HMF_packing_capacity_mg_g": num(p["room"], "packed_mg_g"), "HMF_packing_spread_mg_g": num(p["room"], "spread_mg_g"),
        "water_henry_PACMAN_mol_kg_Pa": w.get("henry_mol_kg_Pa") if w.get("converged") else None, "hydrophobicity_minus_log10_KH_over_1_mol_kg_Pa": r["dry"], "hydrophobicity_error": w.get("dry_error") if r["dry"] is not None else None, "water_henry_found_by": w.get("found_by") if r["dry"] is not None else None,
        "water_henry_EQeq_mol_kg_Pa": e.get("henry_mol_kg_Pa") if e.get("converged") else None, "hydrophobicity_EQeq_minus_log10_KH_over_1_mol_kg_Pa": r["dry_eqeq"], "rank_equal_weight_with_EQeq": o.get("rank_eqeq"), "rank_change_with_EQeq": o.get("moves_by"),
        "surface_area_N2_probe_m2_g": num(g, "surface_m2_g"), "pore_volume_N2_probe_cm3_g": num(g, "volume_cm3_g"), "density_g_cm3": num(g, "density_g_cm3"), "largest_cavity_diameter_A": num(g, "largest_cavity_A"), "limiting_pore_diameter_A": num(g, "limiting_A"), "cavity_on_channel_A": num(g, "cavity_on_path_A"),
        "channel_directions": ", ".join(pores.directions(g)) or "none wide enough" if "limiting_A" in g else None, "pore_network": pores.network(g) if "limiting_A" in g else None,
        "HMF_surface_contact_percent": hs.get("contact_percent"), "HMF_surface_contact_best_percent": hs.get("contact_percent_best"), "contact_with_hydrocarbon_percent": hs.get("hydrocarbon_percent_of_contact"), "contact_with_aromatic_rings_percent": hs.get("aromatic_percent_of_contact"), "gap_to_framework_10_50_90_percent_A": [round(q, 2) for q in hs["gap_10_50_90_percent_A"]] if hs.get("gap_10_50_90_percent_A") else None,
        "hydrophobic_pocket": pocket(r["dry"], hs), "electrostatic_potential_at_HMF_mean_V": pot.get("mean"), "electrostatic_potential_at_HMF_sd_V": pot.get("sd"),
        "levulinic_acid_fits_per_100000_placements": 1e5 * l["fits"] / l["attempts"] if l.get("attempts") else None, "HMF_fits_per_100000_placements": 1e5 * h["fits"] / h["attempts"] if h.get("attempts") else None, "levulinic_acid_surface_contact_percent": ls.get("contact_percent"), "HMF_advantage_over_levulinic_acid_fit_ratio": a.get("fit_ratio"), "fit_ratio_error": a.get("fit_ratio_error"),
        "HMF_binding_kJ_mol_UNVALIDATED": low("HMF"), "levulinic_acid_binding_kJ_mol_UNVALIDATED": low("levulinic_acid"), "water_binding_kJ_mol_UNVALIDATED": low("water"), "binding_that_is_more_than_adsorption": "; ".join(f"{n.replace('_', ' ')}: {t}" for n, x in b.items() if x and (t := heavy.touching(x))) or None,
        "stability_pH_2.2": S["A"]["call"], "stability_pH_7": S["B"]["call"], **{f"stability_tested_on_{p}": evidence.LEVEL[S[k]["evidence"]] if S[k]["evidence"] != "none" else None for k, p in (("A", "pH_2.2"), ("B", "pH_7"))}, "stability_evidence": evidence.told(S), "stability_doi": list(dict.fromkeys(S[k]["doi"] for k in judge.CASE if S[k]["doi"])) or None, "own_paper_mentions": mentions(s, [i, *r["others"]]),
        "surface_charge_class_at_pH_7": charge, "surface_charge_basis": basis, "whole_crystal_confirmed_by": s.confirmed.get(i), "warnings": "; ".join(s.warned.get(i, {}).values()) or None, "warning_kinds": " ".join(s.warned.get(i, {})) or None, "flexibility_evidence": f"flexibility_override, {f['doi']}: {f['evidence']}" if v["flexibility_override"] and f else None}
    return row | dict(notes_and_missing_values=explain(s, r, b))


def mentions(s, ids) -> str | None:
    """What the abstracts of a framework's own papers mention about water, acid, pH and changes of shape, which a rigid calculation misses: a pattern search that nobody has read, and no evidence."""
    D = dict.fromkeys(r["doi"] for i in ids for r in s.of[i] if r["doi"]); return "; ".join(f"{d}: {s.mentions[d]}" for d in D if d in s.mentions) or None


def pocket(dry, surface) -> str | None:
    """Water's calculated affinity beside what HMF touches. The first is a calculated number; the second describes the wall."""
    if dry is None or surface.get("hydrocarbon_percent_of_contact") is None: return None
    return f"{surface['hydrocarbon_percent_of_contact']:.0f}% of what HMF touches is hydrocarbon; water's Henry coefficient is 1e-{dry:.1f} mol/kg/Pa ({'below' if dry > 5 else 'above'} 1e-5)"


def warn_all(s) -> None:
    """Warnings and the likely surface charge of every framework in the ranking."""
    s.warned, s.surface, s.confirmed = {}, {}, {}
    for r in [*s.ranking, *s.unranked]:
        i = r["id"]; c = s.st.get("clean", s.sha_of[i]) | s.fact(i); k = r["props"]["contacts"] or {}; am = k.get("amines") or {}
        s.confirmed[i] = s.second(i); made = s.made(i)[0]; s.warned[i] = warn.warnings(c, r["props"], s.part(i), s.sibling(i), made, s.confirmed[i] if made != "hypothetical" else "computer model", s.wet(i), s.shut(i)); s.surface[i] = warn.surface_charge(c, k.get("acid_groups"), am)


def export(s, i, folder) -> None:
    """Everything known about one structure in files of its own: the cleaned CIF in the file's cell, the copy used for calculations, and a record of
    where it came from, what was changed and what every stage found."""
    d = Path(folder) / i; c = s.st.get("clean", s.sha_of[i]); have = {k: s.st.keys(k).get(i) if k not in s.stage_keys else s.stage_keys[k].get(i) for k in s.key}
    if "cid" in c: calc = s.st.cif(i); text(d / f"{i}_calculation.cif", calc); text(d / f"{i}_cleaned.cif", (s.st.get("structure", i) or {}).get("as_in_file") or calc)
    results = {k: x for k in (*s.key, *("_".join(t) for t in heavy.tasks())) if k != "clean" and (x := s.st.get(k, i))}
    prov.write_json(d / f"{i}.json", dict(id=i, source_files=[{k: r[k] for k in ("path", "dataset", "part", "name", "size", "sha", "ref", "doi", "made", "evidence", "label")} for r in sorted(s.of[i], key=s.order_of)], cleaning=c, facts_used_by_the_checks=s.fact(i), verdict=s.verdicts[i], stability=s.stability(i) if "cid" in c else None, results=results, result_keys={k: v for k, v in have.items() if v and k != "clean"} | dict(clean=s.key["clean"])))


# ---- everything
WATER = {"room": "HMF_packing_capacity_mg_g", "pi": "aromatic_faces_mmol_g", "hbond": "donors_and_acceptors_mmol_g", "dry": "hydrophobicity_log10"}          # what the order rests on


def write(s, rows, out, where) -> dict:
    """All tables of one run, for the whole set and for each collection, and the report. Returns the counts."""
    from . import report
    out.mkdir(parents=True, exist_ok=True); V = s.verdicts; s.mentions = papers.pointers({r["doi"] for i, v in V.items() if v["status"] == judge.PASS for r in s.of[i] if r["doi"]}); warn_all(s); s.steady = {}; [s.steady.setdefault(i, f"in the first {n} whatever is chosen") for n in order.LEVELS for i in order.robust(s.ranking, n)]; ranked = [listed(s, r) for r in [*s.ranking, *s.unranked]]; table(out / "ranking.csv", ranked)
    base = {i: source(s, i) for i in V}; failed, review, opened, unknown = [], [], [], []; stands = {r["core"]: r["id"] for r in [*s.ranking, *s.unranked]}
    for i, v in V.items():
        a, b = v["cases"]["A"], v["cases"]["B"]; at = lambda st: [judge.CASE[k] for k in judge.CASE if v["cases"][k]["status"] == st]
        for st, L in ((judge.FAIL, failed), (judge.REVIEW, review), (judge.OPEN, opened)):
            if hit := [(k, x) for k, x in v["cases"].items() if x["status"] == st]:
                k, x = hit[0]; row = base[i] | dict(overall_status=v["status"], operating_condition=" and ".join(at(st)), check=x["check"], check_name=judge.CHECKS[x["check"]], reason=x["reason"])
                if v["status"] != judge.PASS: row["another_crystal_of_this_framework_passes"] = stands.get(s.core(i))
                L.append(row | (dict(evidence=(s.stability(i)[k]["doi"] or "class rule") if x["check"] == "G" else f"cleaned structure {i}, stage records in store.sqlite") if st == judge.FAIL else dict(needed=NEEDED.get(x["check"], "a correct file")) if st == judge.REVIEW else dict(stage=judge.CHECKS[x["check"]])))
        if i in s.opening and any((x := step(v, k, "G")) and x[2] == "stability = unknown" for k in judge.CASE):
            S = s.stability(i); unknown.append(base[i] | states(v) | dict(unknown_at=" and ".join(judge.CASE[k] for k in judge.CASE if S[k]["call"] == "unknown"), metal_linker_class=S["A"]["metal_linker_class"], note=S["A"]["note"]))
    table(out / "failed.csv", failed); table(out / "review.csv", review); table(out / "not_assessed.csv", opened); table(out / "unknown_stability.csv", unknown); table(out / "stability_findings.csv", evidence.findings((i, s.core(i) or i, s.stability(i)) for i in s.fits))
    where_ranked = {r["mof_id"]: r["rank"] for r in ranked}; through = {j: r["id"] for r in [*s.ranking, *s.unranked] for j in r["others"]}
    table(out / "structures.csv", [base[i] | dict(structural_fingerprint=fingerprint(s, i), framework_id=framework_id(s, i)) | states(v) | dict(first_open_or_failing_check=v["check"], reason=v["reason"], rank=where_ranked.get(i), ranked_through=through.get(i), all_source_files=" | ".join(f"{r['dataset']}: {r['path']}" for r in sorted(s.of[i], key=s.order_of))) for i, v in V.items()])
    summary = []; by = defaultdict(set); n = Counter(); bad = Counter()
    for r in rows: i = s.rep[r["sha"]]; by[r["dataset"]].add(i); n[r["dataset"]] += 1; bad[r["dataset"]] += "unreadable" in s.facts[r["sha"]]
    for d in s.registry:
        k = d["id"]; ids = by[k]; q = counts(s, ids); in_all = {j for x, y in by.items() if x != k for j in y}; made = Counter(s.made(i)[0] for i in ids); files = Counter(V[s.rep[r["sha"]]]["status"] for r in rows if r["dataset"] == k)
        summary.append(dict(dataset=k, name=d["display_name"], directory=d["directory"], database_version=d["database_version"], licence=d["licence"], provenance=d["provenance"], provenance_evidence=d["evidence"], cifs_found=d["cifs"], cifs_in_this_run=n[k], cifs_unreadable=bad[k], unique_structures=len(ids), also_in_another_dataset=len(ids & in_all)) | {f"structures_{x.lower().replace(' ', '_')}": q["overall"][x] for x in STATUS} | {f"files_{x.lower().replace(' ', '_')}": files[x] for x in STATUS}
                       | {f"pH_{w}_{x.lower().replace(' ', '_')}": q[c][x] for c, w in (("A", "2.2"), ("B", "7")) for x in STATUS} | dict(made=made["made"], hypothetical=made["hypothetical"], synthesis_unknown=made["unknown"], ranked=sum(j in where_ranked for j in ids)))
        if n[k]: collection(s, out / "datasets" / k, k, ids, summary[-1], ranked, failed, review, opened)
    if where == "full": table(out / "validation/water_on_the_metals.csv", [dict(rank=a["rank"], rank_if_dried=b["rank"], name=" or ".join(a["names"]) or None, mof_id=a["id"], file=s.place(s.of[a["id"]][0]), dried_mof_id=b["id"], dried_file=s.place(s.of[b["id"]][0])) | {f"{k}{x}": r[v] for v, k in WATER.items() for x, r in (("", a), ("_dried", b))} for a, b in sorted(s.dried, key=lambda p: p[1]["rank"])], ["rank", "rank_if_dried"] if not s.dried else None)
    table(out / "dataset_summary.csv", summary); heavy.listing(s, out); s.stage_keys = {k: s.st.keys(k) for k in s.key}
    for r in s.ranking[:cfg()["export_first"]]: export(s, r["id"], out / "structures")
    c = dict(where=where, files=len(rows), distinct_contents=len({r["sha"] for r in rows}), structures=len(V), in_more_than_one_dataset=sum(len({r["dataset"] for r in s.of[i]}) > 1 for i in V), duplicate_files=len(rows) - len(V), status=counts(s), gates={k: gates(s, k) for k in judge.CASE}, unknown_stability=len(unknown), made=Counter(s.made(i)[0] for i in V),
             frameworks_ranked=len(s.ranking), frameworks_passing_without_rank=len(s.unranked), datasets=summary)
    prov.write_json(out / "summary.json", c); text(out / "REPORT.md", report.main(s, out, c, ranked)); say(f"{where}: {c['structures']:,} structures, " + ", ".join(f"{v:,} {k}" for k, v in c["status"]["overall"].items()) + f"; {len(s.ranking):,} frameworks ranked. {out}"); return c


def collection(s, out, name, ids, line, ranked, failed, review, opened) -> None:
    """The same tables for one collection, with the ranks of the whole set beside those within it."""
    mine = lambda L: [r for r in L if r["mof_id"] in ids]; inside = {r["id"]: [r["id"], *r["others"]] for r in [*s.ranking, *s.unranked]}; R = [r for r in ranked if ids & set(inside[r["mof_id"]])]
    table(out / "ranking.csv", [dict(rank_in_this_dataset=k, structure_in_this_dataset=next(j for j in inside[r["mof_id"]] if j in ids)) | r for k, r in enumerate(R, 1)]); table(out / "failed.csv", mine(failed)); table(out / "review.csv", mine(review)); table(out / "not_assessed.csv", mine(opened))
    q = {k: line[f"structures_{k.lower().replace(' ', '_')}"] for k in STATUS}
    text(out / "summary.md", "\n".join([f"# {line['name']}", "", f"Folder `{line['directory']}`, version {line['database_version']}, licence: {line['licence']}. Provenance {line['provenance']}: {line['provenance_evidence']}", "",
         f"{line['cifs_in_this_run']:,} CIFs, {line['cifs_unreadable']:,} unreadable, {line['unique_structures']:,} distinct structures, of which {line['also_in_another_dataset']:,} are also in another collection.", "", "| | structures | pH 2.2 | pH 7 |", "|---|---:|---:|---:|",
         *(f"| {k} | {q[k]:,} | {line['pH_2.2_' + k.lower().replace(' ', '_')]:,} | {line['pH_7_' + k.lower().replace(' ', '_')]:,} |" for k in STATUS), "", f"Made: {line['made']:,}. Hypothetical: {line['hypothetical']:,}. Not established: {line['synthesis_unknown']:,}.", "",
         f"{len(R):,} ranked frameworks have a structure in this collection. The first ten, by their rank in the whole set:", "", "| rank | name or source identifier | metals | tier |", "|---:|---|---|---:|", *(f"| {r['rank']} | {r['name'] or r['source_identifier']} | {r['metals']} | {r['tier_unweighted']} |" for r in R[:10]), ""]))
