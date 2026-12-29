"""Stage 10: the report and its tables, in report/.

Every number is read from a record whose inputs still match, or from the tables copied by hand from the papers
(config/). A sentence that states a finding goes through so(), with the condition that makes it true. If the records
stop supporting it, the stage stops instead of printing it.
"""
from __future__ import annotations
import csv, json
from . import db, gates, identity, prov, rank, tested
from .sources import resolve

A, B = "A_as_received", "B_neutralised"
OUT = prov.ROOT / "report"
RECORDS = ("target", "sanity", "geometry", "geometry_reexecution", "mofchecker", "stability", "identity", "channels", "channels_sensitivity", "packing", "henry", "charges", "zifs", "guests", "hydration", "torsions", "node",
           "validation", "validation_zif8", "filled_pores", "ml_isotherms", "ml_dft", "literature", "sources", "competition", "dft", "benchmark")
CONFIG = ("benchmark", "findings", "literature", "notes", "operating", "sources", "stages", "thresholds", "uma", "flexible")
SCREEN = ("results/screen/all/summary.json", "results/screen/all/ranking.csv")          # the screen of all supplied files has its own report; this one quotes its counts
FILES = [*(f"results/{n}.json" for n in RECORDS), *SCREEN, *(f"config/{n}.yaml" for n in CONFIG), *(f"src/hmfscreen/{m}.py" for m in ("report", "report_text", "rank", "gates", "tested", "identity", "sources", "stability", "literature", "all"))]
GATE = {"database": "In the database", "s1_sanity": "Structure is complete and its charge balances", "s2_geometry": "HMF can enter the pores", "s1b_mofchecker": "No impossible bonds or overlapping atoms", "s3_stability": "No published breakdown at this pH"}
EVIDENCE = {"this_framework": "tested itself", "same_series": "tested on a sister framework", "metal_linker_class": "judged by its class", "none": "no evidence found"}
ACCESS = {"full_text": "full text", "supporting_information": "supporting information only", "abstract": "abstract only", "search_summary": "search summary only", "quoted": "quoted in another paper"}
SOLUTE = {"levulinic_acid": "levulinic acid", "formic_acid": "formic acid"}


def so(true, text) -> str:
    """The text, if the records support it."""
    if not true: raise ValueError(f"the records no longer support: {text}")
    return text


def link(doi) -> str: return f"[{doi}](https://doi.org/{doi})" if doi else ""


def md(head, rows) -> str:
    """A Markdown table. None is printed as None, so that a missing value is seen."""
    cell = lambda x: "`None`" if x is None else str(x).replace("|", "/").replace("\n", " ")
    return "\n".join(["| " + " | ".join(head) + " |", "|" + " --- |" * len(head), *("| " + " | ".join(map(cell, r)) + " |" for r in rows)])


def save(name, rows) -> dict:
    """A CSV of dictionaries. Lists are joined with semicolons and None is written as None."""
    rows = list(rows); head = list(dict.fromkeys(k for r in rows for k in r)); p = OUT / f"{name}.csv"; p.parent.mkdir(exist_ok=True)
    cell = lambda x: "None" if x is None else "; ".join(map(str, x)) if isinstance(x, (list, tuple)) else "; ".join(f"{k}: {v}" for k, v in x.items()) if isinstance(x, dict) else f"{x:.6g}" if isinstance(x, float) else x
    with open(p, "w", newline="", encoding="utf-8") as f: w = csv.writer(f); w.writerow(head); w.writerows([cell(r.get(k)) for k in head] for r in rows)
    return dict(rows=len(rows), sha256=prov.sha256(p))


def span(r) -> str:
    """Uptake at the feed's HMF concentration, mg/g."""
    lo, hi = round(r["low_mg_g"]), round(r["high_mg_g"]); return f"{lo}" if lo == hi else f"{lo} to {hi}"


def evidence(s) -> str:
    """How a stability call is supported, in words."""
    pH = s.get("pH_tested"); at = f", pH {pH[0]} to {pH[1]}" if isinstance(pH, list) else f", pH {pH}" if isinstance(pH, (int, float)) else f", {pH}" if pH else ""; return f"{s['call']}: {EVIDENCE[s['evidence']]}{at}"


# ---------------------------------------------------------------- tables for the CSV files

def no_room(cid) -> str:
    """Packing found no place in five fillings. The contact search throws one HMF at a time and sometimes finds a rare one."""
    r = prov.load("results/channels.json")["frameworks"][cid]; c, o = r["confinement"], r["overlap_allowed"]; n, m = c["placements_that_fit"], o.get("placements_that_fit")
    return "passes every gate, but no HMF could be packed into it" + (f"; one HMF at a time fitted {n} time{'s' if n > 1 else ''} in {c['tries']:,} random tries" if n else "") + ("" if m is None else f"; with overlaps of up to 0.4 A allowed, {m:,} of {o['tries']:,} tries fit" if m else "; none fits with overlaps of up to 0.4 A allowed either")


def shortlist(scenario, R, notes) -> list:
    """Every framework that passes all gates and every measured one, with what the order rests on. A measured framework that fails a gate says so in its list column."""
    out, G = [], identity.groups()
    for r in R["tested"]:
        s = r["stability"]; out.append(dict(framework=r["name"], database_id=r["coreid"], list=s["call"] if r["decision"] == "ranked" else r["decision"], rank=r["rank"], basis="measured uptake" if r["decision"] == "ranked" else r["why"], uptake_low_mg_g=r["low_mg_g"], uptake_high_mg_g=r["high_mg_g"],
            stability=s["call"], stability_evidence=s["evidence"], stability_pH=s["pH_tested"], stability_doi=s["doi"], still_unknown=r["missing"], doi=r["doi"], access=r["access"], copies=[c for c in G[r["coreid"]] if c != r["coreid"]] if r["coreid"] else None))
    for c in tested.LISTS:
        for r in rank.untested(R[c]):
            n = notes.get(r["coreid"], {}); out.append(dict(framework=n.get("name"), database_id=r["coreid"], list=c, tier=r["tier"], share_of_draws_in_tier_1=r["tier1_share"], basis="structure only; no uptake is predicted", uptake_low_mg_g=None, uptake_high_mg_g=None, stability=r["stability"], stability_evidence=r["stability_evidence"], stability_pH=r["stability_pH"],
                stability_doi=r["stability_doi"], still_unknown=["everything about HMF"], doi=r["doi"], metals=r["metals"], topology=r["topology"], linker=r["linker"], pore_opening_A=r["pld_A"], largest_cavity_A=r["lcd_A"], admission=r["admission"], packed_HMF_mg_g=r["room"], pore_volume_as_HMF_mg_g=r["filled_mg_g"], stackable_faces_mmol_g=r["pi"],
                hydrogen_bond_sites_mmol_g=r["hbond"], stackable_faces_if_overlap_mmol_g=r["pi_overlap"], hydrogen_bond_sites_if_overlap_mmol_g=r["hbond_overlap"], hydrophobicity=r["dry"], hydrophobicity_error=r["dry_error"], hydrophobicity_other_charges=r["dry_eqeq"], hydrophobicity_softer_hydrogen=r["dry_soft"], hydrophobicity_missing_because=r["water_note"], amines=r["amine"], flags=r["flags"], caution=n.get("caution"), copies=r["copies"], title=r["title"]))
    out += [dict(framework=None, database_id=r["coreid"], list="no room for HMF in the rigid crystal", basis=no_room(r["coreid"]), stability=r["stability"], stability_evidence=r["stability_evidence"], doi=r["doi"], metals=r["metals"], topology=r["topology"], pore_opening_A=r["pld_A"], flags=r["flags"], copies=r["copies"], title=r["title"]) for r in R["no_room"]]
    return out


def exclusions(scenario) -> list:
    v, t, G = gates.verdicts(scenario), db.table(), identity.groups()
    return [dict(database_id=i, gate=x["failed"], gate_asks=GATE[x["failed"]], reason=x["reason"], reason_rests_on=x["kind"], evidence_doi=x["doi"], metals=t.loc[i, "metals"], topology=t.loc[i, "topology"], pore_opening_A=float(t.loc[i, "pld"]), copies=[c for c in G[i] if c != i], structure_doi=t.loc[i, "DOI"]) for i, x in v.items() if x["failed"]]


def verdict(r) -> str | None:
    """What the gates said about a benchmark framework. Where only its parent is in the database, that is said."""
    return None if r is None else r["verdict"] if r["same_material"] or r["coreid"] is None else f"not in the database; its parent framework is {r['verdict']}"


def tables(D, R) -> dict:
    lit, notes = prov.cfg("literature"), prov.cfg("notes")["frameworks"]; up = D["literature"]["uptake_at_feed"]; F = {}
    for s, k in ((A, "A"), (B, "B")): F[f"shortlist_{k}"] = save(f"shortlist_{k}", shortlist(s, R[s], notes)); F[f"exclusions_{k}"] = save(f"exclusions_{k}", exclusions(s))
    F["attrition"] = save("attrition", [dict(scenario=s, **x) for s in (A, B) for x in gates.attrition(s)])
    bench = []
    for b in map(resolve, [*prov.cfg("benchmark")["frameworks"], *prov.cfg("benchmark")["references_not_mofs"]]):
        u, rows = up.get(b["name"], {}), {r["scenario"]: r for r in D["benchmark"]["rows"] if r["name"] == b["name"]}
        bench.append(dict(name=b["name"], is_a_mof=b["name"] in up, database_id=b.get("coreid"), role=b.get("role"), set=b.get("set"), conditions=b.get("conditions"), fitted=b.get("fitted"), measured=b.get("measured"), mixture_points=b.get("mixture_points"), uptake_at_feed_low_mg_g=u.get("low"), uptake_at_feed_high_mg_g=u.get("high"),
            routes=[f"{r['route']}: {r['mg_g']:.0f}" for r in u.get("routes", [])], **{f"verdict_{k}": verdict(rows.get(s)) for s, k in ((A, "acidic"), (B, "neutral"))}, note=b.get("note") or b.get("caveat"), doi=b.get("doi"), access=b.get("access"), where=b.get("where")))
    F["benchmark"] = save("benchmark", bench); F["selectivity"] = save("selectivity", D["literature"]["selectivity"])
    for k in ("kinetics", "regeneration"): F[k] = save(k, [{**{x: r.get(x) for x in ("adsorbent", "class", "guest", "solvent", "value", "capacity_mg_g", "cycles", "recovered_percent", "conditions", "note", "doi", "access", "where")}} for r in map(resolve, lit[k])])
    t, geo = db.table(), D["geometry"]["frameworks"]; fail = {s: gates.verdicts(s) for s in (A, B)}
    F["pore_size_band"] = save("pore_size_band", [dict(database_id=i, pore_opening_A=g["pld"], metals=t.loc[i, "metals"], topology=t.loc[i, "topology"], passes_acidic=fail[A][i]["failed"] is None, passes_neutral=fail[B][i]["failed"] is None, doi=t.loc[i, "DOI"]) for i, g in geo.items() if g["verdict"] == "band"])
    F["corrections"] = save("corrections", prov.cfg("findings")["corrections"])
    return F


def main(args):
    from . import report_text
    h = prov.hashes(FILES); D = {n: prov.load(f"results/{n}.json") for n in RECORDS}; R = {s: rank.ranked(s) for s in (A, B)}; OUT.mkdir(exist_ok=True)
    F = tables(D, R); checks = report_text.verification(D); F["verification"] = save("verification", checks); text = report_text.write(D, R, checks); (OUT / "REPORT.md").write_text(text, encoding="utf-8")
    prov.write_record(prov.ROOT / "results/report.json", stage="s10_report", command="bin/run.py report", tool="hmfscreen.report", tool_version=prov.sha256(__file__)[:12], inputs=h, output=dict(files={**F, "REPORT.md": dict(words=len(text.split()), sha256=prov.sha256(OUT / "REPORT.md"))}))
    print(json.dumps({k: v.get("rows", v.get("words")) for k, v in {**F, "REPORT.md": dict(words=len(text.split()))}.items()}))
