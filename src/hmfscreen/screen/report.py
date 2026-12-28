"""The main report of a screen run, in Markdown. It repeats numbers from the tables and explains them; it computes nothing new except the comparison with measured selectivity."""
from __future__ import annotations
import json, math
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
    core = s.refs.get(name); mine = [i for i in s.of if core and evidence.core(s.fact(i)) == core]
    if not mine: return dict(name=name, found=0)
    r = next((r for r in [*s.ranking, *s.unranked] if r["core"] == core), None); i = r["id"] if r else min(mine, key=lambda i: ((judge.PASS, judge.REVIEW, judge.OPEN, judge.FAIL).index(s.verdicts[i]["status"]), s.order_of(s.of[i][0])))
    return dict(name=name, found=len(mine), id=i, row=r, verdict=s.verdicts[i], source=sorted(s.of[i], key=s.order_of)[0])


def absent(s) -> str:
    """Why a named framework has no row, in a pilot and in a full run."""
    n = sum(map(len, s.of.values())); return f"not among the {n} files drawn for this pilot" if n < len(s.files) else "no open crystal structure of it was identified among the supplied files; none was put in its place"


def selectivity(s) -> list:
    """Measured selectivity for HMF over levulinic acid beside the calculated comparison of shapes. The two are different quantities."""
    P = {(p["adsorbent"], p["other"]): p for p in literature.pairs()}; out = []
    for n in FOUR:
        p = P.get((n, "levulinic_acid")); w = where(s, n); a = (w.get("row") or {}).get("props", {}).get("acid", {}) if w["found"] else {}
        b = heavy.found(s, w["id"]) if w["found"] else {}; e = [b.get(g, {}).get("energy_kJ_mol") for g in ("HMF", "levulinic_acid")]
        out.append(dict(name=n, measured=p["alpha"] if p else None, doi=p and p["doi"], how=p and p["how"], T=p and p["T"], time=p and p["time"], pH=p and p["pH"], together=p and p["together"], note=p and p["note"], ratio=a.get("fit_ratio"), ratio_error=a.get("fit_ratio_error"), energy_difference=e[0] - e[1] if None not in e else None,
                        structure=f"{w['source']['dataset']}: {w['source']['path']}" if w["found"] else None, status=w["verdict"]["status"] if w["found"] else None, why=None if w["found"] else absent(s)))
    return out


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
    if m and m["low_mg_g"] is not None: L.append(f"- **Measured HMF uptake:** {m['low_mg_g']:.0f} to {m['high_mg_g']:.0f} mg/g at the feed's HMF concentration, {link(m['doi'])}. {m['not_ranked_because'] or m['warning']}")
    L += [f"- **Calculated:** opening {num(x['limiting_pore_diameter_A'])} A, largest cavity {num(x['largest_cavity_diameter_A'])} A, channels along {x['channel_directions']}; geometric packing {num(x['HMF_packing_capacity_mg_g'], 0)} mg/g; {num(x['aromatic_faces_mmol_g'])} mmol/g aromatic faces, {num(x['HBD_mmol_g'])} hydrogen-bond donors, {num(x['HBA_mmol_g'])} acceptors within reach; hydrophobicity {num(r['dry'])} with PACMAN's and {num(r['dry_eqeq'])} with EQeq's charges.",
          f"- **Stability in water:** {x['stability_evidence']}" + (f" Main source: {', '.join(map(link, x['stability_doi']))}." if x["stability_doi"] else ""),
          f"- **HMF against levulinic acid:** fit ratio {num(x['HMF_advantage_over_levulinic_acid_fit_ratio'])} (shape only)" + (f"; {heavy.LABEL}: HMF {e['HMF']:.0f}, levulinic acid {e['levulinic_acid']:.0f}, water {e['water']:.0f} kJ/mol" + (f". More than adsorption: {x['binding_that_is_more_than_adsorption']}" if x["binding_that_is_more_than_adsorption"] else "") if None not in e.values() else "; binding not estimated yet") + ".",
          f"- **Warnings:** {x['warnings'] or 'none raised'}.", f"- **How steady is its place?** In the first ten in {num(w.get('percent_in_top_10'), 1)}% of 5,000 random weightings (ranks {w.get('best_rank')} to {w.get('worst_rank')}); " + (f"with EQeq's charges it moves by {o['moves_by']:+d} places." if o else "no second charge method for it.")]
    return L + [""]


def shortlist(L, row, key) -> list:
    """A table of the first ten by one of the ranks."""
    return md(["rank", "framework", "metals", "opening (A)", "room (mg/g)", "stability in water, pH 2.2 / pH 7", "warnings"], [[r[key], f"{called(row[r['id']])}", row[r["id"]]["metals"], num(row[r["id"]]["limiting_pore_diameter_A"]), num(r["room"], 0), f"{row[r['id']]['stability_pH_2.2']} / {row[r['id']]['stability_pH_7']}", (row[r["id"]]["warning_kinds"] or "none").replace(" ", ", ").replace("_", " ")] for r in sorted((r for r in L if r.get(key)), key=lambda r: r[key])[:10]])


def feed_table(s) -> list:
    """The two feeds, and the molecules as they were verified."""
    a, b = feed.case("A"), feed.case("B"); f = lambda x: f"{100 * x:.1f}%"
    return ["## Feed and molecules", "", *md(["", "pH 2.2, as received", "pH 7, neutralised"], [["pH", a["pH"], b["pH"]], ["levulinic acid present as levulinate", f(a["fraction_ionised"]["levulinic_acid"]), f(b["fraction_ionised"]["levulinic_acid"])], ["formic acid present as formate", f(a["fraction_ionised"]["formic_acid"]), f(b["fraction_ionised"]["formic_acid"])], ["strong base needed (mol/L)", "none", f"{b['strong_base_needed_mol_per_L']:.2f}"]]),
            f"Both contain {a['concentrations_g_per_L']['HMF']:g} g/L HMF, {a['concentrations_g_per_L']['levulinic_acid']:g} g/L levulinic acid, {a['concentrations_g_per_L']['formic_acid']:g} g/L formic acid and {a['concentrations_g_per_L']['glucose']:g} g/L glucose at {a['temperature_K']} K ({link(a['feed_source_doi'])}). The settings of each case are in `operating_pH_2.2.yaml` and `operating_pH_7.yaml`.", "",
            *md(["molecule", "PubChem", "InChIKey", "PubChem, 3D record and SMILES agree"], [[n.replace("_", " "), v["pubchem_cid"], v.get("inchikey_rdkit_from_3d_record", "none"), "yes" if v["verified"] else "NO: " + str(v.get("reason") or v.get("shapes_that_are_another_molecule"))] for n, v in s.molecules.items()])] if s.molecules else []


def main(s, out, c, ranked) -> str:
    q, T = c["status"], limit("pore_review_margin")["value_A"]; made = c["made"]; R = s.ranking; row = {r["mof_id"]: r for r in ranked}; Z = {k: v for k, v in c["gates"].items()}; name = lambda r: called(row[r["id"]])
    L = [f"# Screening of supplied MOF structures for recovering HMF from water{' (pilot)' if c['where'] != 'full' else ''}", "", "The order below is a **recommended experimental testing order**. It is not a prediction of which framework adsorbs best: no calculation here has reproduced a measured isotherm of HMF.", "", "## Summary", "",
         *md(["", "count"], [["CIF files", f"{c['files']:,}"], ["distinct file contents", f"{c['distinct_contents']:,}"], ["distinct structures", f"{c['structures']:,}"], ["files that repeat a structure", f"{c['duplicate_files']:,}"], ["structures found in more than one collection", f"{c['in_more_than_one_dataset']:,}"], *([k, f"{v:,}"] for k, v in q["overall"].items()),
             ["reached the stability check, stability unknown", f"{c['unknown_stability']:,}"], ["made (a paper or database entry reports the crystal)", f"{made.get('made', 0):,}"], ["hypothetical", f"{made.get('hypothetical', 0):,}"], ["not established whether made", f"{made.get('unknown', 0):,}"], ["passing frameworks in the ranking (several structures of one framework count once)", f"{c['frameworks_ranked']:,}"], ["passing frameworks without a rank, because a calculation is missing", f"{c['frameworks_passing_without_rank']:,}"]]),
         "The overall status is the better of the two operating cases; where they differ, `status_differs_because` in the tables says how.", "", *md(["", "pH 2.2 (as received)", "pH 7 (neutralised)"], [[k, f"{q['A'][k]:,}", f"{q['B'][k]:,}"] for k in judge.CASE and q["overall"]]),
         "### Collections", "", *md(["collection", "CIFs", "distinct structures", "also elsewhere", *("PASS", "FAIL", "REVIEW", "COULD NOT ASSESS"), "ranked", "provenance"], [[d["name"] + (f", {d['database_version']}" if sum(x["name"] == d["name"] for x in c["datasets"]) > 1 else ""), f"{d['cifs_in_this_run']:,}", f"{d['unique_structures']:,}", f"{d['also_in_another_dataset']:,}", f"{d['structures_pass']:,}", f"{d['structures_fail']:,}", f"{d['structures_review']:,}", f"{d['structures_could_not_assess']:,}", f"{d['ranked']:,}", d["provenance"]] for d in c["datasets"] if d["cifs_in_this_run"]]),
         "## What each check did", "", "The checks run from the cheapest to the dearest, and a structure leaves at its first definitive failure. Only these checks can reject.", ""]
    for k, ph in judge.CASE.items(): L += [f"**{ph}**", "", *md(["check", "entering", "pass", "fail", "review", "not assessed", "skipped"], [[f"{g['check']} {g['name']}", *(f"{g[x]:,}" for x in ("entering", "passing", "failing", "review", "not_assessed", "skipped"))] for g in Z[k]])]
    L += [f"- **D** compares Zeo++'s limiting diameter with HMF's narrowest width, {pores.width():.2f} A. Up to {T:g} A below goes to review. That margin is a judgement call, not a physical constant.", f"- **F** makes {limit('placement')['first']:,} and if needed {limit('placement')['most']:,} random placements of each HMF conformer. Running out is a failure within that budget, not a proof.", "- **G** fails a framework only on published breakdown in water at the feed's pH. Unknown stability is not a failure and not a confirmation; see `unknown_stability.csv`.",
          "- Published evidence that a framework opens for molecules of this size turns a failure of the rigid crystal at D, E or F into a pass, marked `flexibility_override`.", "", "## The first ten to test", "", "By the overall order, which takes a framework that passes at either pH:", "", *shortlist(R, row, "rank"), "Only frameworks that pass at pH 2.2, where the feed is acidic as it comes. This is the list to use if the stream is not neutralised:", "", *shortlist(R, row, "rank_A"), "The first ten of the overall order in detail:", ""]
    for r in R[:10]: L += candidate(s, r, row[r["id"]])
    if not R: L += ["No framework passed.", ""]
    L += ["### How the order is made", "", f"Frameworks with a measured HMF uptake come first, by that uptake ({sum(r['ranked_by'].startswith('measured') for r in R)} here). The others follow by unweighted tiers over packed room, aromatic faces, hydrogen-bonding sites and hydrophobicity: tier 1 holds those that no other framework matches or beats on all four. Inside a tier the equal-weight score settles the listing. Frameworks that HMF fits into only if atoms overlap by up to 0.4 A ({sum(r['ranked_by'].startswith('last') for r in R)} here) come last, because their rigid crystal has no room for it. Hydrophobicity's benefit is contested, so a ranking without it stands beside the score.", ""]
    L += ["## Comparison with experiment", "", "Measured: how much more HMF than levulinic acid a powder takes up from a mixture, per unit of starting concentration. Calculated: how much more often a random placement of HMF fits than one of levulinic acid. The second knows only shape. Agreement would not prove it right, and nothing was adjusted to improve it.", ""]
    X = selectivity(s); L += md(["framework", "measured selectivity", "source", "conditions", "calculated fit ratio", "binding, HMF minus levulinic acid (kJ/mol)", "structure used", "result"], [[x["name"], num(x["measured"], 3), link(x["doi"]), f"{x['T']}, {x['time']}, pH {x['pH'] or 'not stated'}; with {', '.join(x['together'] or []).replace('_', ' ')}" if x["doi"] else "none", f"{x['ratio']:.2f} ± {x['ratio_error']:.2f}" if x["ratio"] else "none", num(x["energy_difference"], 1), x["structure"] or "none", agreement(x)] for x in X])
    L += ["The mixtures were 20 g/L HMF with 5 g/L of each other solute at 30 C for 2 h. The screening feed has 5 g/L HMF beside 20 g/L levulinic acid at 25 C, so none of these values is directly comparable with it. The selectivities were worked out from printed uptakes and starting concentrations (supporting information only), except where the paper prints them.", "", "### Where four known frameworks land", ""]
    W = [where(s, n) for n in LANDING]; L += md(["framework", "structures", "status", "pH 2.2", "pH 7", "rank", "tier", "why, and warnings"], [[w["name"], w["found"], *((w["verdict"]["status"], w["verdict"]["cases"]["A"]["status"], w["verdict"]["cases"]["B"]["status"], w["row"]["rank"] if w["row"] else "none", w["row"]["tier"] if w["row"] else "none", "; ".join(x for x in (w["verdict"]["reason"], *(s.warned.get(w["id"], {}).values())) if x)[:600] or "no warning") if w["found"] else ("none",) * 5 + (absent(s),))] for w in W])
    top = {n: order.robust(R, n) for n in (10, 25, 50, 100)}; both = [r for r in R if r["top_in_both"]]; n2 = [r for r in R if r["other_charges"]]; mv = sorted(abs(r["other_charges"]["moves_by"]) for r in n2)
    L += ["## How firm is the order?", "", f"- **Weights.** Of the first ten by the equal-weight score, the share of 5,000 random weightings that keep each in the first ten: " + (", ".join(f"{name(r)} {r['weights']['percent_in_top_10']:.0f}%" for r in sorted((r for r in R if r["weights"]), key=lambda r: r["equal_weight_rank"] or 1e9)[:10]) or "none") + ".",
          f"- **Without hydrophobicity.** In the first ten of the score both with and without it: " + (", ".join(map(name, both)) or "none") + ".", f"- **Other charges.** EQeq's charges give a second hydrophobicity for {len(n2):,} frameworks. The place in the equal-weight ranking moves by {mv[len(mv) // 2]:,} at the median and {mv[-1]:,} at most. Every value is in `ranking.csv`." if n2 else "- **Other charges.** No framework has a second value.",
          "- **Frameworks that stay near the top whatever is chosen** (tiers, equal weights, without hydrophobicity, EQeq's charges, random weights): " + "; ".join(f"{len(v)} stay in the first {n}" + (f" ({', '.join(called(row[i]) for i in v)})" if v and n <= 25 else "") for n, v in top.items()) + ". The column `stays_near_the_top` in `ranking.csv` marks them.", ""]
    L += feed_table(s); v = s.out / "validation"; L += ["## Do the databases reproduce?", ""]
    L += [(v / "core2024.md").read_text().partition("\n")[2].strip() if (v / "core2024.md").exists() else "The comparison with CoRE MOF 2024 has not been run.", ""]
    L += [(v / "second_database.md").read_text().partition("\n")[2].strip() if (v / "second_database.md").exists() else "The second database has not been run.", ""]
    L += ["## Heavy calculations", "", *(p := (out / "heavy_computation.md").read_text().splitlines()[1:] if (out / "heavy_computation.md").exists() else ["Not run."]), "", "## What can be trusted, and how far", "",
          *md(["kind", "what"], [["calculated directly", "pore diameters, surface and volume (Zeo++); whether a rigid HMF fits; contacts within reach; geometric packing; formula and charge balance"], ["measured, from papers", "HMF uptake and selectivity of the named frameworks, each with its DOI and conditions; most stability evidence"], ["supported by literature, not by a test of this framework", "stability taken from the metal-linker class; warnings on bare metals, open nodes and amines"],
              ["estimated", "water's affinity from a classical model with PACMAN's or EQeq's charges in a rigid dry pore; likely surface charge at pH 7; electrostatic potential"], ["not validated", "every binding energy; the ranking itself"], ["missing", "HMF isotherms for nearly all frameworks; simulated uptake and selectivity, because the classical model failed its two measured isotherms; levulinate at pH 7; kinetics and regeneration of untested frameworks"]]),
          "Little confidence should be placed in the exact order. The checks remove structures that cannot hold HMF or that are known to fall apart; the ranking says which of the remaining ones offer HMF more room and more contacts. It says nothing certain about how much HMF they take up from water beside four times as much levulinic acid.", "",
          "First experiments worth doing: powder diffraction before and after a day in the real feed at each pH; HMF uptake from water at 5 g/L; then the same with 20 g/L levulinic acid present, because that competitor decides whether the separation works.", "", "## Files", "",
          "`structures/` holds the cleaned CIF, the copy used for calculations and the full record of the first ranked frameworks; `--export ID` writes any other.", "",
          "`ranking.csv`, `failed.csv`, `review.csv`, `unknown_stability.csv`, `not_assessed.csv`, `structures.csv` (every structure with every source file), `dataset_manifest.csv`, `dataset_summary.csv`, `heavy_computation_queue.csv`, one folder per collection under `datasets/`. `store.sqlite` holds the cleaned structures, their audit trails and every stage's record with the hash of what it depends on.", ""]
    return "\n".join(L)
