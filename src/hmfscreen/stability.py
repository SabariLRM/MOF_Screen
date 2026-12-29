"""Stage 3: aqueous and acid stability, from published evidence only."""
from __future__ import annotations
from . import db, identity, prov
from .framework import NONMETAL, Framework, read_p1
from .target import feed_pH

MW = dict(HMF=126.11, levulinic_acid=116.11, formic_acid=46.03, glucose=180.16)
SCENARIOS = ("A_as_received", "B_neutralised")


def scenario_pH() -> dict:
    op = prov.cfg("operating"); g = op["feed"]["concentrations_g_per_L"]
    pk = {k: op["pKa"][k]["value"] for k in ("levulinic_acid", "formic_acid")}
    return dict(A_as_received=feed_pH({k: g[k] / MW[k] for k in pk}, pk), B_neutralised=op["scenarios"]["B_neutralised"]["pH"])


def reduced(metals, charge, c) -> bool:
    """Must some iron or chromium be below its 3+ state? The linkers fix the metals' total charge. One charge may be
    missing for each bare node oxygen, because the database strips the anion that closes an M3O node."""
    full = c["full_state"]
    if not set(metals) & set(c["variable"]) or not set(metals) <= set(full) or "metal_charge_required" not in charge: return False
    return sum(full[m] for m in metals) - charge["metal_charge_required"] > charge["bare_oxygens"]


def zinc_oxide(link, metals, charge) -> bool:
    """Is the node Zn4O(RCO2)6, as in MOF-5? Zinc is the only metal, four zinc atoms share each bare oxygen, and at least eleven of the
    twelve bonds between a cluster and its carboxylates are there. Clusters that other linkers join as well are not counted."""
    z, n = link.get("Zn") or {}, charge.get("bare_oxygens") or 0
    return set(metals) == {"Zn"} and n > 0 and len(metals) == 4 * n and set(z) <= {"carboxylate", "other_O"} and 11 <= z.get("carboxylate", 0) / n <= 12


def azoles(f) -> dict:
    """{metal: {kind: bonds}} for the five-membered nitrogen rings that hold metals; `linkages` calls them all azolates. A ring of carbon and nitrogen whose nitrogens
    carry only metals is an azolate, an anion. One with hydrogen or carbon on a nitrogen, or with sulfur or oxygen in the ring, is a neutral donor like
    pyridine. One with a single nitrogen belongs to a porphyrin and joins nothing."""
    out = {}
    for ids, _ in f.rings:
        n = {i for i in ids if f.sym[i] == "N"}
        if len(ids) != 5 or not n: continue
        bare = all(j in ids or f.metal[j] for i in n for j, _ in f.nb[i]); pair = any(j in n for i in n for j, _ in f.nb[i])
        kinds = ["neutral"] if not bare or any(f.sym[i] not in ("C", "N") for i in ids) else ["porphyrin"] if len(n) == 1 else ["azolate", "pyrazolate"] if len(n) == 2 and pair else ["azolate"]
        for i in n:
            for j, _ in f.nb[i]:
                if f.metal[j]: d = out.setdefault(str(f.sym[j]), {}); d.update({k: d.get(k, 0) + 1 for k in kinds})
    return out


def valences(link, c, low=()) -> set:
    lo = set(c["low_valent"]) | set(low); hi = set(c["high_valent"]) - lo
    return {(("high" if m in hi else "low" if m in lo else "?"), k) for m, d in link.items() for k in d}


def rings_matter(link, c, low=()) -> bool:
    """Does the class depend on what kind of five-membered nitrogen ring holds the metals?"""
    k = valences(link, c, low); return ("low", "azolate") in k and ("low", "carboxylate") not in k and all(v == "low" for v, _ in k)


def classify(link: dict, c: dict, low=(), rings=None) -> str:
    """The weakest linkage decides: one labile bond type is enough to lose the framework. low: metals found to be in a lower state. rings: from azoles(), if the file was read."""
    kinds = valences(link, c, low)
    if ("low", "carboxylate") in kinds: return "low_valent_carboxylate"
    if rings is not None and rings_matter(link, c, low):
        have = {k for d in rings.values() for k in d}; donor = "neutral" in have or ("low", "pyridyl") in kinds; on = [d for d in rings.values() if "azolate" in d]
        if not on: return "pyridyl_or_neutral_donor" if donor else "other"
        if donor: return "azolate_and_neutral_donor"
        return "nickel_pyrazolate" if {m for m, d in rings.items() if "azolate" in d} == {"Ni"} and all(d.get("pyrazolate") == d["azolate"] for d in on) else "low_valent_azolate"
    if ("low", "pyridyl") in kinds: return "pyridyl_or_neutral_donor"
    if ("low", "azolate") in kinds and all(v == "low" for v, _ in kinds): return "low_valent_azolate"
    if ("high", "carboxylate") in kinds and all(v == "high" for v, _ in kinds): return "aluminium_carboxylate" if "Al" in link else "high_valent_carboxylate"
    return "other"


def check_ranges(papers, pH) -> list:
    """A paper may support a scenario only if its tested pH range contains that scenario's pH."""
    return [(p["doi"], s) for p in papers if isinstance(p["pH"], list) for s in SCENARIOS
            if p[s[0]] == "supported" and not p["pH"][0] <= pH[s] <= p["pH"][1]]


def paper(cid, doi, papers):
    """The entry's own source paper if it reports stability, else one that tested a copy of the same framework."""
    p = {x["doi"].lower(): x for x in papers}
    return p.get(doi[cid]) or next((q for j in identity.groups()[cid] if (q := p.get(doi[j])) and q["scope"] == "same"), None)


def entry(e) -> dict: return dict(call=e["call"], evidence=e.get("evidence_class", "this_framework"), pH_tested=e.get("pH_tested"), doi=e["doi"], access=e["access"], note=e.get("note"))


def by_class(k, c, s) -> dict:
    r = c["classes"]["rules"][k]; known = r[s] != "unknown"
    return dict(call=r[s], evidence="metal_linker_class" if known else "none", pH_tested=None, doi=r["doi"] if known else None, access=r.get("access") if known else None, note=r["note"])


def outside(name, s) -> dict:
    """The call for a benchmark framework that is not in the database."""
    c = prov.cfg("stability"); b = c["not_in_the_database"][name]; return entry(b[s]) if s in b else by_class(b["class"], c, s)


def call(cid, doi, k, c, s) -> dict:
    e = identity.spread({f["coreid"]: f for f in c["frameworks"]}).get(cid)
    if e: return entry(e[s])
    p = paper(cid, doi, c["papers"])
    if p and p[s[0]]:
        return dict(call=p[s[0]], evidence="this_framework" if p["scope"] == "same" else "same_series", pH_tested=p["pH"], doi=p["doi"], access="abstract", note=p["note"])
    r = by_class(k, c, s); return dict(r, note=r["note"] + (f" Its own paper covers pH {p['pH']}, which does not decide this scenario." if p and p["pH"] else ""))


def group(cid, r, c) -> str:
    """Metal-linker class of an entry. The file is read only where a metal's oxidation state, a zinc cluster or the kind of a nitrogen ring is in question."""
    link, q = r["linkages"], r["charge"]
    if rings_matter(link, c): return classify(link, c, rings=azoles(Framework(prov.ROOT / db.cif(cid))))
    if not set(link) & set(c["variable"]) and not (set(link) == {"Zn"} and q.get("bare_oxygens")): return classify(link, c)
    m = [s for s in read_p1(prov.ROOT / db.cif(cid)).get_chemical_symbols() if s not in NONMETAL]
    return "zinc_oxide_cluster_carboxylate" if zinc_oxide(link, m, q) else classify(link, c, c["variable"] if reduced(m, q, c) else ())


def main(args):
    h = prov.hashes(["results/sanity.json", "results/identity.json", "config/stability.yaml", "config/operating.yaml", "src/hmfscreen/stability.py", "src/hmfscreen/framework.py", f"{db.BASE}/ASR_data_SI_20250204.csv"])
    c = prov.cfg("stability"); prov.threshold("stability_evidence"); pH = scenario_pH(); doi = db.table().DOI.astype(str).str.strip().str.lower()
    if bad := check_ranges(c["papers"], pH): raise ValueError(f"calls outside the tested pH: {bad}")
    if lost := [p["doi"] for p in c["papers"] if p["doi"].lower() not in set(doi)]: raise ValueError(f"papers not in the database: {lost}")
    kind = {i: group(i, r, c["classes"]) for i, r in prov.load("results/sanity.json")["frameworks"].items() if "linkages" in r}
    out = {i: dict(metal_linker_class=k, **{s: call(i, doi, k, c, s) for s in SCENARIOS}) for i, k in kind.items()}
    n = {s: {v: sum(o[s]["call"] == v for o in out.values()) for v in ("supported", "contested", "unknown", "degrades")} for s in SCENARIOS}
    ev = {s: {v: sum(o[s]["evidence"] == v for o in out.values()) for v in ("this_framework", "same_series", "metal_linker_class", "none")} for s in SCENARIOS}
    k = {x: sum(o["metal_linker_class"] == x for o in out.values()) for x in c["classes"]["rules"]}
    prov.write_record(prov.ROOT / "results/stability.json", stage="s3_stability", command="bin/run.py stability",
        tool="hmfscreen.stability (literature evidence table)", tool_version="config/stability.yaml", inputs=h,
        output=dict(pH=pH, calls=n, evidence=ev, classes=k, frameworks=out,
                    database_ml_note="The CoRE MOF table's water-stability column is a machine-learning prediction. It is carried as an annotation and never gates."))
    print({k: round(v, 3) for k, v in pH.items()}, n, ev, k, sep="\n")
