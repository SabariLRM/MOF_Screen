"""The frameworks whose HMF uptake has been measured, ordered by what was measured. Nothing here is predicted.

Published evidence of stability at the scenario's pH decides which list a framework is in, as it
does for the untested frameworks. Inside a list the order is the uptake its own paper gives at the
feed's HMF concentration. A framework's rank is one more than the number in its list whose lowest
value lies above its highest, so frameworks the errors cannot separate share a rank. The values come
from different laboratories, doses and samples, and none was measured in this feed.
"""
from __future__ import annotations
import math
from . import gates, prov, stability
from .sources import resolve

FILES = [*gates.FILES, "results/identity.json", "results/literature.json", *(f"config/{k}.yaml" for k in ("benchmark", "literature", "sources", "stability", "operating")), *(f"src/hmfscreen/{k}.py" for k in ("tested", "gates", "stability", "identity"))]
LISTS = ("supported", "contested", "unknown")
DECISIONS = ("ranked", "not comparable", "set aside", "excluded")


def about(table, name) -> list:
    """Rows of a literature table that apply to a framework."""
    return [resolve(r) for r in prov.cfg("literature")[table] if name == r["adsorbent"] or name in r.get("covers", ())]


def decide(b, up, st, gate) -> tuple:
    """ranked, or the first reason why not."""
    if st["call"] == "degrades": return "excluded", st["note"]
    if gate and gate["failed"]: return "excluded", gate["reason"]
    if b["role"] == "prefers_other": return "set aside", b["note"]
    if up["implausible"]: return "set aside", b["caveat"]
    if up["low"] is None: return "not comparable", up["none_because"]
    return "ranked", None


def near(pH, target) -> bool:
    """Was the framework itself tested at the scenario's pH, or in stronger acid?"""
    return (isinstance(pH, list) and pH[0] <= target <= pH[1]) or (isinstance(pH, (int, float)) and pH <= target)


def missing(b, up, st, sel, scenario) -> list:
    """What would have to be measured before this framework could be recommended for the feed."""
    pH = stability.scenario_pH()[scenario]; m = []
    if not up["routes"]: m.append("an isotherm of HMF alone")
    if gone := [n for k, n in (("levulinic_acid", "levulinic acid"), ("formic_acid", "formic acid")) if k not in sel]: m.append("HMF against " + " and ".join(gone))
    if scenario == "A_as_received" and not (st["call"] == "supported" and st["evidence"] == "this_framework" and near(st["pH_tested"], pH)): m.append(f"stability at pH {pH:.1f}")
    if scenario == "B_neutralised": m.append("stability in neutral formate and levulinate")
    if not any(isinstance(r.get("capacity_mg_g"), list) and len(r["capacity_mg_g"]) > 1 for r in about("regeneration", b["name"])): m.append("HMF capacity over repeated cycles")
    return m


def rows(scenario) -> list:
    lit = prov.load("results/literature.json"); st = prov.load("results/stability.json")["frameworks"]; gate = gates.verdicts(scenario); out = []
    for b in map(resolve, prov.cfg("benchmark")["frameworks"]):
        n, i = b["name"], b.get("coreid"); u, e = lit["uptake_at_feed"][n], st[i][scenario] if i else stability.outside(n, scenario)
        sel = {p["other"]: p for p in sorted((p for p in lit["selectivity"] if p["adsorbent"] == n), key=lambda p: -(p["alpha"] or math.inf))}          # the factor least favourable to HMF is kept
        d, why = decide(b, u, e, gate.get(i))
        out.append(dict(name=n, coreid=i, decision=d, why=why, stability=e, low_mg_g=u["low"], high_mg_g=u["high"], routes=u["routes"], share_of_pores=u["share_of_pores"], conditions=b["conditions"], measured=b.get("measured"), doi=b["doi"], access=b["access"],
                        selectivity={k: {x: p[x] for x in ("alpha", "sd", "how", "hmf_per_other_at_feed", "together", "doi", "access")} for k, p in sel.items()}, kinetics=[{k: r.get(k) for k in ("value", "conditions", "guest", "note", "doi", "access")} for r in about("kinetics", n)],
                        regeneration=[{k: r.get(k) for k in ("solvent", "capacity_mg_g", "cycles", "recovered_percent", "note", "doi", "access")} for r in about("regeneration", n)], missing=missing(b, u, e, sel, scenario)))
    return place(out)


def place(R) -> list:
    for r in R:
        same = [x for x in R if x["decision"] == "ranked" and x["stability"]["call"] == r["stability"]["call"]]
        r["rank"] = 1 + sum(x["low_mg_g"] > r["high_mg_g"] for x in same) if r["decision"] == "ranked" else None
    return sorted(R, key=lambda r: (DECISIONS.index(r["decision"]), LISTS.index(r["stability"]["call"]) if r["stability"]["call"] in LISTS else 9, r["rank"] or 0, -(r["low_mg_g"] or 0), r["name"]))
