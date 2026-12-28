"""What the published HMF measurements say about the feed being screened. No prediction is made here.

Three things are worked out from the tables in config/ and always labelled as worked out:
selectivity factors the papers did not print, from their uptakes and starting concentrations;
the uptake at the feed's HMF concentration, by every route a paper allows and with the error the
paper or the plot reading gives; and the time an uptake curve needs to reach 90% of its last point.
"""
from __future__ import annotations
import functools, json, math
import numpy as np
from . import prov
from .sources import resolve

MW_HMF = 126.11


@functools.lru_cache
def digitised() -> dict: return json.loads((prov.ROOT / "data/digitised.json").read_text())


def feed() -> dict: return prov.cfg("operating")["feed"]["concentrations_g_per_L"]


def pairs() -> list:
    """One row per adsorbent, mixture and competitor: HMF over the other solute, per unit concentration."""
    c = feed(); out = []
    for r in map(resolve, prov.cfg("literature")["selectivity"]):
        q, c0, a, none = r.get("uptake_mg_g") or {}, r.get("initial_g_L") or {}, r.get("alpha") or {}, r.get("undetected") or []; flip = r.get("alpha_is") == "other over HMF"
        for o in dict.fromkeys([*a, *(r.get("uptake_ratio") or {}), *(k for k in q if k != "HMF"), *none]):
            v = sd = None; how = None
            if o in none or (o in q and q[o] <= 0): how = "no uptake of the other solute detected"
            elif o in a: v = 1 / a[o] if flip else a[o]; sd = (r.get("alpha_sd") or {}).get(o); how = "printed" + (", inverted" if flip else "")
            elif o in q and o in c0: v = q["HMF"] / q[o] * c0[o] / c0["HMF"]; how = "worked out from uptakes and starting concentrations"
            out.append(dict(adsorbent=r["adsorbent"], coreid=r.get("coreid"), kind=r["class"], other=o, alpha=v, sd=sd, how=how, uptake_ratio=(r.get("uptake_ratio") or {}).get(o), uptake_HMF_mg_g=q.get("HMF"), uptake_other_mg_g=q.get(o), together=sorted(k for k in c0 if k != "HMF") or None,
                            hmf_per_other_at_feed=v * c["HMF"] / c[o] if v and o in c else None, pH=r.get("pH"), T=r.get("T"), time=r.get("time"), basis=r.get("basis"), note=r.get("note"), doi=r["doi"], access=r["access"], file=r["file"], where=r.get("where"), read=r.get("from")))
    return out


def constant(f) -> float | None:
    """Langmuir constant in L/g."""
    return f["K_L_per_g"] if "K_L_per_g" in f else f["K_L_per_mg"] * 1000 if "K_L_per_mg" in f else f["K_per_M"] / MW_HMF if "K_per_M" in f else None


def points(b) -> list:
    """(g/L, mg/g, and the reading error of each) from the paper's plot at the lowest temperature."""
    k = b.get("digitised")
    if not k: return []
    a, n = k.split("/"); d = digitised()[a]; p, unit = (d[n], MW_HMF) if a == "nu1000" else (d["frameworks"][n]["25 C"]["points"], 1.0); return [(x["x"] * unit, x["y"], x["dx"] * unit, x["dy"]) for x in p]


def between(p, c):
    """Straight line between the two points around c, with their reading errors."""
    k = next(i for i in range(1, len(p)) if p[i][0] >= c); (x0, y0, dx0, dy0), (x1, y1, dx1, dy1) = p[k - 1], p[k]; slope = (y1 - y0) / (x1 - x0)
    return y0 + slope * (c - x0), math.hypot(max(dy0, dy1), slope * max(dx0, dx1))


def langmuir(f, c, q=None):
    """Uptake at c from a printed fit, with the error that follows from the printed standard errors, or None where none are printed."""
    q, K = q or f["q_max_mg_g"], constant(f); v = q * K * c / (1 + K * c)
    return v, math.hypot(v / q * f["q_max_se"], v / (K * (1 + K * c)) * f["K_se"] / MW_HMF) if "K_se" in f else None


def at_feed(b) -> dict:
    """HMF uptake at the feed's HMF concentration, mg/g. Each route is kept; low and high span them all, errors included."""
    c, m, f = feed()["HMF"], b.get("measured") or {}, b.get("fitted") or {}; R = []; p = sorted(points(b)); add = lambda v, e, route: R.append(dict(mg_g=v, error=e, route=route))
    if len(p) > 1 and p[0][0] <= c <= p[-1][0]: add(*between(p, c), "between the points of the paper's plot")
    q = f.get("q_max_mg_g") or m.get("q_mg_g")
    if q and constant(f) and not f.get("contradicted"): add(*langmuir(f, c, q), "the authors' Langmuir fit" + ("" if f.get("q_max_mg_g") else ", with the largest uptake as plateau"))
    if x := b.get("with_sugars"): add(*langmuir(x, c), f"the authors' Langmuir fit beside {x['beside']}")
    if x := b.get("mixture_points"): i = int(np.argmin(np.abs(np.array(x["c_g_L"]) - c))); add(float(x["q_mg_g"][i]), None, f"measured at {x['c_g_L'][i]:g} g/L beside {x['beside']}")
    lo, hi = ([r["mg_g"] + k * (r["error"] or 0) for r in R] for k in (-1, 1)); pv = np.atleast_1d((b.get("properties") or m).get("pore_volume_cm3_g") or []); full = pv * prov.threshold("hmf_liquid_density")["value_g_cm3"] * 1000
    return dict(concentration_g_L=c, low=min(lo) if R else None, high=max(hi) if R else None, routes=R, pores_hold_mg_g=full.tolist() or None, share_of_pores=[min(lo) / full.max(), max(hi) / full.min()] if R and len(full) else None,
                implausible=bool(R and len(full) and min(lo) > full.max()), none_because=None if R else b.get("not_comparable") or "not measured near this concentration")


def kinetics() -> dict:
    """Time for the published MIL-53(Al)-TDC curve to reach half and 90% of its last point."""
    t, q = zip(*((p["x"], p["y"]) for p in digitised()["aluminium_kinetics"]["points"])); f = np.array(q) / q[-1]; k = int(np.argmax(f >= 0.9)) + 1; return dict(last_mg_g=q[-1], last_min=t[-1], minutes_to_half=float(np.interp(0.5, f[:k], t[:k])), minutes_to_90_percent=float(np.interp(0.9, f[:k], t[:k])))


def checks() -> list:
    """Quantities a paper prints and this module can also work out from the paper's other numbers."""
    L, B = prov.cfg("literature")["selectivity"], prov.cfg("benchmark"); out = []
    for r in L:
        for o, v in (r.get("uptake_ratio") or {}).items():
            q = r["uptake_mg_g"]; w = q["HMF"] / q[o]; out.append(dict(what=f"{r['adsorbent']}: HMF over {o}, uptake ratio", printed=v, worked_out=w, agrees=abs(w - v) <= 0.051))          # printed to one decimal
    n = digitised()["nu1000"]["check"]; p, f = n["printed"], n["refit_of_these_points"]
    for k in ("q_max", "K"): out.append(dict(what=f"NU-1000: Langmuir {k} refitted to the points read from the plot", printed=p[k], worked_out=f[k], agrees=abs(f[k] - p[k]) <= p[k + "_se"]))
    for pH in (2.78, 7.02):
        k = next(x for x in B["references_not_mofs"] if x["name"] == f"BD-11 resin, pH {pH}")["fitted"]; a = next(x for x in L if x["adsorbent"] == "BD-11 resin" and x["pH"] == pH)["alpha"]
        for o, s in (("levulinic_acid", "LA"), ("formic_acid", "FA")): w = k["a_HMF"] / k["a_" + s]; out.append(dict(what=f"BD-11 at pH {pH}: HMF over {o} from the paper's own competitive isotherm", printed=a[o], worked_out=w, agrees=None))      # two of the paper's own results; neither has a stated error
    return out


def main(args):
    h = prov.hashes(["config/benchmark.yaml", "config/literature.yaml", "config/sources.yaml", "config/operating.yaml", "config/thresholds.yaml#hmf_liquid_density", "data/digitised.json", "src/hmfscreen/literature.py", "src/hmfscreen/sources.py"]); B = [resolve(b) for b in prov.cfg("benchmark")["frameworks"]]
    out = dict(selectivity=pairs(), uptake_at_feed={b["name"]: dict(coreid=b.get("coreid"), set=b["set"], role=b["role"], doi=b["doi"], access=b["access"], **at_feed(b)) for b in B}, kinetics=dict(mil53_tdc=kinetics(), breakthrough_min=digitised()["aluminium_breakthrough"]["frameworks"]), checks=checks())
    prov.write_record(prov.ROOT / "results/literature.json", stage="s0c_literature", command="bin/run.py literature", tool="hmfscreen.literature", tool_version=prov.sha256(__file__)[:12], inputs=h, output=out)
    for p in out["selectivity"]:
        if p["other"] in ("levulinic_acid", "formic_acid"): print(f"{p['adsorbent']:28s} HMF/{p['other']:15s} pH {p['pH']} alpha {p['alpha'] and round(p['alpha'], 3)} ({p['how']}) g HMF per g at the feed {p['hmf_per_other_at_feed'] and round(p['hmf_per_other_at_feed'], 2)}")
    for k, v in out["uptake_at_feed"].items(): print(f"{k:18s}", v["low"] and round(v["low"]), v["high"] and round(v["high"]), [(round(r["mg_g"]), r["error"] and round(r["error"], 1), r["route"]) for r in v["routes"]], "pores", v["share_of_pores"] and [round(x, 2) for x in v["share_of_pores"]], "IMPLAUSIBLE" if v["implausible"] else "")
    print(out["kinetics"]["mil53_tdc"], *out["checks"], sep="\n")
