"""Ranking of the frameworks that passed every validity gate. It orders; it never excludes.

Frameworks whose HMF uptake has been measured come first, ordered by the measurement (tested.py).
The rest have only their structure to go on. Too few measured frameworks are in the database to
fit weights, so no channel is weighted and no score is formed. They are sorted into tiers instead:
tier 1 holds those no other framework matches or beats on every channel, tier 2 those left when
tier 1 is removed, and so on. No channel has been shown to predict uptake, so a tier says which
frameworks to measure first and nothing more. No order is claimed inside a tier. There the rows are
listed by fewest flags, then by how direct the stability evidence is, then by name.
"""
from __future__ import annotations
import functools, json, math, re
import numpy as np
from . import channels, db, gates, identity, prov, tested

# name: (what a higher value means, what the value depends on)
CHANNELS = {"room": ("HMF that fits at least in the rigid crystal, mg/g", "framework and HMF"),
            "pi": ("aromatic faces HMF's furan can stack on without a clash, mmol/g", "framework and HMF"),
            "hbond": ("framework donors and acceptors HMF can reach without a clash, mmol/g", "framework and HMF"),
            "dry": ("hydrophobicity: minus log10 of water's Henry coefficient, mol/(kg Pa)", "framework only")}
FILES = [*tested.FILES, "results/channels.json", "results/packing.json", "results/henry.json", "results/charges.json", "src/hmfscreen/rank.py"]
OVERLAP = dict(pi="pi_overlap", hbond="hbond_overlap")          # the contact counts of the second pass, which lets atoms overlap a little
EVIDENCE = ("this_framework", "same_series", "metal_linker_class", "none")
CHARGE = {"undetermined": "its charge balance could not be checked", "node_protons_missing": "the file lacks hydrogens on its metal node"}
RADIOACTIVE = {"U", "Th", "Np", "Pu", "Am", "Tc"}


@functools.lru_cache
def titles() -> dict:
    p = prov.ROOT / "data/abstracts/pubmed.json"; d = json.loads(p.read_text()); return {k.lower(): (v or {}).get("title") for k, v in d.items() if isinstance(v, dict)}


def measured(T) -> dict:
    """Database entry to what was measured on that framework, for every copy of it. same_material is false where only a derivative was tested."""
    q = lambda r, same: dict(name=r["name"], decision=r["decision"], rank=r["rank"], low_mg_g=r["low_mg_g"], high_mg_g=r["high_mg_g"], doi=r["doi"], same_material=same); by = {r["name"]: r for r in T}
    parent = {b["parent_coreid"]: q(by[b["name"]], False) for b in prov.cfg("benchmark")["frameworks"] if b.get("parent_coreid")}; return identity.spread({**parent, **{r["coreid"]: q(r, True) for r in T if r["coreid"]}})


def linker(mofid) -> str | None:
    """Organic building blocks from the database's MOFid, or None where it has none."""
    m = str(mofid).split(" MOFid")[0].strip(); x = [p for p in m.split(".") if re.search(r"C|c", re.sub(r"Cl|Cu|Co|Cd|Ca|Cr|Ce|Cs|Sc|Tc|Ac", "", p))]; return ".".join(x)[:160] if x and "unknown" not in m else None


def rows(scenario, T=None) -> list:
    ch, pk, hy, qq, st, geo = (prov.load(f"results/{f}.json")["frameworks"] for f in ("channels", "packing", "henry", "charges", "stability", "geometry")); m = measured(T or tested.rows(scenario)); t = db.table(); soft = prov.load("results/henry.json")["soft_hydrogen"]["frameworks"]; san = prov.load("results/sanity.json")["frameworks"]; out = []
    for i in gates.survivors(scenario):
        c, p, s, w = ch[i], pk[i], st[i][scenario], hy.get(i, {}); mass = t.loc[i, "natoms"] * t.loc[i, "average_atomic_mass"]; near = c["overlap_allowed"]
        o, h = qq.get(i, {}), soft.get(i, w); dry = {n: (-math.log10(k), e / k / math.log(10)) if k else (None, None) for n, k, e in (("dry", w.get("henry_mol_kg_Pa"), w.get("henry_err")), ("dry_eqeq", o.get("eqeq"), o.get("eqeq_err")), ("dry_soft", h.get("henry_mol_kg_Pa"), h.get("henry_err")))}; metal = c["open_metal"]["aldehyde_O"] + c["open_metal"]["hydroxyl_O"]; flags = []
        if metal: flags.append("bare metal within HMF's reach; it carries water in use")
        if (q := san[i]["charge"]["verdict"]) != "balanced": flags.append(CHARGE.get(q, q))
        if RADIOACTIVE & set(str(t.loc[i, "metals"]).split(",")): flags.append("radioactive metal")
        if geo[i]["verdict"] == "band": flags.append("pore inside HMF's size uncertainty band")
        if geo[i]["verdict"] == "admits_flexible": flags.append("admitted on published flexibility only")
        out.append(dict(coreid=i, metals=t.loc[i, "metals"], topology=t.loc[i, "topology"], linker=linker(t.loc[i, "mofid-v1"]), doi=t.loc[i, "DOI"], title=titles().get(str(t.loc[i, "DOI"]).lower()),
            pld_A=float(t.loc[i, "pld"]), lcd_A=float(t.loc[i, "lcd"]), admission=geo[i]["verdict"], stability=s["call"], stability_evidence=s["evidence"], stability_doi=s["doi"], stability_pH=s.get("pH_tested"), stability_note=s["note"],
            measured=m.get(i), filled_mg_g=p.get("filled_mg_g"), room=p.get("packed_mg_g"), room_spread=p.get("spread_mg_g"), pi=c["pi_stacking"].get("faces_mmol_g") or 0.0, hbond=(channels.donors(c) + c["hbond_framework_acceptor"]["reached"]) / mass * 1000, pi_overlap=near["faces_mmol_g"], hbond_overlap=(near["donors"] + near["acceptors"]) / mass * 1000,
            **{n: v for n, (v, _) in dry.items()}, **{f"{n}_error": e for n, (_, e) in dry.items()}, dry_converged=w.get("converged"), water_note=w.get("error"), amine={n: a["n"] for n, a in c["amine"].items() if a["n"]}, buried_fraction=c["confinement"]["mean_buried_surface_fraction"],
            hmf_fits=bool(p.get("packed_mg_g")), metal_contacts=metal, flags=flags, key=tuple(identity.groups()[i])))
    return out


def first(X) -> np.ndarray:
    """True for rows no other row matches or beats in every column. Larger is better."""
    X = np.asarray(X, float); return ~((X[None] >= X[:, None]).all(2) & (X[None] > X[:, None]).any(2)).any(1)


def tiers(X) -> np.ndarray:
    """Non-dominated sorting: 1 is best."""
    X = np.asarray(X, float); left = np.arange(len(X)); out = np.zeros(len(X), int); k = 0
    while len(left): k += 1; top = first(X[left]); out[left[top]] = k; left = left[~top]
    return out


def table(R, use=tuple(CHANNELS), **col) -> list:
    """The channel values that are compared. col puts another column in a channel's place, for example dry="dry_eqeq". A framework whose water affinity could not be computed is placed as if it were the least hydrophobic seen."""
    dry = col.get("dry", "dry"); low = min((r[dry] for r in R if r[dry] is not None), default=0); return [[(r[col.get(c, c)] if r[col.get(c, c)] is not None else low) for c in use] for r in R]


def order(R, use=tuple(CHANNELS), **col) -> list:
    """Rows with their tier. Inside a tier the listing carries no claim: fewest flags, most direct stability evidence, name."""
    T = tiers(table(R, use, **col)) if R else []
    return sorted((dict(r, tier=int(k)) for r, k in zip(R, T)), key=lambda r: (r["tier"], len(r["flags"]), EVIDENCE.index(r["stability_evidence"]), r["coreid"]))


def steadiness(R, draws=400, seed=0) -> dict:
    """Share of draws in which a framework is in tier 1 while its packed room and water affinity move within their errors. Each draw takes one of the
    ways the affinity was computed (as published, with the other charge scheme, or with the softer hydrogen; a framework without a value for one keeps
    its first) and one of the two contact counts, strict or with small overlaps allowed."""
    if not R: return {}
    rng = np.random.default_rng(seed); n = np.zeros(len(R)); ways = ["dry", *(d for d in ("dry_eqeq", "dry_soft") if any(r.get(d) is not None for r in R))]
    use = list(CHANNELS); pick = lambda r, d: d if r.get(d) is not None else "dry"; room = np.array([r["room_spread"] or 0 for r in R])
    X = [(np.array(table([dict(r, way=r[pick(r, d)]) for r in R], dry="way", **k), float), np.array([r.get(f"{pick(r, d)}_error") or 0 for r in R])) for d in ways for k in ({}, OVERLAP)]
    for _ in range(draws):
        x, e = X[rng.integers(len(X))]; x = x.copy(); x[:, use.index("room")] -= room * rng.random(len(R)); x[:, use.index("dry")] += e * rng.normal(size=len(R)); n += first(x)
    return {r["coreid"]: float(k) for r, k in zip(R, n / draws)}


def distinct(R) -> list:
    """One row per framework: the CIF with the fewest flags, the other copies listed beside it."""
    g = {}
    for r in R: g.setdefault(r["key"], []).append(r)
    out = []
    for v in g.values(): v.sort(key=lambda r: (len(r["flags"]), r["coreid"])); out.append(dict(v[0], copies=[x["coreid"] for x in v[1:]]))
    return out


def ranked(scenario) -> dict:
    """tested: every framework with published HMF uptake. supported: the untested shortlist. contested and unknown: the same, kept apart.
    no_room: HMF does not fit the rigid crystal, so nothing is claimed. The tiers are formed with the measured frameworks among them, which shows where those fall."""
    T = tested.rows(scenario); R = distinct(rows(scenario, T)); fit = [r for r in R if r["hmf_fits"]]; out = dict(tested=T)
    for c in tested.LISTS: X = [r for r in fit if r["stability"] == c]; w = steadiness(X); out[c] = [dict(r, tier1_share=w[r["coreid"]]) for r in order(X)]
    return dict(out, no_room=sorted((r for r in R if not r["hmf_fits"]), key=lambda r: r["coreid"]))


def untested(R) -> list:
    """A list without the frameworks that were themselves measured."""
    return [r for r in R if not (r["measured"] and r["measured"]["same_material"])]


def sensitivity(R) -> dict:
    """How tier 1 changes when one choice is changed: how many of its members stay, and how many it then has."""
    top = lambda x: {r["coreid"] for r in x if r["tier"] == 1}; base = top(order(R)); vs = lambda x: dict(stay=len(base & top(x)), of=len(base), size=len(top(x)))
    out = {f"without {c}": vs(order(R, tuple(x for x in CHANNELS if x != c))) for c in CHANNELS}; out["pore volume instead of packed HMF"] = vs(order(R, room="filled_mg_g"))
    out["EQeq charges instead of PACMAN"] = vs(order(R, dry="dry_eqeq")) if any(r["dry_eqeq"] is not None for r in R) else None; out["softer hydrogen on oxygen and nitrogen"] = vs(order(R, dry="dry_soft")); out["small overlaps allowed"] = vs(order(R, **OVERLAP)); return out
