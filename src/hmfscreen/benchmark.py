"""Stage 9: do the gates keep the frameworks with published HMF uptake, and does anything computed explain that uptake?"""
from __future__ import annotations
import json, math
import numpy as np
from scipy.stats import beta, spearmanr
from . import gates, identity, prov
from .stability import SCENARIOS

FILES = [*gates.FILES, *(f"results/{k}.json" for k in ("identity", "packing", "henry", "channels", "literature", "zifs", "ml_geometries", "ml_dft")), *(f"config/{k}.yaml" for k in ("benchmark", "findings")), *(f"src/hmfscreen/{k}" for k in ("benchmark.py", "gates.py", "identity.py", "henry.py", "raspa.py", "widom.py", "widom.c"))]
R = 8.314462618e-3                        # kJ/mol/K


def interval(k, n) -> list:
    """Exact 95% limits for a share of k in n."""
    return [float(beta.ppf(0.025, k, n - k + 1)) if k else 0.0, float(beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0]


def share(kept, of) -> dict: return dict(kept=len(kept), of=len(of), value=len(kept) / len(of) if of else None, interval_95=interval(len(kept), len(of)) if of else None, lost=[n for n in of if n not in kept])


def recall(B, v, scenario, late) -> dict:
    """Share of the positives in the database that pass every gate. late: verdicts corrected after this benchmark had shown them to be wrong; the first figure is without those corrections."""
    first = {x["name"] for x in late if scenario in x["scenarios"]}; out = {}
    for s in ("original", "enlarged"):
        of = [b["name"] for b in B if b["role"] == "positive" and b.get("coreid") and (s == "enlarged" or b["set"] == "original")]; kept = [b["name"] for b in B if b["name"] in of and v[b["coreid"]]["failed"] is None]
        out[s] = dict(as_first_run=share([n for n in kept if n not in first], of), now=share(kept, of))
    return out


def rows(B, v, scenario, note) -> list:
    out = []
    for b in B:
        i = b.get("coreid") or b.get("parent_coreid"); x = v[i] if i else None
        out.append(dict(name=b["name"], set=b["set"], role=b["role"], scenario=scenario, coreid=i, copies=len(identity.groups()[i]) if i else 0, same_material=bool(b.get("coreid")), verdict="not in the database" if x is None else "kept" if x["failed"] is None else "rejected",
                        gate=x and x["failed"], reason=x and x["reason"], doi=x and x["doi"], investigation=note.get(b["name"], {}).get(scenario)))
    return out


def largest(b) -> float | None:
    """Largest HMF uptake the source reports, printed or read from its plot, mg/g."""
    from .literature import points
    q = [(b.get("measured") or {}).get("q_mg_g"), (b.get("fitted") or {}).get("q_max_mg_g"), *((b.get("mixture_points") or {}).get("q_mg_g") or []), *(p[1] for p in points(b))]; return max((x for x in q if x), default=None)


def capacity(B, pk, lit) -> list:
    """Largest published uptake beside the most the pores could hold, from the database structure and from the paper's own pore volume."""
    out = []
    for b in B:
        i, q, u = b.get("coreid"), largest(b), lit["uptake_at_feed"][b["name"]]
        if q is None or not (i or u["pores_hold_mg_g"]): continue
        hold = [*([pk[i]["filled_mg_g"]] if i else []), *(u["pores_hold_mg_g"] or [])]; out.append(dict(name=b["name"], coreid=i, largest_uptake_mg_g=q, pores_hold_mg_g=hold, packed_mg_g=pk[i]["packed_mg_g"] if i else None, exceeds=bool(q > max(hold))))
    return out


def hydrophobicity(B, lit, zifs) -> dict:
    """Two published series test whether the more hydrophobic framework takes up more HMF. Each was measured in one laboratory."""
    u = {n: x for n, x in lit["uptake_at_feed"].items() if x["low"] is not None and not x["implausible"]}; mid = lambda n: (u[n]["low"] + u[n]["high"]) / 2
    al = [(b["name"], float(np.mean(b["measured"]["water_contact_angle_deg"])), mid(b["name"])) for b in B if (b.get("measured") or {}).get("water_contact_angle_deg")]; r = spearmanr([x[1] for x in al], [x[2] for x in al])
    return dict(zinc_azolates=zifs, aluminium_carboxylates=dict(measure="water contact angle, degrees; a larger angle means more hydrophobic", frameworks=[dict(name=n, contact_angle_deg=a, uptake_mg_g=q) for n, a, q in sorted(al, key=lambda x: -x[1])], spearman=float(r.statistic), p=float(r.pvalue)))


def relaxed() -> dict:
    """What the six geometries that UMA relaxed for ml.py say about two simpler rules. Worked out after the first comparison, so it explains and does not test.
    published, softer: the classical energy with the published table's one hydrogen, and with the softer type of henry.py's second pass.
    hydrogen_bond: the framework O-H or N-H hydrogen nearest to an oxygen of the guest, within Bondi range. largest_overlap_A: how far any other pair of atoms sinks into
    each other's Bondi radii, which the strict contact search of channels.py forbids. hydroxyl_to_ring: the guest's O-H hydrogen and the centre of the nearest aromatic
    ring of the framework, a contact that search does not look for."""
    from ase import Atoms
    from . import db, henry, ml, widom
    from .framework import RVDW, Framework
    G, known = prov.load("results/ml_geometries.json"), {r["name"]: r for r in prov.load("results/ml_dft.json")["rows"]}; out = []
    for n, x in G.items():
        X, k = np.array(x["xyz"]), x["n_host"]; m = dict(ml.shapes(x["guest"])[x["conformer"]], xyz=X[k:].tolist()); f, g = (Framework(prov.ROOT / db.cif(x["host"])) for _ in range(2)); henry.soften(g)
        E = [float(widom.Host(z).energy(m, X[k:].mean(0)[None], np.eye(3)[None])[0]) * R for z in (f, g)]; s = x["symbols"]; a = Atoms(s, X, cell=f.cell, pbc=True); d = a.get_all_distances(mic=True)[:k, k:]; r = np.array([RVDW[e] for e in s]); o = r[:k, None] + r[None, k:] - d
        near = [(float(d[i, j]), i, j) for i, e in enumerate(g.sym) if e == "Hb" for j in range(len(a) - k) if s[k + j] == "O" and o[i, j] > 0]; bond = None
        if near: q, i, j = min(near); h = f.nb[i][0][0]; bond = dict(H_to_O_A=q, donor_to_O_A=float(a.get_distance(h, k + j, mic=True)), angle_deg=float(a.get_angle(h, i, k + j, mic=True))); o[[i, h], j] = -9          # the bond itself is no clash
        ring = []
        for j in (j for j in range(k, len(a)) if s[j] == "H" and any(s[m] == "O" and a.get_distance(j, m) < 1.2 for m in range(k, len(a)))):
            for ids, _ in f.rings: v = a.get_distances(j, list(ids), mic=True, vector=True); c = v.mean(0); u = np.linalg.svd(v - c)[2][2]; q = float(np.linalg.norm(c)); ring.append((q, float(np.degrees(np.arccos(min(1.0, abs(c @ u) / q))))))
        out.append(dict(name=n, published_kJ_mol=E[0], softer_kJ_mol=E[1], dft_kJ_mol=known[n]["dft_kJ_mol"], hydrogen_bond=bond, largest_overlap_A=float(o.max()), hydroxyl_to_ring=dict(zip(("H_to_centre_A", "off_axis_deg"), min(ring)))))
    rms = lambda k: None if any(r["dft_kJ_mol"] is None for r in out) else float(np.sqrt(np.mean([(r[k] - r["dft_kJ_mol"]) ** 2 for r in out]))); return dict(rows=out, rms_difference_kJ_mol={k: rms(f"{k}_kJ_mol") for k in ("published", "softer")})


def main(args):
    h = prov.hashes(FILES); B = prov.cfg("benchmark")["frameworks"]; F = prov.cfg("findings"); lit = prov.load("results/literature.json"); pk, hy, ch = (prov.load(f"results/{k}.json")["frameworks"] for k in ("packing", "henry", "channels")); table, rec, rate = [], {}, {}
    for s in SCENARIOS:
        v = gates.verdicts(s); table += rows(B, v, s, F["investigations"]); rec[s] = recall(B, v, s, F["changed_after_benchmark"])
        at = [i for i, x in v.items() if x["failed"] in (None, "s3_stability")]; mine = [b["coreid"] for b in B if b.get("coreid") in at]; ok = lambda ids: [i for i in ids if v[i]["failed"] is None]
        rate[s] = dict(database=len(ok(at)) / len(at), database_n=len(at), benchmark=len(ok(mine)) / len(mine), benchmark_n=len(mine), benchmark_interval_95=interval(len(ok(mine)), len(mine)))
    lost = [r for r in table if r["verdict"] == "rejected" and r["role"] == "positive" and r["same_material"]]
    if bare := [(r["name"], r["scenario"]) for r in lost if not r["investigation"]]: raise ValueError(f"rejected positives without an investigation: {bare}")
    contact = [dict(name=b["name"], coreid=b["coreid"], any_channel=ch[b["coreid"]]["any_channel"], specific_contact=ch[b["coreid"]]["any_specific_contact"], minus_log10_water_henry=hy[b["coreid"]].get("henry_mol_kg_Pa") and -math.log10(hy[b["coreid"]]["henry_mol_kg_Pa"])) for b in B if b.get("coreid")]
    others = [b["name"] for b in B if b["role"] == "prefers_other"]; cap = capacity(B, pk, lit)
    out = dict(rows=table, recall=rec, corrected_after_benchmark=F["changed_after_benchmark"], wrongly_rejected=lost, precision=None, precision_reason=f"Precision needs published non-performers among the frameworks that were screened. {', '.join(others)} are published to take other solutes instead of HMF, and none of them is in the database.",
               coverage=dict(in_database=sum(bool(b.get("coreid")) for b in B), of=len(B)), stability_pass_rate=rate, capacity=cap, contacts=contact, hydrophobicity=hydrophobicity(B, lit, prov.load("results/zifs.json")), relaxed_geometries=relaxed(),
               size_warning="A benchmark of this size cannot support a claim about thousands of frameworks: the 95% limits on every recall figure span most of the possible range.")
    prov.write_record(prov.ROOT / "results/benchmark.json", stage="s9_benchmark", command="bin/run.py benchmark", tool="hmfscreen.benchmark", tool_version=prov.sha256(__file__)[:12], inputs=h, output=out)
    print(json.dumps(dict(recall=rec, rate=rate, capacity=cap, contacts=contact, hydrophobicity=out["hydrophobicity"], rejected=[(r["name"], r["scenario"], r["gate"]) for r in lost]), indent=1, default=float))
