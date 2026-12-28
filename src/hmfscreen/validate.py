"""Stage 6: does the classical model reproduce a measured aqueous HMF isotherm?

Target: NU-1000 (10.1039/c6cc05864g), Langmuir, water, 297 K. Its low-coverage slope
K_ads * q_max is compared with the model's slope,

    q/c = R T * sum(w_i K_i) / sum(w_i exp(-dG_i / RT))

K_i is the Henry coefficient of conformer i in the empty pore, dG_i its SMD hydration
free energy and w_i its gas-phase Boltzmann weight. The denominator is the cost of
taking HMF out of water: the one place desolvation enters. The pore is dry in this model.
Water that HMF would have to displace is missing, which makes it bind too strongly; water
that would still hydrate its exposed face is missing too, which makes it bind too weakly.
The sign of the total error is not known in advance, and the comparison tests it.
Two structures are tested under the rule in config/stages.yaml. ZIF-8, the second framework in
the database with a measured isotherm, is held to the same tolerance (bin/run.py validate zif8).

Placements come from sampling.py, which concentrates on the sites it finds. Plain uniform insertion,
used until 28 December 2026, did not converge in NU-1000 even with 98 million placements a conformer.
"""
from __future__ import annotations
import json, math
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from . import db, guests, node, prov, raspa, sampling, widom
from .framework import Framework

R = 8.314462618
NU1000 = "2019[Zr][csq]3[ASR]1"
ZIF8 = "2015[Zn][sod]3[ASR]1"
KCAL = 4184.0
STRUCTURES = {"database": lambda: db.cif(NU1000), "as_measured": lambda: str(node.OUT.relative_to(prov.ROOT))}


def aqueous_slope(K_H, T):
    """q/c in L/kg for a gas-phase reference: K_H [mol/kg/Pa] * RT [Pa m3/mol] * 1000 [L/m3]."""
    return K_H * R * T * 1000


def combine(K, gas_Eh, dG_kcal, T, desolvation=True):
    """Slope over all conformers, L/kg. desolvation=False drops the one term that carries it."""
    e = (np.array(gas_Eh) - min(gas_Eh)) * 627.509474 * KCAL / (R * T); w = np.exp(-e) / np.exp(-e).sum()
    cost = float((w * np.exp(-np.array(dG_kcal) * KCAL / (R * T))).sum()) if desolvation else 1.0
    return aqueous_slope(float((w * np.array(K)).sum()), T) / cost


def kernel(cid, guest, T): return widom.widom(widom.Host(Framework(prov.ROOT / db.cif(cid))), guest, T, 1_000_000, 1)


def longer_cutoff(job, n=100_000):
    """Mean Boltzmann factor over the same placements at the declared cutoff and at 14 A."""
    path, g, sites, seed, T = job; P, Q, u, w = sampling.pool(sampling.host(path), g, sites, n, seed); v = sampling.host(path, 14.0).energy(g, P, Q); return [float((w * np.exp(-x / T)).sum()) for x in (u, v)]


def judge(K, hyd, exp, exp_err, T):
    """Model slope against the measured one, with the tolerance fixed before any converged value was seen."""
    E, dG = [g["gas_Eh"] for g in hyd], [g["dG_hyd_kcal"] for g in hyd]; k, e = zip(*K)
    wet, dry = (combine(k, E, dG, T, d) for d in (True, False)); hi = combine(np.add(k, e), E, dG, T); d = math.log10(wet / exp)
    tol = dict(smd=prov.threshold("smd_error")["value_kcal_mol"] * KCAL / (R * T * math.log(10)), sampling=math.log10(hi / wet), experiment=exp_err / exp / math.log(10))
    return dict(model_L_kg=wet, log10_model_over_experiment=d, tolerance_log10=tol, tolerance_total_log10=sum(tol.values()), within_tolerance=bool(abs(d) <= sum(tol.values())),
                omission_test=dict(without_desolvation_L_kg=dry, factor=dry / wet, expected_between=sorted(math.exp(-g * KCAL / (R * T)) for g in dG)[::len(dG) - 1]))


CODE = ["results/guests.json", "results/hydration.json", "config/thresholds.yaml#smd_error", "config/thresholds.yaml#raspa_cutoff", *(f"src/hmfscreen/{m}" for m in ("validate.py", "sampling.py", "sampling.c", "widom.py", "widom.c"))]
XIONG = dict(zip(("C1", "C2", "C3", "C4", "C5", "C6", "H1", "H2", "H3", "H4", "H5", "H6", "O1", "O2", "O3"), (.233, .284, .053, -.205, -.221, .536, .467, .027, .027, .168, .170, -.027, -.731, -.274, -.507)))
# HMF charges of 10.1002/cssc.201300408, Table S1: HF/6-31G* RESP on GAFF, the same Lennard-Jones model as here


def xiong(g):
    """The same molecule with those charges. Atoms are matched by what they are bonded to."""
    s, nb = g["symbols"], {i: set() for i in range(len(g["symbols"]))}
    for a, b in g["bonds"]: nb[a].add(b); nb[b].add(a)
    H = lambda i: sorted(j for j in nb[i] if s[j] == "H"); O = [i for i in nb if s[i] == "O"]; name = {}
    o2 = next(i for i in O if sum(s[j] == "C" for j in nb[i]) == 2); o1 = next(i for i in O if H(i)); o3 = next(i for i in O if i not in (o1, o2)); c1 = next(j for j in nb[o1] if s[j] == "C"); c6 = next(iter(nb[o3]))
    c2 = next(j for j in nb[c1] if s[j] == "C"); c3 = next(j for j in nb[c6] if s[j] == "C"); c4 = next(j for j in nb[c2] if s[j] == "C" and j != c1); c5 = next(j for j in nb[c3] if s[j] == "C" and j != c6)
    name |= {o1: "O1", o2: "O2", o3: "O3", c1: "C1", c2: "C2", c3: "C3", c4: "C4", c5: "C5", c6: "C6", H(o1)[0]: "H1", H(c1)[0]: "H2", H(c1)[1]: "H3", H(c4)[0]: "H4", H(c5)[0]: "H5", H(c6)[0]: "H6"}
    return dict(g, charges=[XIONG[name[i]] for i in range(len(s))])


def plain(job):
    """Uniform insertion, the method the sampler has to agree with."""
    k, seed, T = job; w = widom.widom(sampling.host(db.cif(ZIF8)), guests.model("HMF", k), T, 1_000_000, seed); return w["henry_mol_kg_Pa"]


def model_slope(ex, path, G, T, seed, hyd, exp, exp_err):
    """Every conformer's Henry coefficient in one structure, and the slope they give judged against the measured one. Returns the sites too."""
    K, S = zip(*(sampling.henry(ex, path, g, T, seed + 100_000 * k) for k, g in enumerate(G)))
    return dict(conformers=[{**{q: v for q, v in c.items() if q != "u_ads_K"}, "u_ads_kJ_mol": c["u_ads_K"] * R / 1000} for c in K], converged=all(c["henry_err"] / c["henry_mol_kg_Pa"] < 0.3 for c in K), **judge([(c["henry_mol_kg_Pa"], c["henry_err"]) for c in K], hyd, exp, exp_err, T)), S


def zif8():
    """The second isotherm. The paper gives two routes to the slope, and the gap between them is taken as its uncertainty, which favours the model."""
    h = prov.hashes([*CODE, *(f"config/benchmark.yaml#frameworks/ZIF-8/{k}" for k in ("measured", "fitted", "mixture_points", "conditions")), "config/stages.yaml#s6b_second_isotherm"]); b = next(x for x in prov.cfg("benchmark")["frameworks"] if x["name"] == "ZIF-8"); p = b["mixture_points"]; T = b["conditions"]["T_K"]
    C, Q = np.array(p["c_g_L"]), np.array(p["q_mg_g"]); slope, icpt = np.polyfit(C, C / Q, 1); single, mixed = b["fitted"]["K_L_per_mg"] * 1000 * b["measured"]["q_mg_g"], 1 / icpt; hyd = prov.load("results/hydration.json")["guests"]["HMF"]; n = len(hyd)
    out = dict(framework=ZIF8, T_K=T, experiment_L_kg=single, experiment_from_mixture_points_L_kg=mixed, secant_at_lowest_point_L_kg=float(Q[0] / C[0]), models={}); G = [guests.model("HMF", k) for k in range(n)]
    with prov.exclusive("validate zif8"), ProcessPoolExecutor(7) as ex:
        for i, (label, gs) in enumerate((("this work's charges", G), ("published charges, 10.1002/cssc.201300408", [xiong(g) for g in G]))): out["models"][label], _ = model_slope(ex, db.cif(ZIF8), gs, T, 1_000_000 * i, hyd, single, abs(mixed - single))
        q = np.array(list(ex.map(plain, [(k, 9000 + 100 * k + r, T) for k in range(n) for r in range(7)]))).reshape(n, 7); ours = out["models"]["this work's charges"]["conformers"]
    out["sampler_check"] = [dict(plain_insertion=a, plain_err=e, sampler=c["henry_mol_kg_Pa"], sampler_err=c["henry_err"], sigma_apart=abs(a - c["henry_mol_kg_Pa"]) / math.hypot(e, c["henry_err"])) for (a, e), c in zip(map(sampling.block_mean, q), ours)]
    out["validated"] = all(m["within_tolerance"] and m["converged"] for m in out["models"].values())
    prov.write_record(prov.ROOT / "results/validation_zif8.json", stage="s6b_second_isotherm", command="bin/run.py validate zif8", tool="hmfscreen Widom kernel; PySCF SMD", tool_version=prov.sha256(widom.SRC)[:12], inputs=h, output=out); print(json.dumps(out, indent=1))


def verdict() -> dict:
    """Both isotherms or nothing."""
    a, b = prov.load("results/validation.json")["validated"], prov.load("results/validation_zif8.json")["validated"]; return dict(validated=a and b, nu1000=a, zif8=b)


def main(args):
    if args[:1] == ["zif8"]: return zif8()
    F = [*CODE, "results/node.json", "config/benchmark.yaml#frameworks/NU-1000/fitted", "config/benchmark.yaml#frameworks/NU-1000/conditions", "config/stages.yaml#s6_force_field", "src/hmfscreen/raspa.py"]
    h = prov.hashes(F); b = next(x for x in prov.cfg("benchmark")["frameworks"] if x["coreid"] == NU1000); T, b = b["conditions"]["T_K"], b["fitted"]
    if prov.sha256(node.OUT) != prov.load("results/node.json")["cif_sha256"]: raise prov.StaleRecord("the as-measured CIF is not the recorded one")
    exp = b["K_per_M"] * b["q_max_mg_g"] / prov.load("results/guests.json")["HMF"]["mw"]; exp_err = exp * math.hypot(b["K_se"] / b["K_per_M"], b["q_max_se"] / b["q_max_mg_g"])
    hyd = prov.load("results/hydration.json")["guests"]["HMF"]; n = len(hyd)
    out = dict(framework=NU1000, T_K=T, experiment_L_kg=exp, experiment_err=exp_err, structures={}); G = [guests.model("HMF", k) for k in range(n)]
    with prov.exclusive("validate"), ProcessPoolExecutor(7) as ex:
        ref = [(g, ex.submit(raspa.widom, ZIF8, m, g, cycles=300, T=T, keep=f"results/raw/validate/zif8_{g}.data.gz"), ex.submit(kernel, ZIF8, m, T)) for g, m in (("water", raspa.spce()), ("hmf", G[0]))]
        for i, (s, p) in enumerate(STRUCTURES.items()): out["structures"][s], sites = model_slope(ex, p(), G, T, 1_000_000 * i, hyd, exp, exp_err)
        q = np.array(list(ex.map(longer_cutoff, [(STRUCTURES["as_measured"](), G[k], sites[k], 5_000_000 + 1000 * k + 2 * r, T) for k in range(n) for r in range(7)]))).reshape(n, 7, 2).sum(1); ref = {g: dict(raspa=x.result(), kernel=y.result()) for g, x, y in ref}
    m = out["structures"]["as_measured"]; out["cutoff_check"] = dict(cutoff_A=14.0, log10_change_by_conformer=np.log10(q[:, 1] / q[:, 0]).tolist())
    out["raspa_cross_check"] = {g: dict(framework=ZIF8, **v, sigma_apart=abs(v["raspa"]["henry_mol_kg_Pa"] - v["kernel"]["henry_mol_kg_Pa"]) / math.hypot(v["raspa"]["henry_err"], v["kernel"]["henry_err"])) for g, v in ref.items()}
    out["validated"] = bool(m["within_tolerance"] and m["converged"]); out["domain"] = "frameworks whose metals HMF cannot touch in the database structure" if out["validated"] and not out["structures"]["database"]["within_tolerance"] else None
    prov.write_record(prov.ROOT / "results/validation.json", stage="s6_force_field", command="bin/run.py validate", tool="hmfscreen Widom kernel, checked against RASPA2; PySCF SMD", tool_version=f"{prov.sha256(widom.SRC)[:12]}; RASPA {ref['water']['raspa'].get('version')}", inputs=h, output=out)
    print(json.dumps(out, indent=1))
