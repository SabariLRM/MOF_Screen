"""Stages 6c and 6d: can the machine-learned potential UMA do what the classical model could not?

bin/run.py ml isotherms     the two measured isotherms, judged as the classical model is
bin/run.py ml geometries    HMF, levulinic acid and water relaxed by UMA in rigid ZIF-8 and UiO-66
bin/run.py ml cp2k          PBE-D3(BJ) energies at those geometries; about an hour and a half, resumes where it stopped
bin/run.py ml dft           UMA and the classical model against those energies

Only the host-guest energy is exchanged. The rigid dry pore, the HMF conformers, their hydration energies,
the slope formula and the pass mark are those of stage 6 (validate.py). The zero of the interaction is the
energy of the same atoms with every link between framework and guest cut, because UMA's energies from
separate runs do not add up (bin/uma_run.py). What the usual three separate runs would give is reported beside it.

UMA is too slow for hundreds of thousands of placements. sampling.py picks some with known odds from the classical
model, half of them at three times the temperature, and the weights remove the classical model from the average.
"""
from __future__ import annotations
import functools, json, math, os, subprocess, tempfile, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from . import db, dft, guests, node, prov, raspa, sampling, validate, widom
from .framework import Framework
from .validate import R

PY, RUN, CP2K = prov.ROOT / "opt/venv-uma/bin/python", prov.ROOT / "bin/uma_run.py", "/opt/homebrew/bin/cp2k"
KJ = 96.48533212                          # kJ/mol per eV
BLOCKS, PICKS = 10, {"ZIF-8": 40, "NU-1000": 30}     # independent blocks per conformer and UMA energies per block
HOSTS = {"ZIF-8": validate.ZIF8, "UiO-66": "2015[Zr][fcu]3[ASR]1"}
GUESTS, THREADS = ("HMF", "levulinic_acid", "water"), 8
CODE = ["config/uma.yaml", "bin/uma_run.py", "results/guests.json", *(f"src/hmfscreen/{m}" for m in ("ml.py", "sampling.py", "sampling.c", "widom.py", "widom.c"))]


@functools.lru_cache
def weights() -> str:
    """The weights file, refused unless it is the one recorded in config/uma.yaml."""
    c = prov.cfg("uma"); p = prov.ROOT / c["weights"]
    if prov.sha256(p) != c["sha256"]: raise prov.StaleRecord(f"{p.name} is not the recorded file")
    return str(p)


def uma(symbols, cell, positions, device="mps", **job) -> dict:
    """Energies in kJ/mol for each set of positions; bin/uma_run.py lists the other options."""
    with tempfile.TemporaryDirectory(prefix="uma_") as t:
        a, b = Path(t, "job.npz"), Path(t, "out.npz"); np.savez(a, weights=weights(), task=prov.cfg("uma")["task"], device=device, symbols=np.array([str(s) for s in symbols]), cell=np.array(cell, float), positions=np.array(positions, float), **{"forces": False, **job})
        r = subprocess.run([str(PY), str(RUN), str(a), str(b)], stderr=subprocess.PIPE, text=True)
        if r.returncode: raise RuntimeError(r.stderr[-2000:])
        z = np.load(b); return {k.removesuffix("_eV"): z[k] * KJ if k.endswith("_eV") else z[k] for k in z.files}


def is_guest(nh, ng) -> np.ndarray: return np.r_[np.zeros(nh, bool), np.ones(ng, bool)]


def kish(x) -> float: return float(x.sum() ** 2 / (x ** 2).sum())


def one_isotherm(ex, name, path, T, exp, exp_err, seed) -> tuple:
    """The aqueous slope of one framework with UMA energies, judged exactly as the classical one is, and every energy behind it."""
    f, h = Framework(prov.ROOT / path), sampling.host(path); hyd = prov.load("results/hydration.json")["guests"]["HMF"]; G = [guests.model("HMF", k) for k in range(len(hyd))]; B, m, ng, RT = [], PICKS[name], len(G[0]["symbols"]), R * T / 1000
    for k, g in enumerate(G):
        s = sampling.find_sites(ex, path, g, T, seed + 100_000 * k); B += ex.map(sampling.block, [(path, g, s, T, 100_000, m, seed + 100_000 * k + 10_000 + 2 * i) for i in range(BLOCKS)])
    X = np.concatenate([b["xyz"] for b in B]); sym = [*f.sym, *G[0]["symbols"]]; first = np.arange(len(G)) * BLOCKS * m; print(name, "sites found,", len(X), "energies to do", flush=True)
    z = uma(sym, f.cell, np.concatenate([np.broadcast_to(f.atoms.positions, (len(X), f.n, 3)), X], 1), guest=is_guest(f.n, ng), apart_at=first)
    alone = uma(f.sym, f.cell, [f.atoms.positions])["energy"][0] + uma(G[0]["symbols"], f.cell, X[first])["energy"]; C, raw = [], []; c = sampling.unit(h, T)
    for k in range(len(G)):
        S = slice(first[k], first[k] + BLOCKS * m); e = z["energy"][S] - z["apart"][k]; cl, w = (np.concatenate([b[q] for b in B[k * BLOCKS:(k + 1) * BLOCKS]]) for q in ("u", "weight")); cl = cl * R / 1000; b = w * np.exp(-e / RT); d = e - cl
        K, err = sampling.block_mean(b.reshape(BLOCKS, m).mean(1)); Kc, ec = sampling.block_mean([x["mean"] for x in B[k * BLOCKS:(k + 1) * BLOCKS]])
        C.append(dict(henry_mol_kg_Pa=K * c, henry_err=err * c, energies=len(e), effective_samples=kish(b), u_ads_kJ_mol=float((b * e).sum() / b.sum()), lowest_kJ_mol=float(e.min()), classical=dict(henry_mol_kg_Pa=Kc * c, henry_err=ec * c, lowest_kJ_mol=float(cl.min())),
                      uma_minus_classical_kJ_mol=dict(mean=float(d.mean()), sd=float(d.std(ddof=1)), correlation=float(np.corrcoef(e, cl)[0, 1])), zero_minus_separate_runs_kJ_mol=float(z["apart"][k] - alone[k])))
        raw.append(dict(uma_kJ_mol=e.round(4).tolist(), classical_kJ_mol=cl.round(4).tolist(), weight=w.tolist(), guest_xyz=X[S].round(5).tolist()))
    J = lambda sep: validate.judge([[x * math.exp(-sep * q["zero_minus_separate_runs_kJ_mol"] / RT) for x in (q["henry_mol_kg_Pa"], q["henry_err"])] for q in C], hyd, exp, exp_err, T); other = J(1)
    return dict(path=path, atoms=len(sym), T_K=T, experiment_L_kg=exp, experiment_err=exp_err, conformers=C, converged=all(q["henry_err"] / q["henry_mol_kg_Pa"] < 0.3 for q in C), **J(0), with_separate_runs_as_zero={q: other[q] for q in ("model_L_kg", "log10_model_over_experiment", "within_tolerance")}), raw


def beyond_reach(ex, name, path, T, out, raw, n=3):
    """Does UMA hold HMF where the classical model, and so the sampling, would hardly look? The best placement of each conformer is relaxed
    as a flexible molecule, and the classical energy of where it ends up is compared with the lowest one sampled."""
    f, h = Framework(prov.ROOT / path), sampling.host(path); s = guests.model("HMF")["symbols"]; P = [np.vstack([f.atoms.positions, r["guest_xyz"][int(np.argmin(r["uma_kJ_mol"]))]]) for r in raw[:n]]; g = is_guest(f.n, len(s))
    z = uma([*f.sym, *s], f.cell, P, relax=g, guest=g, fmax=0.05, steps=60); rows = []
    for k, x in enumerate(z["positions"]):
        x = x[g]; m = dict(guests.model("HMF", k), xyz=x.tolist()); u = float(h.energy(m, x.mean(0)[None], np.eye(3)[None])[0]) * R / 1000
        rows.append(dict(conformer=k, uma_kJ_mol=float(z["energy"][k] - z["apart"][k]), lowest_sampled_kJ_mol=out["conformers"][k]["lowest_kJ_mol"], classical_there_kJ_mol=u if math.isfinite(u) else None, classical_lowest_sampled_kJ_mol=out["conformers"][k]["classical"]["lowest_kJ_mol"], largest_force_eV_A=float(z["fmax_eV_A"][k]), steps=int(z["steps"][k])))
    return rows


def isotherms():
    h = prov.hashes([*CODE, "src/hmfscreen/validate.py", "results/hydration.json", "results/validation.json", "results/validation_zif8.json", "config/thresholds.yaml#smd_error", "config/stages.yaml#s6c_ml_isotherms"]); a, b = prov.load("results/validation.json"), prov.load("results/validation_zif8.json"); out, raw = {}, {}
    jobs = [("ZIF-8", db.cif(validate.ZIF8), b["T_K"], b["experiment_L_kg"], abs(b["experiment_from_mixture_points_L_kg"] - b["experiment_L_kg"])), ("NU-1000", validate.STRUCTURES["as_measured"](), a["T_K"], a["experiment_L_kg"], a["experiment_err"])]
    with prov.exclusive("ml isotherms"), ProcessPoolExecutor(7) as ex:
        for i, j in enumerate(jobs):
            t = time.time(); out[j[0]], raw[j[0]] = one_isotherm(ex, *j, seed=10_000_000 * (i + 1)); out[j[0]]["beyond_reach"] = beyond_reach(ex, *j[:3], out[j[0]], raw[j[0]]); print(j[0], round(time.time() - t), "s", json.dumps({k: v for k, v in out[j[0]].items() if k != "conformers"}), flush=True)
    out = dict(frameworks=out, validated=all(x["within_tolerance"] and x["converged"] for x in out.values()), raw=prov.keep_raw(prov.ROOT / "results/raw/ml/isotherms.json.gz", json.dumps(raw)))
    prov.write_record(prov.ROOT / "results/ml_isotherms.json", stage="s6c_ml_isotherms", command="bin/run.py ml isotherms", tool="UMA uma-s-1p2p1, task odac, on the hmfscreen sampler; PySCF SMD", tool_version=f"{prov.cfg('uma')['package']}; weights {prov.cfg('uma')['sha256'][:12]}", inputs=h, output=out); print(json.dumps(out, indent=1))


GEOM = prov.ROOT / "results/ml_geometries.json"
SYSTEMS = [(a, b) for a in HOSTS for b in GUESTS]


def shapes(name) -> list: return [raspa.spce()] if name == "water" else [guests.model(name, k) for k in range(len(json.loads((prov.ROOT / "results/guests.json").read_text())["output"][name]["conformers"]))]


def geometries():
    """Each guest starts from the best of all its conformers' classical placements and is relaxed by UMA, as a flexible molecule, in the rigid framework of the database."""
    h = prov.hashes(CODE); out = {}
    with prov.exclusive("ml geometries"), ProcessPoolExecutor(7) as ex:
        for i, (a, b) in enumerate(SYSTEMS):
            path = db.cif(HOSTS[a]); f = Framework(prov.ROOT / path); best = (np.inf, None, None)
            for k, m in enumerate(shapes(b)):
                P, Q, u, _ = sampling.pool(sampling.host(path), m, sampling.find_sites(ex, path, m, 298.0, 1_000_000 * i + 10_000 * k, n=200_000), 50_000, 7); j = int(u.argmin()); x = np.array(m["xyz"], float)
                if u[j] < best[0]: best = (u[j], P[j] + (x - x.mean(0)) @ Q[j].T, k)
            sym = [*map(str, f.sym), *shapes(b)[0]["symbols"]]; g = is_guest(f.n, len(sym) - f.n); z = uma(sym, f.cell, [np.vstack([f.atoms.positions, best[1]])], relax=g, guest=g, fmax=0.02, steps=200)
            out[f"{a} {b}"] = dict(host=HOSTS[a], guest=b, conformer=best[2], symbols=sym, cell=np.round(f.atoms.cell.cellpar(), 6).tolist(), n_host=f.n, xyz=np.round(z["positions"][0], 5).tolist(), largest_force_eV_A=float(z["fmax_eV_A"][0]), steps=int(z["steps"][0])); print(a, b, "conformer", best[2], out[f"{a} {b}"]["steps"], "steps, largest force", round(out[f"{a} {b}"]["largest_force_eV_A"], 3), flush=True)
    prov.write_record(GEOM, stage="s6d_ml_against_dft", command="bin/run.py ml geometries", tool="UMA uma-s-1p2p1, task odac; LBFGS of ASE, framework fixed", tool_version=prov.cfg("uma")["package"], inputs=h, output=out)


def cp2k_jobs(G) -> dict:
    """Input text of every single point. A counterpoise-corrected interaction energy needs the complex, and each half in the basis of both;
    each half in its own basis then gives the size of the correction."""
    J = {}
    for n, x in G.items():
        s, X, g, tag = x["symbols"], np.array(x["xyz"]), is_guest(x["n_host"], len(x["symbols"]) - x["n_host"]), n.replace(" ", "_"); one = lambda t, keep, ghost: J.setdefault(t, dft.cp2k(t, [a for a, k in zip(s, keep) if k], X[keep], x["cell"], "ENERGY", ghost[keep])); every, none = np.ones(len(s), bool), np.zeros(len(s), bool)
        one(f"{tag}_complex", every, none); one(f"{tag}_host_full_basis", every, g); one(f"{tag}_guest_full_basis", every, ~g); one(f"{tag}_guest", g, none); one(f"{n.split()[0]}_host", ~g, none)
    return J


def cp2k_run():
    """Runs whatever has no converged output for its present input, one at a time."""
    J = cp2k_jobs(prov.load(GEOM.relative_to(prov.ROOT))); d = prov.ROOT / "dft/compare"; d.mkdir(parents=True, exist_ok=True)
    with prov.exclusive("ml cp2k"):
        for n, (t, txt) in enumerate(J.items(), 1):
            i, o = d / f"{t}.inp", d / f"{t}.out"
            if i.exists() and i.read_text() == txt and o.exists() and dft.parse(o.read_text(errors="replace"))["converged"]: print(t, "done before", flush=True); continue
            o.unlink(missing_ok=True); i.write_text(txt); a = time.time(); r = subprocess.run([CP2K, "-i", i.name, "-o", o.name], cwd=d, env={**os.environ, "OMP_NUM_THREADS": str(THREADS)}, capture_output=True, text=True); q = dft.parse(o.read_text(errors="replace")) if o.exists() else {}
            for x in d.glob(f"{t}-RESTART.wfn*"): x.unlink()
            if q.get("converged") and (q["ranks"], q["threads"]) != (1, THREADS): raise RuntimeError(f"asked for 1 rank and {THREADS} threads, got {q['ranks']} and {q['threads']}")
            print(f"{n}/{len(J)} {t}: {round(time.time() - a)} s, exit {r.returncode}, {q}", flush=True)


def out_of_reach() -> dict:
    """UMA's energy for a guest in the middle of NU-1000's wide pore, against the usual zero of three separate runs."""
    from scipy.spatial import cKDTree
    f = Framework(prov.ROOT / validate.STRUCTURES["as_measured"]()); h = np.array(f.cell); X = f.atoms.positions; im = np.array([[a, b, c] for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]) @ h; tree = cKDTree((X[None] + im[:, None]).reshape(-1, 3))
    g = np.stack(np.meshgrid(*[np.arange(n) / n for n in (60, 60, 24)], indexing="ij"), -1).reshape(-1, 3) @ h; c = g[tree.query(g)[0].argmax()]; host = uma(f.sym, h, [X])["energy"][0]; out = {}
    for b in GUESTS:
        m = shapes(b)[0]; x = np.array(m["xyz"], float); x = x - x.mean(0) + c; z = uma([*f.sym, *m["symbols"]], h, [np.vstack([X, x])], guest=is_guest(f.n, len(x)))
        out[b] = dict(nearest_framework_atom_A=float(tree.query(x)[0].min()), separate_runs_kJ_mol=float(z["energy"][0] - host - uma(m["symbols"], h, [x])["energy"][0]), links_cut_kJ_mol=float(z["energy"][0] - z["apart"][0]))
    return out


def against_dft():
    h = prov.hashes([*CODE, "results/ml_geometries.json", "results/node.json", "src/hmfscreen/dft.py", "config/thresholds.yaml#ml_energy_error", "config/stages.yaml#s6d_ml_against_dft"]); G = prov.load("results/ml_geometries.json"); J = cp2k_jobs(G); d = prov.ROOT / "dft/compare"; runs, rows = {}, []; limit = prov.threshold("ml_energy_error")["value_kJ_mol"]
    for t, txt in J.items():
        if not (d / f"{t}.out").exists() or (d / f"{t}.inp").read_text() != txt: runs[t] = dict(energy_Eh=None, converged=False, reason="not run"); continue
        o = (d / f"{t}.out").read_text(errors="replace"); runs[t] = dict(dft.parse(o), input_sha256=prov.sha256(d / f"{t}.inp"), raw=prov.keep_raw(prov.ROOT / f"results/raw/ml/cp2k/{t}.out.gz", o))
    with prov.exclusive("ml dft"):
        for n, x in G.items():
            s, X = x["symbols"], np.array(x["xyz"]); g = is_guest(x["n_host"], len(s) - x["n_host"]); cell = Framework(prov.ROOT / db.cif(x["host"])).cell; z = uma(s, cell, [X], guest=g); part = lambda k: uma([a for a, q in zip(s, k) if q], cell, [X[k]])["energy"][0]
            m = dict(shapes(x["guest"])[x["conformer"]], xyz=X[g].tolist()); T = n.replace(" ", "_"); E = {k: runs[t]["energy_Eh"] for k, t in dict(ab=f"{T}_complex", a=f"{T}_host_full_basis", b=f"{T}_guest_full_basis", b0=f"{T}_guest", a0=f"{n.split()[0]}_host").items()}; D = {k: runs[t].get("dispersion_Eh") for k, t in dict(ab=f"{T}_complex", a=f"{T}_host_full_basis", b=f"{T}_guest_full_basis").items()}; have = all(E[k] is not None for k in ("ab", "a", "b"))
            rows.append(dict(name=n, dft_kJ_mol=(E["ab"] - E["a"] - E["b"]) * dft.EH if have else None, dft_dispersion_part_kJ_mol=(D["ab"] - D["a"] - D["b"]) * dft.EH if have else None, dft_basis_set_error_kJ_mol=(E["a"] + E["b"] - E["a0"] - E["b0"]) * dft.EH if have and None not in (E["a0"], E["b0"]) else None,
                             uma_kJ_mol=float(z["energy"][0] - z["apart"][0]), uma_separate_runs_kJ_mol=float(z["energy"][0] - part(~g) - part(g)), classical_kJ_mol=float(sampling.host(db.cif(x["host"])).energy(m, X[g].mean(0)[None], np.eye(3)[None])[0]) * R / 1000)); print(rows[-1], flush=True)
        reach = out_of_reach()
    ok = [r for r in rows if r["dft_kJ_mol"] is not None]; rms = lambda k: float(np.sqrt(np.mean([(r[k] - r["dft_kJ_mol"]) ** 2 for r in ok]))) if len(ok) == len(rows) else None; E = {k: rms(k) for k in ("uma_kJ_mol", "uma_separate_runs_kJ_mol", "classical_kJ_mol")}
    far = {k: max(abs(r[k]) for r in reach.values()) for k in ("links_cut_kJ_mol", "separate_runs_kJ_mol")}; good = lambda e, f: None if E[e] is None else bool(E[e] <= limit and far[f] <= limit)
    out = dict(rows=rows, runs=runs, rms_difference_kJ_mol=E, limit_kJ_mol=limit, out_of_reach=reach, agrees=dict(usual_recipe=good("uma_separate_runs_kJ_mol", "separate_runs_kJ_mol"), links_cut=good("uma_kJ_mol", "links_cut_kJ_mol")), what="Interaction energies at one geometry each: the guest relaxed by UMA in a rigid framework. They are not binding energies, which need three relaxed structures, and hold no hydration.")
    prov.write_record(prov.ROOT / "results/ml_dft.json", stage="s6d_ml_against_dft", command="bin/run.py ml dft", tool="CP2K PBE-D3(BJ)/DZVP-MOLOPT-SR-GTH, 500 Ry, counterpoise-corrected; UMA uma-s-1p2p1, task odac", tool_version=f"CP2K {next((r['version'] for r in runs.values() if r.get('version')), 'not run')}; {prov.cfg('uma')['package']}", inputs=h, output=out); print(json.dumps({k: v for k, v in out.items() if k != "runs"}, indent=1))


def main(args):
    {"isotherms": isotherms, "geometries": geometries, "cp2k": cp2k_run, "dft": against_dft}[args[0]]()
