"""NU-1000 as it was measured: the database's copy has lost the node's water and hydroxide.

Every heavy atom comes from the original crystal structure (COD 7230579, 10.1039/C8CE00455B).
The node's protons do not appear in it. They follow the published node formula,
[Zr6(mu3-O)4(mu3-OH)4(OH)4(OH2)4]8+ (10.1021/jz501899j), and their positions are relaxed
with GFN2-xTB on a formate-capped node with every other atom held at its crystal position.
Each way of sharing OH and OH2 between the terminal sites is tried and the energies kept.
"""
from __future__ import annotations
import itertools, json, os, re, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.io import read, write
from . import db, prov
from .framework import read_p1

COD = prov.ROOT / "data/benchmark_cif/COD_7230579_NU-1000.cif"
OUT = prov.ROOT / "data/benchmark_cif/NU-1000_as_measured.cif"
XTB = prov.ROOT / "opt/xtb-6.8.0"
OH, CH, STARTS = 0.97, 1.09, 3


def unit(v): return v / np.linalg.norm(v)


def one_node(a):
    """The node around one Zr6 cluster, unwrapped: Zr, mu3-O, terminal O (paired by Zr), carboxylates with the capping direction."""
    s = np.array(a.get_chemical_symbols()); zr = np.flatnonzero(s == "Zr"); o = np.flatnonzero(s == "O"); c = np.flatnonzero(s == "C")
    vec = lambda i, js: a.get_distances(i, js, mic=True, vector=True); X = {int(zr[0]): a.positions[zr[0]]}
    for j, v in zip(zr, vec(zr[0], zr)):
        if 0 < np.linalg.norm(v) < 5.5: X[int(j)] = X[int(zr[0])] + v
    Z = [i for i in X if s[i] == "Zr"]; assert len(Z) == 6, len(Z)
    bonds = {}
    for i in Z:
        for j, v in zip(o, vec(i, o)):
            if np.linalg.norm(v) < 2.6: X.setdefault(int(j), X[i] + v); bonds.setdefault(int(j), []).append(i)
    mu3 = [j for j, z in bonds.items() if len(z) == 3]; one = [j for j, z in bonds.items() if len(z) == 1]; carb, term = {}, []
    for j in one:
        k = [(int(m), v) for m, v in zip(c, vec(j, c)) if np.linalg.norm(v) < 1.5]
        if k: X.setdefault(k[0][0], X[j] + k[0][1]); carb.setdefault(k[0][0], []).append(j)
        else: term.append(j)
    cap = {m: unit(next(v for n, v in zip(c, vec(m, c)) if 0 < np.linalg.norm(v) < 1.7)) for m in carb}
    pairs = {}
    for j in term: pairs.setdefault(bonds[j][0], []).append(j)
    assert len(mu3) == 8 and len(term) == 8 and len(carb) == 8 and all(len(p) == 2 for p in pairs.values()), (len(mu3), len(term), len(carb))
    return X, Z, mu3, list(pairs.items()), carb, cap, bonds


def tetrahedra(X, mu3):
    """The two ways of protonating every other corner of the mu3-O cube."""
    P = np.array([X[j] for j in mu3]); d = np.linalg.norm(P[:, None] - P[None], axis=2); edge = np.sort(d[0])[1:4].max() + 0.3
    first = [mu3[0]] + [m for k, m in enumerate(mu3) if k and edge < d[0, k] < 1.3 * edge]
    ok = [c for c in itertools.combinations(range(8), 4) if min(d[i, j] for i, j in itertools.combinations(c, 2)) > edge]
    assert len(ok) == 2, len(ok); return [[mu3[i] for i in c] for c in ok]


def protons(X, prot, waters, hydroxyls, bonds, rng):
    """Starting positions: mu3-H along the outward axis, terminal H at the tetrahedral angle with a random torsion."""
    H = []
    for j in prot: H.append((j, X[j] + OH * unit(X[j] - np.mean([X[z] for z in bonds[j]], 0))))
    for j, n in [(j, 1) for j in hydroxyls] + [(j, 2) for j in waters]:
        ax = unit(X[j] - X[bonds[j][0]]); u = unit(np.cross(ax, rng.normal(size=3))); v = np.cross(ax, u); t = rng.uniform(0, 2 * np.pi)
        for k in range(n):
            p = t + k * np.radians(120); H.append((j, X[j] + OH * (np.cos(np.radians(70.5)) * ax + np.sin(np.radians(70.5)) * (np.cos(p) * u + np.sin(p) * v))))
    return H


def energy(txt) -> float: return float(re.findall(r"TOTAL ENERGY\s+(-?[\d.]+)", txt)[-1])


def relax(job):
    sym, xyz, nfix = job
    with tempfile.TemporaryDirectory() as t:
        write(f"{t}/n.xyz", Atoms(sym, xyz)); Path(t, "x.inp").write_text(f"$fix\n   atoms: 1-{nfix}\n$end\n")
        r = subprocess.run([str(XTB / "bin/xtb"), "n.xyz", "--opt", "normal", "--gfn", "2", "--chrg", "0", "--input", "x.inp"], cwd=t, capture_output=True, text=True,
                           env=dict(os.environ, XTBPATH=str(XTB / "share/xtb"), OMP_NUM_THREADS="1", OMP_STACKSIZE="1G"))
        if "GEOMETRY OPTIMIZATION CONVERGED" not in r.stdout or not Path(t, "xtbopt.xyz").exists(): return None
        return energy(r.stdout), read(f"{t}/xtbopt.xyz").positions, r.stdout


def main(args):
    h = prov.hashes([str(COD.relative_to(prov.ROOT)), "src/hmfscreen/node.py"]); a = read(COD); a.wrap()
    d = read_p1(prov.ROOT / db.cif("2019[Zr][csq]3[ASR]1")); s = np.array(a.get_chemical_symbols()); near = []
    for z in ("Zr", "O", "C"):      # the database copy against the original, atom by atom
        A, B = a.positions[s == z], d.positions[np.array(d.get_chemical_symbols()) == z]; f = (B[:, None] - A[None]) @ np.linalg.inv(a.cell[:]); f -= np.round(f); near.append(np.linalg.norm(f @ a.cell[:], axis=2).min(1).max())
    X, Z, mu3, pairs, carb, cap, bonds = one_node(a); heavy = Z + mu3 + [j for _, p in pairs for j in p] + [j for m, os_ in carb.items() for j in (m, *os_)]
    base_s = [str(s[j]) for j in heavy] + ["H"] * len(carb); base_x = [X[j] for j in heavy] + [X[m] + CH * v for m, v in cap.items()]; jobs, meta = [], []; rng = np.random.default_rng(0)
    for t, prot in enumerate(tetrahedra(X, mu3)):
        for pick in itertools.product((0, 1), repeat=4):
            wat = [p[k] for (_, p), k in zip(pairs, pick)]; hyd = [p[1 - k] for (_, p), k in zip(pairs, pick)]
            for _ in range(STARTS):
                H = protons(X, prot, wat, hyd, bonds, rng); jobs.append((base_s + ["H"] * 16, np.vstack(base_x + [x for _, x in H]), len(base_s))); meta.append(dict(mu3_set=t, water_on=pick, on=[int(j) for j, _ in H]))
    print(len(jobs), "proton arrangements", file=sys.stderr, flush=True)
    with prov.exclusive("node"), ThreadPoolExecutor(8) as ex: res = list(ex.map(relax, jobs))
    ok = sorted((r[0], i) for i, r in enumerate(res) if r); E0, best = ok[0]
    H = res[best][1][len(base_s):]; full = a.copy(); R = np.array([[-0.5, -np.sqrt(3) / 2, 0], [np.sqrt(3) / 2, -0.5, 0], [0, 0, 1]])
    for k in range(3): full += Atoms("H" * 16, H @ np.linalg.matrix_power(R, k).T)          # the 3-fold axis through the origin carries one node onto the others
    full.wrap(); D = full.get_all_distances(mic=True); n = len(a); new = D[n:]; new[np.arange(48), n + np.arange(48)] = 9
    bond = np.sort(new, axis=1)[:, :2]; assert (bond[:, 0] < 1.05).all() and (bond[:, 1] > 1.35).all(), bond
    
    with tempfile.TemporaryDirectory() as tmp: p = Path(tmp, "nu1000.cif"); p.write_text(db.cif_text(full)); q, ver = pacman(p)
    OUT.write_text(db.cif_text(full, q, "NU-1000_as_measured"))
    raw = prov.keep_raw(prov.ROOT / "results/raw/node/best.out.gz", res[best][2])
    prov.write_record(prov.ROOT / "results/node.json", stage="s6_force_field", command="bin/run.py node", tool="GFN2-xTB; PACMAN-charge (DDEC6)", tool_version=f"6.8.0; {ver}", inputs=h,
        output=dict(raw=raw, best_energy_Eh=E0, cif=str(OUT.relative_to(prov.ROOT)), cif_sha256=prov.sha256(OUT), formula=full.get_chemical_formula(), atoms=len(full), database_atoms=len(d), database_vs_original_max_A=float(max(near)),
                    added_oxygens=24, added_protons=48, arrangements=len(jobs), converged=len(ok), chosen=meta[best], net_charge_before_neutralising=float(np.sum(q)),
                    energies_kcal=[dict(kcal=(e - E0) * 627.509474, **{k: meta[i][k] for k in ("mu3_set", "water_on")}) for e, i in ok]))
    print(json.dumps(dict(atoms=len(full), formula=full.get_chemical_formula(), max_shift=float(max(near)), converged=f"{len(ok)}/{len(jobs)}", spread_kcal=[round((e - E0) * 627.509474, 1) for e, _ in ok[:8]], net=float(np.sum(q)))))


def pacman(cif):
    """PACMAN-DDEC6 charges, the scheme the database's own charges use."""
    code = "import sys, json\nfrom importlib.metadata import version\nfrom PACMANCharge import pmcharge\npmcharge.predict(cif_file=sys.argv[1], charge_type='DDEC6', digits=10, atom_type=True, neutral=True, keep_connect=False)\nprint('VERSION', version('PACMAN-charge'))"
    r = subprocess.run([str(prov.ROOT / "opt/venv-pacman/bin/python"), "-c", code, str(cif)], capture_output=True, text=True); out = cif.with_name(cif.stem + "_pacman.cif")
    if not out.exists(): raise RuntimeError(r.stderr[-400:])
    return np.array(read_p1(out).info["q"], float), re.search(r"VERSION (\S+)", r.stdout)[1]

