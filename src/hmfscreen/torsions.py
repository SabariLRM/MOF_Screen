"""Stage 6a: may HMF be treated as rigid? Barriers to turning its three single bonds.

Relaxed GFN2-xTB scans in 15 degree steps, with M05-2X/6-31G* energies at the top and bottom of each.
The model uses HMF as three rigid conformers weighted by their energies (guests.py, validate.py).
"""
from __future__ import annotations
import json, re, subprocess, tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from . import prov

XTB = prov.ROOT / "opt/xtb-6.8.0/bin/xtb"
BONDS = {"ring to aldehyde": (2, 3, 5, 6), "ring to hydroxymethyl": (2, 1, 7, 8), "hydroxymethyl to hydroxyl": (1, 7, 8, 14)}          # atoms of results/guests.json


def angle(X, a, b, c, d) -> float:
    u = (X[c] - X[b]) / np.linalg.norm(X[c] - X[b]); v, w = X[a] - X[b], X[d] - X[c]; v, w = v - (v @ u) * u, w - (w @ u) * u; return float(np.degrees(np.arctan2(np.cross(u, v) @ w, v @ w)))


def scan(job) -> tuple:
    """Angles, xTB energies in hartree and geometries along one full turn."""
    sym, X, t = job; X = np.array(X); start = angle(X, *t)
    with tempfile.TemporaryDirectory() as d:
        d = Path(d); (d / "m.xyz").write_text(f"{len(sym)}\n\n" + "\n".join(f"{s} {x:.8f} {y:.8f} {z:.8f}" for s, (x, y, z) in zip(sym, X)))
        (d / "scan.inp").write_text(f"$constrain\n  force constant=1.0\n  dihedral: {','.join(str(i + 1) for i in t)},{start:.4f}\n$scan\n  1: {start:.4f},{start + 360:.4f},25\n$end\n")
        subprocess.run([str(XTB), "m.xyz", "--opt", "tight", "--input", "scan.inp", "--gfn", "2", "--parallel", "1"], cwd=d, capture_output=True, text=True, check=True); L = (d / "xtbscan.log").read_text().splitlines()
    n = len(sym) + 2; F = [L[i:i + n] for i in range(0, len(L), n)]; return start, [float(re.search(r"energy:\s*(-?\d+\.\d+)", f[1])[1]) for f in F], [[[float(v) for v in l.split()[1:4]] for l in f[2:]] for f in F]


def energy(job) -> float:
    from pyscf import dft, gto, lib
    lib.num_threads(1); sym, X = job; m = dft.RKS(gto.M(atom=[(s, tuple(x)) for s, x in zip(sym, X)], basis="6-31g*", verbose=0), xc="m052x"); m.kernel()
    if not m.converged: raise RuntimeError("SCF not converged")
    return float(m.e_tot)


def main(args):
    import pyscf
    h = prov.hashes(["results/guests.json", "src/hmfscreen/torsions.py"]); g = prov.load("results/guests.json")["HMF"]; s = g["symbols"]; X = g["conformers"][0]["xyz"]; out = {}; kT = 8.314462618e-3 * 298.15
    with ProcessPoolExecutor(6) as ex:
        S = dict(zip(BONDS, ex.map(scan, [(s, X, t) for t in BONDS.values()]))); ends = [(n, int(f(S[n][1]))) for n in BONDS for f in (np.argmin, np.argmax)]; E = dict(zip(ends, ex.map(energy, [(s, S[n][2][i]) for n, i in ends])))
    for n, (a, e, _) in S.items():
        lo, hi = int(np.argmin(e)), int(np.argmax(e)); top = (E[n, hi] - E[n, lo]) * 2625.4996
        out[n] = dict(angles_deg=[round(a + 15 * k, 1) for k in range(len(e))], xtb_kJ_mol=((np.array(e) - min(e)) * 2625.4996).round(2).tolist(), barrier_xtb_kJ_mol=float((max(e) - min(e)) * 2625.4996), barrier_dft_kJ_mol=top, barrier_in_kT=top / kT, rigid=bool(top / kT > 10))
    prov.write_record(prov.ROOT / "results/torsions.json", stage="s6a_rigid_guest", command="bin/run.py torsions", tool="xtb GFN2; PySCF M05-2X/6-31G* at the scan's ends", tool_version=f"xtb 6.8.0; PySCF {pyscf.__version__}", inputs=h, output=out); print(json.dumps({n: {k: v for k, v in x.items() if "barrier" in k or k == "rigid"} for n, x in out.items()}, indent=1))
