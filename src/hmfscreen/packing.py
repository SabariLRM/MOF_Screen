"""Stage 4: how much HMF fits? Two figures from structure alone, no energies.

Packed: HMF molecules placed one after another at random, no two atoms closer than the sum
of their Bondi radii. At least this many fit. It depends on both the framework and HMF.
Filled: the pore volume at the density of liquid HMF, the most a framework could hold. It
depends on HMF only through a constant, so it is a capacity test.
Neither predicts uptake from water: NU-1000 takes up 240 mg/g where 800 would fit.
"""
from __future__ import annotations
import ctypes, json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from . import db, prov, widom
from .framework import RVDW, Framework

SRC = prov.ROOT / "src/hmfscreen/pack.c"
STOP, SEEDS, WIDTH = 300_000, 5, 3.5         # failures in a row before stopping; restarts; bin width, above any sum of two radii with the guest except large metals


def pack(f: Framework, guests, radii, seed, stop=STOP):
    """Number of molecules placed, their coordinates, and the supercell used."""
    g = np.ascontiguousarray(np.array([x - x.mean(0) for x in guests])); rg = np.array(radii, float); rf = np.array([RVDW[s] for s in f.sym]); h = np.array(f.cell, float); hi = np.linalg.inv(h); w = max(WIDTH, rf.max() + rg.max())
    size = 2 * np.linalg.norm(g, axis=2).max() + 2 * rg.max(); mult = np.maximum(np.ceil(2 * size * np.linalg.norm(hi, axis=0)), 1).astype(np.int32)        # a molecule cannot touch its own image
    x, i, lo, top = widom.images(h, f.atoms.get_scaled_positions(wrap=True), w); nb, start, o = widom.bins(x, lo, top, w); most = int(abs(np.linalg.det(h)) * np.prod(mult) / 60) + 10; out = np.zeros((most * g.shape[1], 3))
    D, I, c = widom.D, widom.I, ctypes; fn = widom.compiled(SRC).pack; fn.restype = c.c_int
    fn.argtypes = [c.c_int, c.c_int, D, D, D, D, I, I, D, c.c_double, I, D, D, c.c_uint64, c.c_int, c.c_int, D]
    n = fn(g.shape[1], len(g), g, rg, h, hi, mult, nb, lo, w, start, np.ascontiguousarray(np.c_[x, np.zeros(len(x))][o]), rf[i][o], seed, stop, most, out)
    return n, out[:n * g.shape[1]].reshape(n, g.shape[1], 3), mult


def hmf():
    t = prov.load("results/target.json"); return [np.array(c["xyz"]) for c in t["conformers"]], [RVDW[s] for s in t["geometry"]["symbols"]]


def one(cid) -> dict:
    try:
        f = Framework(prov.ROOT / db.cif(cid)); G, r = hmf(); mw = 126.11; runs = [pack(f, G, r, s + 1) for s in range(SEEDS)]; mult = int(np.prod(runs[0][2])); n = [a for a, _, _ in runs]
        unit = mw * 1000 / f.atoms.get_masses().sum(); return dict(molecules_per_cell=[a / mult for a in n], packed_mg_g=max(n) / mult * unit, spread_mg_g=(max(n) - min(n)) / mult * unit, supercell=runs[0][2].tolist())
    except Exception as e: return dict(error=repr(e)[:200])


def main(args):
    h = prov.hashes(["results/target.json", "results/geometry.json", "results/sanity.json", "data/pubchem/hmf_density.json", "src/hmfscreen/pack.c", "src/hmfscreen/packing.py", "src/hmfscreen/framework.py"])
    geo, san = (prov.load(f"results/{k}.json")["frameworks"] for k in ("geometry", "sanity")); t = db.table(); rho = prov.threshold("hmf_liquid_density")["value_g_cm3"]
    ids = sorted((i for i in geo if geo[i]["verdict"] != "rejected" and san[i]["verdict"] == "pass"), key=lambda i: -t.loc[i, "natoms"])
    with prov.exclusive("packing"), ProcessPoolExecutor(7) as ex: res = dict(zip(ids, ex.map(one, ids)))
    for i, r in res.items(): r.update(filled_mg_g=float(t.loc[i, "pv"]) * rho * 1000)
    ok = [r for r in res.values() if "error" not in r]; s = dict(frameworks=len(res), errors=len(res) - len(ok), no_room=sum(r["packed_mg_g"] == 0 for r in ok), packed_above_filled=sum(r["packed_mg_g"] > r["filled_mg_g"] for r in ok))
    prov.write_record(prov.ROOT / "results/packing.json", stage="s4_packing", command="bin/run.py packing", tool="hmfscreen sequential packing", tool_version=prov.sha256(SRC)[:12], inputs=h, output=dict(summary=s, frameworks=res)); print(json.dumps(s, default=float))
