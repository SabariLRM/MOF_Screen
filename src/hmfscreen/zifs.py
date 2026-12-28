"""Does the hydrophobicity descriptor reproduce the published ZIF series?

ZIF-8 takes up more HMF than ZIF-90 and ZIF-93 although it has the smallest pore volume, and the
authors credit hydrophobicity (10.1016/j.ces.2014.07.017). The descriptor passes if water's Henry
coefficient is lower in ZIF-8 than in ZIF-90. ZIF-90 is not in the database; its crystal structure
(COD 4108377, 10.1021/ja805222x) shows every aldehyde oxygen in two half-occupied places and a ring
that is out of shape. Several ordered versions are built, one place chosen at random per aldehyde, on
the published ring and on ZIF-8's, and the spread over all of them is reported.
No open crystal structure of ZIF-93 was found, so its value is None.
"""
from __future__ import annotations
import json, tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.io.cif import parse_cif
from . import db, node, prov, raspa, widom
from .framework import Framework

COD = prov.ROOT / "data/benchmark_cif/COD_4108377_ZIF-90.cif"
ZIF8 = ("2015[Zn][sod]3[ASR]1", "2011[Zn][sod]3[ASR]3")
CH, T, N, VERSIONS = 1.09, 298.0, 1_000_000, 3


def ring() -> np.ndarray:
    """ZIF-8's ring as measured: the carbon between the nitrogens, both nitrogens, the CH carbon beside each, the methyl carbon. A, from the first."""
    f = Framework(prov.ROOT / db.cif(ZIF8[0])); ids = f.rings[0][0]; step = lambda i, ok: next((j, v) for j, v in f.nb[i] if ok(j)); c = next(i for i in ids if f.sym[i] == "C" and f.count(i, "N") == 2)
    n = [(j, v) for j, v in f.nb[c] if f.sym[j] == "N"]; far = [v + step(j, lambda k: k != c and k in ids)[1] for j, v in n]; return np.array([np.zeros(3), n[0][1], n[1][1], *far, step(c, lambda j: j not in ids)[1]])


def onto(a, b) -> np.ndarray:
    """a, turned and moved to lie on b as closely as a rigid body can."""
    u, _, w = np.linalg.svd((a - a.mean(0)).T @ (b - b.mean(0))); return (a - a.mean(0)) @ (u * [1, 1, np.sign(np.linalg.det(u @ w))]) @ w + b.mean(0)


def ordered(seed, regular=False) -> Atoms:
    """ZIF-90 with one oxygen per aldehyde and every hydrogen rebuilt at 1.09 A. The published refinement leaves the ring out of shape
    (its CH-CH bond is 1.22(5) A, usually 1.36); `regular` puts ZIF-8's ring where it lies."""
    from ase.spacegroup import crystal
    a = next(iter(parse_cif(str(COD)))); L = a["_cell_length_a"]; site = lambda k: [a[f"_atom_site_fract_{x}"][a["_atom_site_label"].index(k)] for x in "xyz"]
    P = {k: crystal([k[0] if k != "Zn1" else "Zn"], [site(k)], spacegroup=217, cellpar=[L] * 3 + [90] * 3, onduplicates="keep", symprec=1e-4).get_scaled_positions() for k in ("Zn1", "N1", "C1", "C2", "C3", "O1")}
    def near(x, k, r):
        v = P[k] - x / L; v -= np.round(v); d = np.linalg.norm(v * L, axis=1); i = np.flatnonzero((d < r) & (d > 1e-3)); return v[i] * L
    u = lambda v: v / np.linalg.norm(v); rng = np.random.default_rng(seed); sym, X = ["Zn"] * len(P["Zn1"]), list(P["Zn1"] * L); shape = ring() if regular else None
    for x in P["C1"] * L:
        n, m = near(x, "N1", 1.35), near(x, "C3", 1.7); assert len(n) == 2 and len(m) == 1; c = [near(x + v, "C2", 1.6)[0] + v for v in n]; o = near(x + m[0], "O1", 1.35); assert len(o) == 2
        r = np.array([np.zeros(3), *n, *c, m[0]]); r = onto(shape, r) if regular else r; o = o[rng.integers(2)]; h = lambda i, *to: r[i] - CH * u(sum(u(t - r[i]) for t in to))
        sym += [*"CNNCCCOHHH"]; X += [x + v for v in (*r, r[5] + o, h(5, r[5] + o, r[0]), h(3, r[1], r[4]), h(4, r[2], r[3]))]
    out = Atoms(sym, X, cell=[L] * 3, pbc=True); out.wrap(); d = out.get_all_distances(mic=True); np.fill_diagonal(d, 9); assert d.min() > 1.0, d.min(); return out


def water(job):
    path, seed = job; return widom.widom(widom.Host(Framework(path)), raspa.spce(), T, N, seed)


def main(args):
    h = prov.hashes([str(COD.relative_to(prov.ROOT)), *(f"config/benchmark.yaml#frameworks/{z}/measured" for z in ("ZIF-8", "ZIF-90", "ZIF-93")), "data/forcefield/spce.xml", *(f"src/hmfscreen/{m}" for m in ("zifs.py", "widom.c", "widom.py", "raspa.py", "node.py"))]); b = {x["name"]: x.get("measured") for x in prov.cfg("benchmark")["frameworks"]}
    with tempfile.TemporaryDirectory() as t, prov.exclusive("zifs"), ProcessPoolExecutor(7) as ex:
        jobs = [(f"ZIF-8 {i}", str(prov.ROOT / db.cif(i))) for i in ZIF8]; info = {}
        for s in range(2 * VERSIONS):
            a = ordered(s % VERSIONS, s >= VERSIONS); p = Path(t, f"z{s}.cif"); p.write_text(db.cif_text(a)); q, ver = node.pacman(p); p.write_text(db.cif_text(a, q)); jobs.append((f"ZIF-90 {'published' if s < VERSIONS else 'regular'} ring, version {s % VERSIONS + 1}", str(p))); info["formula"] = a.get_chemical_formula()
        res = dict(zip([n for n, _ in jobs], ex.map(water, [(p, 1) for _, p in jobs])))
    k = lambda z: [r["henry_mol_kg_Pa"] for n, r in res.items() if n.startswith(z + " ")]; lo8, hi8, lo90 = min(k("ZIF-8")), max(k("ZIF-8")), min(k("ZIF-90"))
    out = dict(T_K=T, zif90_formula=info["formula"], water=res, measured_mg_g={n: b[n]["q_mg_g"] for n in ("ZIF-8", "ZIF-90", "ZIF-93")}, zif8=[lo8, hi8], zif90=[lo90, max(k("ZIF-90"))], zif90_by_ring={r: [f(k(f"ZIF-90 {r}")) for f in (min, max)] for r in ("published", "regular")}, zif93=None, zif93_reason="No open crystal structure was found; the CSD entry would be needed.",
               ratio_zif90_to_zif8=[lo90 / hi8, max(k("ZIF-90")) / lo8], order_reproduced=bool(lo90 > hi8))
    prov.write_record(prov.ROOT / "results/zifs.json", stage="s4b_hydrophobicity", command="bin/run.py zifs", tool="hmfscreen Widom kernel; SPC/E, DREIDING/UFF, PACMAN-DDEC6", tool_version=f"{prov.sha256(widom.SRC)[:12]}; {ver}", inputs=h, output=out); print(json.dumps(out, indent=1))
