import numpy as np
from ase.neighborlist import neighbor_list
from hmfscreen import db, packing, prov
from hmfscreen.framework import RVDW, Framework


def test_packed_molecules_touch_nothing():
    """Every pair closer than the sum of two radii must belong to one molecule or to the framework itself."""
    f = Framework(prov.ROOT / db.cif("2015[Zr][fcu]3[ASR]2")); G, r = packing.hmf(); n, X, mult = packing.pack(f, G, r, 1, stop=20_000); assert n > 3
    a = f.atoms.repeat(mult); m = len(a); s = prov.load("results/target.json")["geometry"]["symbols"]; b = a.copy(); b.extend(type(a)(list(s) * n, X.reshape(-1, 3))); who = np.r_[np.zeros(m, int), np.repeat(np.arange(1, n + 1), len(s))]
    i, j = neighbor_list("ij", b, [RVDW[x] - 1e-6 for x in b.get_chemical_symbols()]); assert (who[i] == who[j]).all()


def test_same_seed_same_packing():
    f = Framework(prov.ROOT / db.cif("2015[Zr][fcu]3[ASR]2")); G, r = packing.hmf(); a, b = (packing.pack(f, G, r, 3, stop=5000) for _ in range(2)); assert a[0] == b[0] and np.array_equal(a[1], b[1])
