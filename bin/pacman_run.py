"""PACMAN-DDEC6 charges: first argument the seed, then CIFs; one line of JSON per file. Runs inside opt/venv-pacman.

The package rewrites the file it is given and sorts the atoms, so the charges are matched back to the atoms by element and position.
It creates one of its two networks with random weights and never loads trained ones, so its charges change by up to
0.004 e from run to run. The seed is set before every structure, which makes a structure's charges the same in any batch.
"""
import contextlib, io, json, sys, warnings; warnings.filterwarnings("ignore")
from importlib.metadata import version
import numpy as np, torch
from ase.spacegroup import Spacegroup
from scipy.spatial import cKDTree
torch.set_num_threads(1)
with contextlib.redirect_stdout(io.StringIO()): from PACMANCharge import pmcharge


def graph(path):
    """pmcharge.CIF2json with the neighbours of every atom sorted and counted at once. The package walks through all bonds again for each atom, which took 13 minutes for 7,900 atoms. The result is the same."""
    a = pmcharge.read(path); s = pmcharge.AseAtomsAdaptor.get_structure(a); c, n, _, d = s.get_neighbor_list(r=6, numerical_tol=0, exclude_self=True); k = []
    order = np.argsort(c, kind="stable"); ends = np.cumsum(np.bincount(c, minlength=len(a)))
    for i, e in enumerate(ends): here = order[(ends[i - 1] if i else 0):e]; k.append(here[np.argsort(d[here])[:200]])
    k = np.concatenate(k); table = {e: j + 1 for j, e in enumerate(pmcharge.periodic_table_symbols)}
    return dict(rcut=6.0, numbers=[table[str(x.specie)] for x in s.sites], index1=c[k].tolist(), index2=n[k].tolist(), dij=d[k].tolist(), nn_num=np.bincount(c[k], minlength=len(a)).tolist())


def sites(self, scaled_positions, onduplicates="error", symprec=1e-3, occupancies=None, old=Spacegroup.equivalent_sites):
    """ASE compares every atom with all others to find coinciding ones. In a file that lists all its atoms (space group P1) without coinciding ones, the answer is the list itself."""
    q = np.array(scaled_positions, ndmin=2) % 1.0
    if len(self.get_symop()) == 1 and not cKDTree(np.where(q < 1, q, 0.0), boxsize=1.0).query_pairs(1.01 * symprec, p=np.inf): return q, list(range(len(q)))
    return old(self, scaled_positions, onduplicates, symprec, occupancies)


pmcharge.CIF2json, Spacegroup.equivalent_sites = graph, sites
for p in sys.argv[2:]:
    out = dict(coreid=p.rsplit("/", 1)[1][:-4], tool=f"PACMAN-charge {version('PACMAN-charge')}, DDEC6, seed {sys.argv[1]}")
    try:
        have = [l.split() for l in open(p) if len(l.split()) == 5 and l.split()[1].isalpha()]          # label, type, x, y, z
        torch.manual_seed(int(sys.argv[1]))
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()): pmcharge.predict(cif_file=p, charge_type="DDEC6", digits=10, atom_type=True, neutral=True, keep_connect=False)
        t = open(p[:-4] + "_pacman.cif").read().splitlines(); h = [i for i, l in enumerate(t) if l.strip().startswith("_atom_site_")]; k = [t[i].strip() for i in h]; rows = [l.split() for l in t[h[-1] + 1:] if len(l.split()) == len(k)]
        x = np.array([[float(r[k.index(f"_atom_site_fract_{c}")]) for c in "xyz"] for r in rows]); s = np.array([r[k.index("_atom_site_type_symbol")] for r in rows]); q = np.array([float(r[k.index("_atom_site_charge")]) for r in rows]); to = []
        for _, e, *v in have:
            d = x - np.array(v, float); d = np.abs(d - np.rint(d)).max(1) + 9 * (s != e); j = int(d.argmin()); to.append(j if d[j] < 1e-3 else -1)
        if len(have) != len(rows) or sorted(to) != list(range(len(rows))): raise ValueError("charges could not be matched to the atoms")
        out["q"] = q[to].tolist()
    except Exception as e: out["error"] = repr(e)[:200]
    print(json.dumps(out), flush=True)
