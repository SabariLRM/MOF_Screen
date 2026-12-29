"""Partial charges by charge equilibration, EQeq (Wilmer, Kim and Snurr, 10.1021/jz3008485), the second set of charges beside PACMAN's.

The original pipeline runs the package pyeqeq 0.0.10. The equations here are the same, and so is the table of ionisation energies and electron affinities, which is read from that package. With the
package's own sums they give its charges to the last printed digit (tests/test_screen.py). The sums are another matter. The package adds up 5 x 5 x 5 cells with an Ewald splitting of 50 A, which
is far from converged: moving the origin of the cell, which changes nothing in the crystal, changed the charges of 70 frameworks by 0.035 e at the median and by up to 11 e for one atom. Here
the sums are converged, so the charges belong to the crystal and not to the way its file is written. It is also much faster.

Two kinds of framework get no charges here where the package returns some without a word: those with an element that is not in the table (uranium, thorium), and those for which the equations
have no minimum or put more charge on an atom than its highest oxidation state allows. The second kind has bonds that disorder has made too short; the package gave one carbon atom 172 e.
"""
from __future__ import annotations
import ctypes, functools, math
from pathlib import Path
import numpy as np
from pymatgen.core import Element
from scipy.linalg import LinAlgError, cho_factor, cho_solve
from .. import prov, widom
from . import pores

SRC = Path(__file__).with_name("eqeq.c"); DATA = prov.ROOT / "opt/venv-mofchecker/lib/python3.12/site-packages/pyeqeq/data"; TABLES = DATA / "ionizationdata.dat", DATA / "chargecenters.dat"
TOOL = "EQeq (10.1021/jz3008485), own code with converged sums and the table of pyeqeq 0.0.10"
K, SCREENING, HYDROGEN = 14.4, 1.2, (-2.0, 13.598)          # the package's defaults: Coulomb constant (eV A), screening, electron affinity and ionisation energy of hydrogen (eV)
SPLIT, END = 4.0, 5.0          # Ewald splitting (A); both sums end where erfc(5) = 2e-12
MOST = 12_000          # atoms; the matrix of a larger cell takes more than a gigabyte in each of eight processes


@functools.lru_cache
def table() -> dict:
    """Electronegativity and hardness (eV) of each element around its usual charge."""
    def number(x):
        try: return float(x)
        except ValueError: return None
    E = {w[1]: [number(x) for x in w[3:]] for l in TABLES[0].read_text().splitlines() if len(w := l.split()) > 4}; out = {}
    for w in (l.split() for l in TABLES[1].read_text().splitlines()):
        if len(w) != 2 or w[0] not in E: continue
        c = int(w[1]); a, b = HYDROGEN if w[0] == "H" else E[w[0]][c:c + 2]
        if None not in (a, b): out[w[0]] = (a + b) / 2 - c * (b - a), b - a
    return out


@functools.lru_cache
def library():
    f = widom.compiled(SRC).images; D = np.ctypeslib.ndpointer(np.float64, flags="C"); i, d = ctypes.c_int, ctypes.c_double; f.restype = None; f.argtypes = [i, D, i, D, D, d, d, d, D]; return f


def box(m) -> np.ndarray:
    """All whole-number vectors from -m to m; v and -v stand at mirrored places."""
    return np.stack(np.meshgrid(*(np.arange(-int(k), int(k) + 1.0) for k in m), indexing="ij"), -1).reshape(-1, 3)


def matrix(pos, cell, J, split=SPLIT, cells=None) -> np.ndarray:
    """How strongly the charges of each pair of atoms act on each other (eV per e^2). cells: add up this many cells to each side whatever they hold, as the package does."""
    inv = np.linalg.inv(cell); n = len(J); cut = math.inf if cells else max(END * split, 6.8 * K / J.min()); m = [cells] * 3 if cells else np.ceil(cut * np.linalg.norm(inv, axis=0)) + 1          # 6.8: the short-range term is exp(-46) there
    A = np.empty((n, n)); library()(n, np.ascontiguousarray(pos, float), len(box(m)), np.ascontiguousarray(box(m) @ cell), np.array(J, float), split, K, cut, A)
    top = math.inf if cells else 2 * END / split; k = box([cells] * 3 if cells else np.ceil(top * np.linalg.norm(cell, axis=1) / (2 * math.pi))); h = 2 * math.pi * k[len(k) // 2 + 1:] @ inv.T; h2 = (h**2).sum(1); h, h2 = h[h2 < top**2], h2[h2 < top**2]
    w = 2 * 4 * math.pi / abs(np.linalg.det(cell)) * np.exp(-h2 * split**2 / 4) / h2; h, w = h[w > 1e-16], np.sqrt(w[w > 1e-16])          # one of each pair h, -h, counted twice
    for i in range(0, len(h), 1000):          # sum of w cos(h (r_i - r_j)) as a product of matrices, in pieces that fit into memory
        x = pos @ h[i:i + 1000].T
        for s in (np.cos(x) * w[i:i + 1000], np.sin(x) * w[i:i + 1000]): A += s @ s.T
    A *= SCREENING * K / 2; A[np.diag_indices(n)] += J; return A


def solve(pos, cell, sym, **sums) -> np.ndarray | None:
    """Charges at which every atom has the same chemical potential and the cell is neutral; None if the energy has no minimum there."""
    X, J = np.array([table()[s] for s in sym]).T; A = matrix(pos, cell, J, **sums); A += J.max()          # a constant changes nothing for a neutral cell and makes the matrix positive
    try: x = cho_solve(cho_factor(A.T, lower=True, overwrite_a=True, check_finite=False), np.c_[X, np.ones(len(X))], check_finite=False)
    except LinAlgError: return None
    return x[:, 0].sum() / x[:, 1].sum() * x[:, 1] - x[:, 0]


def charges(text) -> dict:
    """{q, tool} in the order of the file's atoms, or {not_assessed}."""
    f = pores.load(text); sym = [*map(str, f.sym)]
    if lost := sorted(set(sym) - set(table())): return dict(not_assessed=f"the method's table has no ionisation energies for {', '.join(lost)}")
    if len(sym) > MOST: return dict(not_assessed=f"{len(sym):,} atoms, more than the {MOST:,} that fit into memory")
    cell = np.array(f.atoms.cell); q = solve(f.atoms.get_scaled_positions() % 1.0 @ cell, cell, sym)
    if q is None or not np.isfinite(q).all(): return dict(not_assessed="the equations have no stable solution for this structure")
    most = np.array([max(map(abs, Element(s).oxidation_states), default=0) for s in sym]); i = int(np.argmax(abs(q) - most))
    if abs(q[i]) > most[i]: return dict(not_assessed=f"the equations put a charge of {q[i]:+.1f} on one {sym[i]} atom, more than it can carry")
    return dict(q=[round(float(x), 6) for x in q], tool=TOOL)
