"""Which files show the same crystal? A structure without a known paper belongs to the paper of another supplied file if both have the same lattice.

Two files of one structure determination have the same cell number for number, but each may be written in another setting, and a collection may have
taken solvent or disorder out of one of them. So lattices are compared by the lengths of their shortest vectors, which do not depend on the setting.
The files must have the same metals as well, and one of these must hold:
    the same framework, or as much carbon and nitrogen per metal atom (within 3 %)
    a lattice that is not cubic. One number fixes a cubic lattice, and among thousands of crystals two of them agree by chance.
Tried on the 261,000 files of this project: 2,288 structures get a paper this way. With every cell made 0.1 % larger, so that only chance is left, 6 do.
"""
from __future__ import annotations
import gzip, itertools, re
import gemmi, numpy as np
from scipy.spatial import cKDTree

CELL = [re.compile(rf"_cell[._](?:length|angle)_{k}\s+['\"]?([\d.]+)", re.I) for k in ("a", "b", "c", "alpha", "beta", "gamma")]
STEPS = np.array([g for g in itertools.product(range(-3, 4), repeat=3) if g > (0, 0, 0)])          # one of each pair of opposite vectors
FREE = {24: 1, 12: 2, 8: 2, 6: 2, 4: 3, 2: 4, 1: 6}          # rotations that a lattice allows -> numbers that fix it
AGREE = 1e-5          # relative difference of the vectors. 97 % of the true pairs agree this well, the rest being rounding; pairs that agree by chance rarely do
SAME_CONTENT = 0.03          # as for the entries of the Crystallography Open Database, see bin/cod_check.py


def cell(text) -> list | None:
    """The six cell parameters that a CIF states."""
    v = [k.search(text) for k in CELL]; return [float(m[1]) for m in v] if all(v) else None


def stated(path) -> list | None:
    """The same for a file, of which the first part is enough as a rule."""
    with open(path, "rb") as f:
        b = f.read(20000)
        if b[:2] == b"\x1f\x8b": b = gzip.decompress(b + f.read())
        c = cell(b.decode("utf-8", "replace")); return c or cell((b + f.read()).decode("utf-8", "replace"))


def lengths(c, centring="P") -> np.ndarray | None:
    """Logarithms of the twelve shortest lattice vectors, from the reduced cell."""
    try: v = gemmi.GruberVector(gemmi.UnitCell(*c), centring); v.niggli_reduce(); m = np.array(gemmi.UnitCell(*v.cell_parameters()).orth.mat.tolist())
    except Exception: return None
    d = np.sort(np.linalg.norm(STEPS @ m.T, axis=1))[:12]; return np.log(d) if np.isfinite(d).all() and d[0] > 0 else None


def centrings(c) -> str: return "PABCIF" + ("R" if abs(c[5] - 120) < 0.01 and abs(c[0] - c[1]) < 1e-3 else "")
def numbers(c, centring="P") -> int: return FREE.get(len(gemmi.find_lattice_symmetry(gemmi.UnitCell(*c), centring, 0.05).sym_ops), 1)


def per_metal(formula, metals) -> tuple:
    n = {e: int(k or 1) for e, k in re.findall(r"([A-Z][a-z]?)(\d*)", formula or "")}; m = sum(n.get(e, 0) for e in metals) or 1; return n.get("C", 0) / m, n.get("N", 0) / m


def alike(a, b) -> bool: return all(abs(x - y) <= SAME_CONTENT * max(x, 1) for x, y in zip(a, b))


def match(unknown, known) -> dict:
    """{structure: (what else agrees, the file that names the paper)}. unknown: (structure, primitive cell, facts). known: (cell as the file states it, facts, file); a file may
    state a centred cell, so each one is tried with every centring."""
    X, Y, seen = [], [], set()
    for n, (c, f, _) in enumerate(known):
        k = (tuple(c), tuple(sorted(f["metals"])), f["formula"], f.get("core"))
        if k in seen: continue
        seen.add(k)
        for z in centrings(c):
            if (x := lengths(c, z)) is not None: X.append(x); Y.append((n, z))
    if not X: return {}
    tree = cKDTree(np.array(X)); out = {}
    for i, c, f in unknown:
        if (x := lengths(c)) is None: continue
        best = None
        for j in tree.query_ball_point(x, AGREE, p=np.inf):
            n, z = Y[j]; q = known[n][1]
            if set(q["metals"]) != set(f["metals"]): continue
            if f.get("core") and (f["core"], f["nets"]) == (q.get("core"), q.get("nets")): k = 0, "the same metals and the same framework"
            elif alike(per_metal(f["formula"], f["metals"]), per_metal(q["formula"], q["metals"])): k = 1, "the same metals, and as much carbon and nitrogen per metal"
            elif numbers(c) > 1: k = 2, "the same metals. The two files differ in what else they hold, as they do when solvent or disorder was taken out of one of them, but a lattice that is not cubic rarely agrees by chance"
            else: continue
            k = (k[0], float(np.abs(X[j] - x).max()), n, k[1]); best = min(best or k, k)
        if best: out[i] = best[3], known[best[2]][2]
    return out
