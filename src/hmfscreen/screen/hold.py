"""Do the separate parts of a crystal touch?

Chains, layers and cages stay where they are because their neighbours hold them. Some files place them far apart with nothing in between: solvent, ions or
whole parts of the crystal were taken out. The space between them then looks like a pore, but nothing in the file keeps it open. A single three-dimensional
net holds itself, so this does not concern it.

The distance of two atoms minus their van der Waals radii (Alvarez 2013, 10.1039/c3dt50599e, as ASE tabulates them) is their gap. Bridging the narrowest
gaps first, the number returned is the gap at which all parts hang together in three directions: about zero for a real packing.
"""
from __future__ import annotations
import numpy as np
from ase.data import atomic_numbers
from ase.data.vdw_alvarez import vdw_radii
from scipy.spatial import cKDTree
from . import pores

REACH, METAL = 9.0, 2.4          # how far to look from atom to atom, in A; the radius where the table has none


def joined(near) -> bool:
    """Is it one piece that repeats in three independent directions? near: per part, the parts it is tied to and the cell each of them lies in."""
    at, q, loops = {0: (0, 0, 0)}, [0], set()
    while q:
        i = q.pop(); a = at[i]
        for j, o in near[i]:
            t = (a[0] + o[0], a[1] + o[1], a[2] + o[2])
            if j not in at: at[j] = t; q.append(j)
            elif at[j] != t: loops.add((t[0] - at[j][0], t[1] - at[j][1], t[2] - at[j][2]))
    return len(at) == len(near) and bool(loops) and np.linalg.matrix_rank(np.array(sorted(loops))) == 3


def bonded(f) -> tuple:
    """(part of every atom, cell in which the part has it, per part the directions in which it repeats)"""
    inv = np.linalg.inv(f.cell); part, cell, own = [-1] * f.n, [(0, 0, 0)] * f.n, []
    for s in range(f.n):
        if part[s] >= 0: continue
        p, q, loops = len(own), [s], set(); part[s] = p
        while q:
            i = q.pop(); a = cell[i]
            for j, v in f.nb[i]:
                o = np.rint((v - f.pos[j] + f.pos[i]) @ inv); t = (a[0] + int(o[0]), a[1] + int(o[1]), a[2] + int(o[2]))
                if part[j] < 0: part[j], cell[j] = p, t; q.append(int(j))
                elif cell[j] != t: loops.add((t[0] - cell[j][0], t[1] - cell[j][1], t[2] - cell[j][2]))
        own.append(loops)
    return np.array(part), np.array(cell), own


def parts(text) -> dict: return gap(pores.load(text))


def gap(f) -> dict:
    """How many separate parts the cell holds, and the gap in A that has to be bridged to tie them together. No gap is given if even atoms REACH apart do not do it."""
    part, cell, own = bonded(f); inv = np.linalg.inv(f.cell); home = f.pos @ inv; low = np.floor(home).astype(int); pos = (home - low) @ f.cell; cell = cell + low; r = np.array([vdw_radii[atomic_numbers[str(e)]] for e in f.sym]); r[np.isnan(r)] = METAL
    m = [int(np.ceil(REACH * np.linalg.norm(inv[:, k]))) for k in range(3)]; T = np.array(np.meshgrid(*(np.arange(-k, k + 1) for k in m), indexing="ij")).reshape(3, -1).T
    P = (pos[None] + (T @ f.cell)[:, None]).reshape(-1, 3); keep = np.where(((P > pos.min(0) - REACH) & (P < pos.max(0) + REACH)).all(1))[0]; near = cKDTree(pos).sparse_distance_matrix(cKDTree(P[keep]), REACH, output_type="coo_matrix")
    i, k = near.row, keep[near.col]; j = k % f.n; e = np.column_stack([part[i], part[j], cell[i] + T[k // f.n] - cell[j]]); out = (e[:, 0] != e[:, 1]) | e[:, 2:].any(1); ways, which = np.unique(e[out], axis=0, return_inverse=True)
    g = np.full(len(ways), np.inf); np.minimum.at(g, which.ravel(), (near.data - r[i] - r[j])[out]); order = np.argsort(g); ways = ways[order].tolist(); tied = [[(p, t) for t in L] for p, L in enumerate(own)]
    def good(n):
        L = [list(x) for x in tied]
        for a, b, *o in ways[:n]: L[a].append((b, tuple(o))); L[b].append((a, (-o[0], -o[1], -o[2])))
        return joined(L)
    if not good(len(ways)): return dict(parts=len(own), touch=False, gap_A=None)
    lo, hi = -1, len(ways)
    while hi - lo > 1: mid = (lo + hi) // 2; lo, hi = (lo, mid) if good(mid) else (mid, hi)
    return dict(parts=len(own), touch=True, gap_A=float(g[order[hi - 1]]) if hi else -REACH)
