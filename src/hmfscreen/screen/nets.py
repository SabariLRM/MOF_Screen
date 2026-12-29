"""Which framework a structure is, whatever file it comes from.

identity.signature() describes the surroundings of every atom, however far its refinement goes, but not how those surroundings close into rings.
Polymorphs therefore share it: NU-1000 and NU-901, UiO-66 and its hexagonal relative, or the diamond and quartz forms of one zinc framework. The
original pipeline told them apart by the database's topology label. A CIF from anywhere has none, so it is worked out here.

Points are the metals and the linkers, lines are the bonds between them. From every metal the points are counted that lie 1, 2, 3 ... lines away
(coordination sequences, 10.1107/S0108767396007519), with their kinds and the number of shortest paths that lead to them. The counts of paths matter
because some nets, such as the zeolites LTA and RHO, have the same sequence. Copies of one framework agree in every shell, whatever the cell, the
opening of the pores or the solvent. The reverse is not proven: two nets that agree in all shells counted would be taken for one.
Over the 1,472 CoRE entries of the original screen it never contradicts a topology name of the database (694 pairs of entries with the same surroundings).
"""
from __future__ import annotations
import hashlib
from collections import Counter, defaultdict
import numpy as np
from .. import identity
from . import clean, pores

SHELLS, P, M, B = 20, (1 << 61) - 1, 256, 128            # how far to count; a prime for the path counts; cells on each side that the numbering of images has room for
word = lambda x: int(hashlib.sha1(x.encode()).hexdigest()[:15], 16) % P + 1


def contract(f, keep) -> tuple:
    """Metals and linkers as points and the bonds between them as lines with the cell they lead to: (names of the points, [{(other point, cell): bonds}], how many of the points are metals; they come first)."""
    inv = np.linalg.inv(f.cell); cell = lambda i, j, v: tuple(np.rint((v - f.pos[j] + f.pos[i]) @ inv).astype(int).tolist()); link = [[(int(j), cell(i, j, v)) for j, v in f.nb[i] if j in keep] if i in keep else [] for i in range(f.n)]
    metals = [i for i in sorted(keep) if f.metal[i]]; point, off, names = {m: k for k, m in enumerate(metals)}, dict.fromkeys(metals, (0, 0, 0)), [str(f.sym[m]) for m in metals]
    for s in sorted(keep):
        if s in point: continue
        n, q, here, endless = len(names), [s], {s: (0, 0, 0)}, False
        while q:
            i = q.pop(); o = here[i]
            for j, d in link[i]:
                if f.metal[j]: continue
                t = (o[0] + d[0], o[1] + d[1], o[2] + d[2])
                if j not in here: here[j] = t; q.append(j)
                elif here[j] != t: endless = True
        if endless:                                  # a linker without an end of its own: its atoms stay separate points
            for i in here: point[i], off[i] = len(names), (0, 0, 0); names.append(str(f.sym[i]))
        else:
            c = Counter(str(f.sym[i]) for i in here); names.append("".join(f"{e}{c[e]}" for e in sorted(c)))
            for i, o in here.items(): point[i], off[i] = n, o
    lines = [defaultdict(int) for _ in names]
    for i in keep:
        for j, d in link[i]:
            a, b = point[i], point[j]
            if a != b or f.metal[i]: lines[a][b, tuple(d[k] + off[i][k] - off[j][k] for k in range(3))] += 1
    return names, lines, len(metals)


def shells(names, lines, metals, most=SHELLS) -> list:
    """For every metal: the number of points in each shell, and for each shell one number that sums up their kinds and the shortest paths to them."""
    N, step = len(names), (1, M, M * M); lab = [word(x) for x in names]; near = [[(b - a + N * sum(t[k] * step[k] for k in range(3)), w) for (b, t), w in L.items()] for a, L in enumerate(lines)]; mid = N * B * sum(step); out = []
    for s in range(metals):
        old, front, size, mark = {}, {s + mid: lab[s]}, [], []
        for _ in range(most):
            new, flat = {}, 0
            for k, c in front.items():
                for d, w in near[k % N]:
                    q = k + d
                    if q in front: flat += w
                    elif q not in old: new[q] = new.get(q, 0) + w * c
            if not new: break
            old, front = front, {q: lab[q % N] * (c % P) % P for q, c in new.items()}; size.append(len(front)); mark.append((sum(c * c % P for c in front.values()) + flat) % P)
        out.append((tuple(size), tuple(mark)))
    return out


def framework(text) -> dict:
    """What identifies the framework in a cleaned CIF: the surroundings of its atoms, the number of separate nets and how they close. Unbound species, terminal ligands and hydrogens do not count towards the net."""
    f = pores.load(text); parts = [p for p in clean.components(f) if p["rank"] and f.metal[p["atoms"]].any()]; drop = {i for c, _ in clean.terminal(f) for i in c}; atoms = [i for p in parts for i in p["atoms"] if i not in drop]; keep = {int(i) for i in atoms if f.sym[i] != "H"}
    if not keep: return dict(core=None, nets=0, net=None)
    S = Counter(shells(*contract(f, keep))); n = sum(S.values()); most = max(S, key=lambda s: (S[s], s))
    return dict(core=identity.signature(clean.Part(f, atoms)), nets=sum(p["nets"] or 0 for p in parts) or len(parts), net=hashlib.sha1("|".join(sorted(f"{s}:{k / n:.6f}" for s, k in S.items())).encode()).hexdigest()[:16], sequence=list(most[0]), kinds_of_metal_site=len(S))
