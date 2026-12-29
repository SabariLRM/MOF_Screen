"""Are loose ions missing from a file? What the metals usually carry, and what hydrogens or hydroxide on the metals could make up for.

The charge balance accepts every charge that was ever reported for a metal, and up to two missing hydrogens on every single oxygen. That is generous on purpose, but it lets charged frameworks pass whose ions the
file does not show. So wherever a formula needs hydrogens or a metal charge outside the usual ones, this module counts on the atoms themselves:

high, low   the sum of the highest and of the lowest charges that the metals usually carry with the neighbours they have
room        how many hydrogens the oxygens and nitrogens could still take. An oxygen in the middle of four metals, as in MOF-5, has no side left for one; one that sits on a square of four metals has
spots       how many hydroxides could make up for positive charge: bare places on metals, and hydrogens on the water and hydroxide of the metals

A formula that lacks more hydrogens than there is room for lacks loose cations. They fill part of the pores of the real crystal."""
import itertools
import tempfile
from collections import Counter

import numpy as np
from pymatgen.core import Element

from .. import framework
from . import balance, clean

HIGH = dict(Co=2, Mn=2, Cr=3, Pd=2, Pt=2, Pb=2)          # where the usual highest charge depends on the neighbours, or is lower than the highest common one; for all others the highest common one
LOW = dict(In=3, Ga=3, Sc=3, La=3, Nd=3, Bi=3, Ti=3, V=3, Cr=3, Eu=3, Yb=3, Sm=3, Zr=4, U=4, Co=2, Ni=2) | {e: 1 for e in balance.LOW}          # the lowest usual one; the ICSD lists lower ones, mostly from alloys, clusters and compounds that water destroys
FREE = dict(P=2, As=2, S=1, Se=1)          # how many hydrogens the free oxygens of one phosphonate, arsonate, sulfonate or selenate can take
OXO = dict(V=1.8, Cr=1.8) | {e: 2.0 for e in ("Nb", "Ta", "Mo", "W", "Re", "U", "Np", "Pu")}          # A: an oxygen on one metal that is closer than this is double-bonded and takes no hydrogen. In the supplied files nothing lies between 1.9 and 2.1 A on U, Mo, W and Re, and little between 1.75 and 1.85 A on V


def states(e) -> list: return [int(o) for o in Element(e).icsd_oxidation_states or Element(e).oxidation_states if o > 0]
def top(e) -> int: return HIGH.get(e) or max((o for o in Element(e).common_oxidation_states if o > 0), default=max(states(e)))
def least(e) -> int: return LOW.get(e) or min(states(e))


def wanted(c) -> bool:
    """Does the formula of this structure need hydrogens, or a sum of metal charges that the usual ones do not give?"""
    q = c.get("charge") or {}; need = q.get("metal_charge_required")
    return q.get("verdict") in ("node_protons_missing", "protons_missing") or (q.get("verdict") == "balanced" and need is not None and not sum(n * least(e) for e, n in c["metals"].items()) <= need <= sum(n * top(e) for e, n in c["metals"].items()))


def plain(c) -> bool:
    """Is the formula neutral with one usual charge on all atoms of each metal? Then it needs no loose ions."""
    q, m = c["charge"], c["metals"]
    return q["verdict"] == "balanced" and q.get("metal_charge_required") in {sum(n * o for n, o in zip(m.values(), x)) for x in itertools.product(*(range(least(e), top(e) + 1) for e in m))}


def highest(f, m) -> int:
    """The highest charge that this metal atom usually carries with these neighbours."""
    e, s = str(f.sym[m]), Counter(str(f.sym[j]) for j, _ in f.nb[m]); acids = {i for _, o in f.carboxylates for i in o}; cyanide = s["C"] and not any(j in acids for j, _ in f.nb[m])
    if e == "Co": return 3 if s["N"] >= 3 or cyanide else 2          # amine, bipyridine and cyanide complexes
    if e == "Mn": return 3 if s["N"] >= 4 or cyanide or any(f.sym[j] == "O" and len(f.nb[j]) == 3 and all(f.metal[k] for k, _ in f.nb[j]) for j, _ in f.nb[m]) else 2          # porphyrins, cyanides, and Mn3O clusters, which often mix +2 and +3
    if e == "Cr": return 6 if s["O"] == len(f.nb[m]) == 4 else 3          # chromate
    if e in ("Pd", "Pt"): return 4 if len(f.nb[m]) >= 6 else 2
    return top(e)


def open_side(f, i) -> bool:
    """Is there a direction in which a hydrogen on this oxygen would point away from all its metals?"""
    u = np.array([w / np.linalg.norm(w) for j, w in f.nb[i] if f.metal[j]]); return bool(((clean.fib(500) @ u.T).max(1) < 0.1).any())


def takes(f, i) -> int:
    """How many hydrogens an oxygen can hold that touches only metals and hydrogens. It forms at most four bonds."""
    m = [(j, np.linalg.norm(w)) for j, w in f.nb[i] if f.metal[j]]
    if len(m) == 1 and m[0][1] < OXO.get(str(f.sym[m[0][0]]), 0): return 0
    return 2 if len(m) < 3 or (len(m) == 4 and open_side(f, i)) else 1 if len(m) == 3 else 0          # four metals in a square: Ni8(OH)4(OH2)2 clusters hold hydroxide and water there


def room(f) -> dict:
    """{kind of place: how many hydrogens it could still take}. Every group that could take one is counted, so that a doubt speaks for the file."""
    n = Counter()
    for c in f.fragments:
        if (s := sorted(f.sym[list(c)])) in (["O"], ["H", "O"]): n["oxygen on metals"] += max(0, takes(f, next(i for i in c if f.sym[i] == "O")) - (len(s) - 1))
    n["carboxylate"] = sum(any(len(f.nb[i]) == 1 for i in o) for _, o in f.carboxylates)
    for i in range(f.n):
        if f.sym[i] in FREE: n["oxo acid"] += min(FREE[f.sym[i]], sum(f.sym[j] == "O" and len(f.nb[j]) == 1 for j, _ in f.nb[i]))
    n["azolate"] = sum(sum(f.sym[i] == "N" for i in r) > 1 and any(f.sym[i] == "N" and len(f.nb[i]) == 2 for i in r) for r, _ in f.rings if len(r) == 5)
    n["other"] = sum(v for k, v in clean.hydrogens(f)[1].items() if k != "oxygen on one metal") + sum(balance.pyrroles(f, c)[1] for c in f.fragments if len(c) > 20)
    return {k: int(v) for k, v in n.items() if v}


def spots(f) -> int:
    """How many hydroxides could be missing from the metals or drawn as water: bare places, and hydrogens on single oxygens of the metals."""
    return len(balance.places(f)) + sum(len(c) - 1 for c in f.fragments if len(c) < 5 and sorted(f.sym[list(c)]) == ["H"] * (len(c) - 1) + ["O"] and any(f.metal[j] for i in c for j, _ in f.nb[i]))


def look(text) -> dict:
    with tempfile.NamedTemporaryFile("w", suffix=".cif") as t: t.write(text); t.flush(); f = balance.Graph(framework.read_p1(t.name))
    M = np.where(f.metal)[0]; return dict(high=int(sum(highest(f, m) for m in M)), low=int(sum(least(str(f.sym[m])) for m in M)), room=room(f), spots=int(spots(f)))


def lacks(q, r, cells=1) -> str | None:
    """What the file lacks, by its charge balance q and what look() found, for `cells` calculated cells. "loose cations" for certain; "cations" or "anions" if a metal charge that is hardly ever met would have to
    replace them; "hydrogens" or "hydroxide" if there are places for them. None: the neighbours of the metals make their charges usual."""
    n = sum(r["room"].values()) * cells
    if q["verdict"] != "balanced": return "hydrogens" if q["protons_missing_at_least"] <= n else "loose cations"
    more, less = q["metal_charge_required"] - r["high"] * cells, r["low"] * cells - q["metal_charge_required"]
    return ("hydrogens" if more <= n else "cations") if more > 0 else ("hydroxide" if less <= r["spots"] * cells else "anions") if less > 0 else None
