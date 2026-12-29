"""Is the framework itself sound where check B finds something in a file that cannot be?

Refinement programs place most hydrogens by calculation, because X-rays hardly show them. The two hydrogens of a bound water drawn 1.0 A apart, or two hydrogens
of neighbouring groups on top of each other, are a mistake in the file but say nothing about the framework. The same holds for loose ions, which turn or sit in
several places. A perchlorate then looks smaller than it is. So the rules of check B are applied once more to the framework alone: without hydrogens and
without anything that hangs together with nothing. If it is sound, the file is a case for review and not a definite failure.

The limit for bonds, 0.9 of the sum of triple-bond radii, is wrong for S-O and Cl-O. There the sum, 1.48 and 1.46 A, is longer than the usual bond. For these two a bond is impossible below 0.9 of
the usual length. A file with nothing worse than that passes check B. Shorter ones are found in sulfonates and perchlorates that turn. If they are all that is wrong, that is a case for review too.
"""
from __future__ import annotations
from ase.data import covalent_radii
from ase.neighborlist import neighbor_list
from . import clean, pores
from .settings import limit

USUAL = {frozenset(("S", "O")): 1.45, frozenset(("Cl", "O")): 1.42}          # A; medians of 20,600 and 12,100 bonds in groups with three or more oxygens in the supplied files


def short(g) -> list:
    """The bonds that clean.defects() calls impossibly short, as shares of the usual length; 0 for elements other than S-O and Cl-O."""
    a, s, R, k = g.atoms, g.sym, clean.TRIPLE, limit("shortest_bond")["factor"]; r = covalent_radii[a.numbers]
    return [x / USUAL.get(frozenset((s[p], s[q])), float("inf")) for p, q, x in zip(*neighbor_list("ijd", a, 1.4)) if p < q and x >= min(r[p], r[q]) and s[p] in R and s[q] in R and x < k * (R[s[p]] + R[s[q]])]


def check(text) -> dict:
    """What check B finds in the framework alone, and in words what was left out."""
    f = pores.load(text); only = {"impossibly_short_bonds"}; k = limit("shortest_bond")["factor"]
    if set(clean.defects(f)) == only and min(short(f), default=0) >= k: return dict(defects={}, usual=True, note=f"S-O or Cl-O bonds within {1 - k:.0%} of their usual length, 1.45 and 1.42 A")
    g = clean.Graph(f.atoms[f.sym != "H"]); keep = sorted(i for p in clean.components(g) if p["rank"] for i in p["atoms"]) or list(range(g.n))
    if len(keep) < g.n: g = clean.Graph(g.atoms[keep])
    d = clean.defects(g)
    if set(d) == only and min(short(g), default=0) > 0: return dict(defects={}, note="Apart from S-O or Cl-O bonds that look too short, as they do in groups that turn, nothing is wrong with the framework's own atoms")
    return dict(defects=d, note="Without its hydrogens and loose ions nothing is wrong with the framework")
