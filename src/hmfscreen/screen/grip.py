"""Which metals hold a framework together?

The class rules for stability in water judge a framework by its weakest kind of bond between a metal and a linker. A crystal also holds metals that the framework can lose without
coming apart: ions and complexes in its pores, and alkali ions that merely touch a carboxylate. Their bonds say nothing about the framework, so they are left out here. An alkali metal
stays in if the rest reaches in fewer directions without it; then it is the alkali metal that holds the parts together.
"""
from __future__ import annotations
from . import pores
from .clean import Graph, components

ALKALI = {"Li", "Na", "K", "Rb", "Cs"}


def framework(f) -> tuple:
    """(the atoms of all parts that repeat, in how many directions the best of them does)"""
    P = [p for p in components(f) if p["rank"]]; return sorted(a for p in P for a in p["atoms"]), max((p["rank"] for p in P), default=0)


def look(text) -> dict:
    """{linkages: the bonds of the metals that hold the framework, None if only long bonds do; left_out: the other metals}"""
    f = pores.load(text); keep, rank = framework(f)
    if not keep: return dict(linkages=None, left_out=[])
    g = Graph(f.atoms[keep]); have = set(map(str, g.sym[g.metal]))
    if have & ALKALI and have - ALKALI:
        h = Graph(g.atoms[[e not in ALKALI for e in g.sym]]); rest, now = framework(h)
        if now == rank: g = Graph(h.atoms[rest])
    n = lambda x: {e: int(((x.sym == e) & x.metal).sum()) for e in map(str, x.sym[x.metal])}; a, b = n(f), n(g)
    return dict(linkages=g.linkages, left_out=sorted(e for e in a if a[e] > b.get(e, 0)))
