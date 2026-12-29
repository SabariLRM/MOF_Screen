"""Solvent and gas molecules on a metal that the cleaning could not name.

framework.py does not tell the charge of a molecule in which an oxygen touches a metal and only one other atom, because an alkoxide looks like that as well as a ketone.
Dimethylformamide, the commonest solvent of all, is such a molecule. So are its relatives, dimethyl sulfoxide, acetone, and carbon monoxide or nitrogen on a metal.
clean.py therefore took them for a part of the framework: a crystal with dimethylformamide on its metals and the same crystal without it counted as two frameworks,
and the charge of the first could not be balanced.

Here their formulas give them away. For the charge the formula has to fit exactly, hydrogens included. To tell which framework it is, it does not matter whether a file lacks some of
their hydrogens or whether the oxygen on a metal is a superoxide, so the names in LIKE are enough for a molecule that one metal holds.
"""
from __future__ import annotations
import contextlib
from collections import Counter
import networkx as nx
from . import balance, clean, ions, nets, pores

NEUTRAL = {"C3H7NO", "C4H9NO", "C5H11NO", "C5H9NO", "C2H5NO", "CH3NO", "C2H6OS", "C3H6O", "C5H10N2O", "C3H6N2O", "CH4N2O", "C6H18N3OP", "C4H8O2S", "CO", "N2", "CO2"}
LIKE = {"C3NO": "dimethylformamide", "C4NO": "dimethylacetamide", "C5NO": "diethylformamide or N-methylpyrrolidone", "C2NO": "N-methylformamide or acetamide", "CNO": "formamide", "C2OS": "dimethyl sulfoxide",
        "C3O": "propanol or acetone", "C2O": "ethanol", "CO": "methanol", "C5N2O": "1,3-dimethyl-2-imidazolidinone", "C3N2O": "2-imidazolidinone", "CN2O": "urea", "C6N3OP": "hexamethylphosphoramide", "C4O2S": "sulfolane"}
GAS = {"CO": "carbon monoxide", "N2": "nitrogen", "O2": "oxygen", "NO": "nitric oxide", "CO2": "carbon dioxide", "O2S": "sulfur dioxide"}
LINKER, TERMINAL = balance.linker, clean.terminal


def six_ring(f, comp) -> bool:
    """A ring of six atoms, found without looking at hydrogens, which a file may lack. It marks a phenolate or a pyridine N-oxide, which is a ligand and no solvent."""
    g = nx.Graph([(a, j) for a in comp for j, _ in f.nb[a] if j in comp and "H" not in (f.sym[a], f.sym[j])]); return any(len(c) == 6 for c in nx.cycle_basis(g))


def named(f, comp) -> str | None:
    """What sits on a metal, if it is one of these molecules, on this metal only, and held by oxygen or sulfur. A gas may hold on by any atom."""
    if len(comp) > 30 or f.fragment_charge(set(comp)) is not None and not ions.straight(f, comp): return None
    s = [str(f.sym[a]) for a in comp]; on = [(a, j) for a in comp for j, _ in f.nb[a] if f.metal[j]]
    if not on or len({j for _, j in on}) > 1 or len(on) > 2: return None
    if (g := GAS.get(clean.formula(s))): return g
    return (n := LIKE.get(clean.formula(s, False))) and {str(f.sym[a]) for a, _ in on} <= {"O", "S"} and not six_ring(f, set(comp)) and n or None


def linker(f, comp) -> int | None:
    q = LINKER(f, comp); return 0 if ions.straight(f, comp) or q is None and len(comp) < 40 and clean.formula([str(f.sym[a]) for a in comp]) in NEUTRAL else q


def terminal(f) -> list:
    out = TERMINAL(f); have = {min(c) for c, _ in out}; return out + [(c, n) for c in f.fragments if min(c) not in have and (n := named(f, c))]


@contextlib.contextmanager
def rules():
    """Balance the charge and identify the framework with these molecules known."""
    balance.linker, clean.terminal = linker, terminal
    try: yield
    finally: balance.linker, clean.terminal = LINKER, TERMINAL


def look(text) -> dict:
    """Nothing for a structure without such molecules. Otherwise which of them sit on one metal, the charge balance, and what identifies the framework without them."""
    f = pores.load(text); on = Counter(n for c in f.fragments if (n := named(f, c)))
    if not on and not any(LINKER(f, c) is None and linker(f, c) == 0 for c in f.fragments): return {}
    with rules(): return dict(on_metals=dict(on), charge=balance.structure(text), **(dict(net=nets.framework(text)) if on else {}))
