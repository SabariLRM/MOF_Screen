"""A second look at loose molecules that the cleaning took for neutral ones.

clean.py takes a molecule bound to nothing out of the pores unless its atoms show a charge. It misses ions it does not know and ions that a file draws
in an unusual way: guanidinium, picrate, an ammonium ion in two orientations at once, perchlorate with split oxygens. Where it sees that it cannot tell
the charge, it takes the molecule out if the rest is neutral without it. Copper or silver can make that true by taking another charge, so tosylate or
tetraphenylphosphonium may go as well. Four signs give them away, and a fifth the opposite mistake.

- A neutral molecule has an even number of electrons, stable radicals such as nitroxides apart. One with an odd number that lacks no hydrogen is an ion.
- A neutral molecule binds no more hydrogens than its other atoms have room for. If a file has more, it draws several orientations on top of each other.
- The framework lacks positive charge, and an amine was taken out of it. The amine may be an ammonium ion written without one hydrogen.
- Three oxygens that carry nothing sit on one sulfur: a sulfonate, which is an anion in any crystal grown from water or a common solvent.
- Carbon with two oxygens counted as a carboxylate, and one that is bound to nothing stayed as an anion. If the three atoms lie on a line it is carbon dioxide.

A file with one of these signs is cleaned once more with the rules below. An ion stays. What may be one stays unless the rest of the structure is neutral without it.
Whether it is neutral is then told by balance.py, which counts porphyrins and some other linkers right that the first cleaning miscounts. For that reason every file
in which the first cleaning could not tell the charge of a molecule gets the second look, too.
"""
from __future__ import annotations
import contextlib, re
from collections import Counter
import numpy as np
from ase.data import atomic_numbers
from . import balance, clean

NEUTRAL = {"He", "Ne", "Ar", "Kr", "Xe", "N2", "O2", "NO", "N2O", "O2S", "S8", "P4", "F6S"}          # neutral without carbon and hydrogen, atoms in alphabetical order
ONE_BOND = ("H", "F", "Cl", "Br", "I")


def crowded(n) -> bool: return sum(n[e] for e in ONE_BOND) > 2 * (n["C"] + n["Si"]) + n["N"] + n["P"] + n["B"] + 2
def uneven(n, more=0) -> bool: return (sum(k * atomic_numbers[e] for e, k in n.items()) + more) % 2 == 1                    # an odd number of electrons
def odd(n, more=0) -> bool: return bool(set(n) - {"C", *ONE_BOND}) and uneven(n, more)
def bare(n) -> bool: return not n["C"] and not n["H"] and "".join(f"{e}{n[e] if n[e] > 1 else ''}" for e in sorted(n)) not in NEUTRAL


def straight(f, comp) -> bool:
    """Carbon dioxide, and not a formate without its hydrogen: carbon and two oxygens on a line."""
    if sorted(map(str, f.sym[list(comp)])) != ["C", "O", "O"]: return False
    v = [w for i in comp if f.sym[i] == "C" for j, w in f.nb[i] if j in comp]; return len(v) == 2 and v[0] @ v[1] < np.cos(np.radians(150)) * np.linalg.norm(v[0]) * np.linalg.norm(v[1])


def doubtful(c) -> bool:
    """Does the record of a first cleaning show one of the signs?"""
    q = c.get("charge") or {}; poor = q.get("verdict") == "unbalanced" and q["metal_charge_required"] > q["reachable"][1]
    for a in c.get("audit") or ():
        told = a.get("reason") == "neutral molecule bound to nothing"
        if str(a.get("reason")).startswith("its charge cannot be told") or a["action"] == "kept" and a["what"] == "CO2 (-1)": return True
        if a["action"] != "removed" or not told or a["what"].startswith("water"): continue
        f = a["what"].split("(")[-1].rstrip(")")
        if not re.fullmatch(r"([A-Z][a-z]?\d*)+", f): return True          # named without a formula: an oxygen with more than three hydrogens
        n = Counter({e: int(k or 1) for e, k in re.findall(r"([A-Z][a-z]?)(\d*)", f)})
        if odd(n) or (uneven(n) and not n["C"] and not n["H"]) or (n["S"] and n["O"] >= 3) or crowded(n) or bare(n) or poor and n["N"]: return True
    return False


def look(f, comp) -> str | None:
    """What a loose molecule is that the first look found neutral: cation, ion (of unknown sign), unclear, or None if it is neutral after all."""
    comp = sorted(comp); n = Counter(map(str, f.sym[comp])); h, rest = n["H"], len(comp) - n["H"]
    if f.metal[comp].any() or any(f.metal[j] for i in comp for j, _ in f.nb[i]): return None
    if rest == 1 and n["O"]: return "unclear" if h > 3 and h % 4 else None                                   # four or eight hydrogens are water in several orientations, six may be hydronium in two
    if rest == 1 and n["N"]: return "cation" if h % 4 == 0 and h % 3 else "unclear"                          # ammonium in several orientations, or perhaps ammonia
    if any(f.sym[i] == "S" and sum(f.sym[j] == "O" and len(f.nb[j]) == 1 for j, _ in f.nb[i]) > 2 for i in comp) or uneven(n) and not n["C"] and not h: return "ion"          # a sulfonate; or bromine, iodine or oxygen atoms that cannot pair up
    if crowded(n) or bare(n): return "unclear"
    g = clean.Graph(f.atoms[comp]); new, gone = clean.hydrogens(g); by = lambda i: Counter(g.sym[j] for j, _ in g.nb[i]); at = {e: [i for i in range(g.n) if g.sym[i] == e] for e in "CNO"}
    if odd(n, len(new)) and not gone and not any(len(g.nb[i]) == 4 and any(g.sym[j] == "O" and len(g.nb[j]) == 1 for j, _ in g.nb[i]) for i in at["C"]):          # the last: an alcohol without its hydrogen
        if any(by(i) == {"C": 2, "O": 1} and any(g.sym[j] == "O" and len(g.nb[j]) == 1 for j, _ in g.nb[i]) for i in at["N"]): return "unclear"                    # a nitroxide radical is neutral
        return "cation" if any(sum(g.sym[j] == "N" and len(g.nb[j]) == 3 and not by(j)["O"] for j, _ in g.nb[i]) > 1 for i in at["C"]) else "ion"                   # amidinium and guanidinium: a carbon between nitrogens that all have three neighbours
    amine = lambda i: g.sym[i] == "N" and len(g.nb[i]) < 4 and not any(i in r for r, _ in g.rings) and all(np.linalg.norm(v) > 1.40 for j, v in g.nb[i] if g.sym[j] != "H")
    return "unclear" if any(map(amine, range(g.n))) else None


@contextlib.contextmanager
def rules():
    """The cleaning with the second look inside it."""
    loose, charge, total = clean.loose, clean.Graph.fragment_charge, clean.Graph.balance
    def fragment_charge(self, comp):
        if straight(self, comp): return 0
        q = charge(self, comp)
        if any(self.metal[j] for i in comp for j, _ in self.nb[i]): return balance.linker(self, comp)
        k = look(self, comp) if q == 0 else None; return q if k is None else 1 if k == "cation" else None
    def again(f, comp):
        k, name = loose(f, comp)
        if k == "ion" or not (x := look(f, comp)): return k, name
        return ("unclear" if x == "unclear" else "ion"), f"{name} (charge unknown)" if x == "ion" else name
    clean.loose, clean.Graph.fragment_charge, clean.Graph.balance = again, fragment_charge, balance.balance
    try: yield
    finally: clean.loose, clean.Graph.fragment_charge, clean.Graph.balance = loose, charge, total


def process(raw, name="x") -> dict:
    """clean.process(), and once more where its result shows one of the signs."""
    first = clean.process(raw, name)
    if not doubtful(first): return first
    with rules(): r = clean.process(raw, name)
    if r["defects"] and not first["defects"]: r["defects"] = {}; r["flags"] = sorted({*r["flags"], "disorder_unresolved"})          # only the molecule that stays now overlaps with itself
    return r | dict(second_look=True)
