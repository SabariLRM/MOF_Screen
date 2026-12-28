"""A periodic bond graph with the chemistry the gates and channels need."""
from __future__ import annotations
import re, warnings
from collections import defaultdict
from functools import cached_property
import numpy as np
from ase.data import atomic_numbers, covalent_radii
from ase import Atoms
from ase.geometry import cellpar_to_cell
from ase.neighborlist import neighbor_list
from rdkit import Chem

warnings.filterwarnings("ignore")
PT = Chem.GetPeriodicTable()
NONMETAL = set("H He B C N O F Ne Si P S Cl Ar As Se Br Kr Te I Xe At".split())
BOND_TOLERANCE_A = 0.4     # thresholds.yaml: bond_tolerance
RVDW = {s: PT.GetRvdw(z) for s, z in atomic_numbers.items() if 0 < z < 100}


def read_p1(path) -> Atoms:
    """Read a CoRE MOF CIF. Every file in the release is P1 with one operation and one column
    layout, so nothing is expanded; a file that differs is refused, not guessed at."""
    t = open(path).read()
    ops = re.findall(r"^\s*(?:\d+\s+)?'([^',]+,[^',]+,[^',]+)'\s*$", t, re.M)
    if [re.sub(r"\s", "", o) for o in ops] != ["x,y,z"]: raise ValueError(f"{path}: not a P1 file")
    par = [float(re.search(rf"^_cell_{k}\s+([\d.]+)", t, re.M)[1]) for k in ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")]
    head = re.findall(r"^\s*(_atom_site_\S+)", t, re.M); rows = [l.split() for l in t[t.rindex("_atom_site_"):].splitlines()[1:] if l.strip()]
    if any(len(r) != len(head) for r in rows): raise ValueError(f"{path}: irregular atom table")
    col = {k: i for i, k in enumerate(head)}
    X = [[float(r[col[f"_atom_site_fract_{x}"]]) for x in "xyz"] for r in rows]
    a = Atoms([r[col["_atom_site_type_symbol"]] for r in rows], cell=cellpar_to_cell(par), scaled_positions=X, pbc=True)
    if "_atom_site_charge" in col: a.info["q"] = [float(r[col["_atom_site_charge"]]) for r in rows]
    return a


class Framework:
    def __init__(self, path):
        a = read_p1(path); a.wrap()
        self.atoms, self.sym, self.cell = a, np.array(a.get_chemical_symbols()), a.cell.array
        self.pos, self.n = a.positions, len(a)
        self.metal = np.array([s not in NONMETAL for s in self.sym])
        r = covalent_radii[a.numbers]
        i, j, d, D = neighbor_list("ijdD", a, cutoff=2 * r.max() + BOND_TOLERANCE_A)
        ok = d < r[i] + r[j] + BOND_TOLERANCE_A
        ok &= ~((self.sym[i] == "H") & (self.sym[j] == "H"))
        ok &= ~(self.metal[i] & self.metal[j])
        ok &= ~((self.sym[i] == "H") & self.metal[j]) & ~((self.sym[j] == "H") & self.metal[i])
        self.nb = defaultdict(list)
        for a_, b_, v in zip(i[ok], j[ok], D[ok]):
            self.nb[int(a_)].append((int(b_), v))
        for k in range(self.n):                       # hydrogen has one bond: the shortest
            if self.sym[k] == "H" and len(self.nb[k]) > 1:
                keep = min(self.nb[k], key=lambda t: np.linalg.norm(t[1]))
                for b, _ in self.nb[k]:
                    if b != keep[0]: self.nb[b] = [t for t in self.nb[b] if t[0] != k]
                self.nb[k] = [keep]

    def el(self, i): return self.sym[i]
    def nbs(self, i, metals=False): return [(j, v) for j, v in self.nb[i] if metals or not self.metal[j]]
    def count(self, i, s): return sum(self.sym[j] == s for j, _ in self.nb[i])

    @cached_property
    def min_distance(self) -> float:
        d = neighbor_list("d", self.atoms, cutoff=1.5)
        return float(d.min()) if len(d) else None

    @cached_property
    def rings(self):
        """5- and 6-membered all-sp2 rings: (atom ids, coordinates unwrapped about the first)."""
        def sp2(i):
            k = len(self.nbs(i))
            return {"C": k == 3, "N": k in (2, 3), "O": k == 2, "S": k == 2}.get(self.sym[i], False)
        good = {i for i in range(self.n) if sp2(i)}
        found = {}
        for s in good:
            stack = [([s], [np.zeros(3)])]
            while stack:
                path, xyz = stack.pop()
                for j, v in self.nbs(path[-1]):
                    p = xyz[-1] + v
                    if j == s and len(path) in (5, 6) and np.linalg.norm(p) < 1e-3:
                        found.setdefault(frozenset(path), (list(path), np.array(xyz) + self.pos[s]))
                    elif j in good and j not in path and j > s and len(path) < 6:
                        stack.append((path + [j], xyz + [p]))
        return [r for r in found.values() if sum(self.sym[k] == "C" for k in r[0]) >= 1 or len(r[0]) == 5]

    @cached_property
    def carboxylates(self):
        out = []
        for i in np.where(self.sym == "C")[0]:
            o = [j for j, _ in self.nbs(i) if self.sym[j] == "O" and len(self.nbs(j)) == 1]
            if len(o) == 2 and len(self.nbs(i)) <= 3: out.append((int(i), o))
        return out

    @cached_property
    def fragments(self):
        """Connected components after the metals are removed."""
        seen, out = set(), []
        for s in range(self.n):
            if s in seen or self.metal[s]: continue
            comp, q = {s}, [s]
            while q:
                for j, _ in self.nbs(q.pop()):
                    if j not in comp: comp.add(j); q.append(j)
            seen |= comp; out.append(comp)
        return out

    def fragment_charge(self, comp):
        """Formal charge by valence rules, or None where the rules do not decide."""
        syms = sorted(self.sym[k] for k in comp)
        simple = {("O",): -2, ("H", "O"): -1, ("H", "H", "O"): 0, ("F",): -1, ("Cl",): -1, ("Br",): -1, ("I",): -1,
                  ("H", "H", "H", "N"): 0, ("N", "O", "O", "O"): -1, ("S",): -2,
                  ("F",) * 6 + ("Si",): -2, ("B",) + ("F",) * 4: -1, ("F",) * 6 + ("P",): -1, ("Cl", "O", "O", "O", "O"): -1,
                  ("H",) * 4 + ("N",): 1, ("O", "O", "O", "O", "S"): -2}
        if tuple(syms) in simple: return simple[tuple(syms)]
        q, used = 0, set()
        for c, o in self.carboxylates:
            if c in comp: q -= 1; used |= {c, *o}
        for ids, _ in self.rings:
            if not set(ids) <= comp: continue
            sub = [i for i in ids if self.sym[i] == "N" and len(self.nbs(i)) == 3]        # N carrying H or C outside the ring
            oxo = any(self.sym[j] == "O" and len(self.nbs(j)) == 1 for i in ids if self.sym[i] == "C" for j, _ in self.nbs(i))
            if not oxo and ((len(ids) == 6 and sub) or (len(ids) == 5 and len(sub) >= 2)): q += 1   # pyridinium, imidazolium
            if len(ids) != 5: continue
            ns = [i for i in ids if self.sym[i] == "N"]
            if ns and all(self.sym[i] in "CN" for i in ids) and all(len(self.nbs(i)) == 2 for i in ns): q -= 1
        for k in comp - used:
            s, deg = self.sym[k], len(self.nbs(k))
            if s in ("P", "B", "Si", "As", "Se", "I") or (s == "S" and deg > 2): return None
            if s == "O" and deg == 1 and any(self.metal[j] for j, _ in self.nb[k]): return None   # alkoxide, phenolate or bound ketone
            if s == "N" and deg == 4: q += 1; continue
            if s == "N" and deg == 1 and not self.count(k, "C"): return None
            if s == "C" and deg == 2 and not any(self.sym[j] in "CN" and len(self.nbs(j)) <= 2 for j, _ in self.nbs(k)): return None
            if s == "C" and deg == 1: return None
        return q

    def charge_balance(self) -> dict:
        """Do the linker charges ask for oxidation states these metals have?"""
        from pymatgen.core import Element
        m = [str(s) for s in self.sym[self.metal]]
        qs = [self.fragment_charge(c) for c in self.fragments]
        if not m: return dict(verdict="no_metal")
        if any(q is None for q in qs):
            return dict(verdict="undetermined", undetermined_fragments=sum(q is None for q in qs))
        need = -sum(qs)
        # Oxidation states of each element; the reachable totals are found by set addition.
        tot = {0}
        for s in m:
            st = [o for o in Element(s).icsd_oxidation_states if o > 0] or [o for o in Element(s).oxidation_states if o > 0]
            tot = {t + o for t in tot for o in st}
        bare = sum(1 for c in self.fragments if len(c) == 1 and self.sym[next(iter(c))] == "O")
        d = dict(metal_charge_required=need, reachable=[min(tot), max(tot)], bare_oxygens=bare)
        if need in tot: return dict(verdict="balanced", **d)
        gap = need - max(tot)
        # Each proton restored to a bare node oxygen lowers the required charge by one (two make water).
        if 0 < gap <= 2 * bare: return dict(verdict="node_protons_missing", protons_missing_at_least=gap, **d)
        return dict(verdict="unbalanced", **d)

    @cached_property
    def linkages(self):
        """Which donor groups hold the metals, and how many bonds each contributes."""
        carb = {o for _, os in self.carboxylates for o in os}
        az, py = set(), set()
        for ids, _ in self.rings:
            for i in ids:
                if self.sym[i] == "N": (az if len(ids) == 5 else py).add(i)
        out = defaultdict(lambda: defaultdict(int))
        for m in np.where(self.metal)[0]:
            for j, _ in self.nb[int(m)]:
                k = ("carboxylate" if j in carb else "azolate" if j in az else "pyridyl" if j in py
                     else {"O": "other_O", "N": "other_N"}.get(self.sym[j], self.sym[j]))
                out[str(self.sym[m])][k] += 1
        return {k: dict(v) for k, v in out.items()}
