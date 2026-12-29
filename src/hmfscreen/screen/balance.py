"""The charge balance of a cleaned structure, with the linkers put right that the original rule miscounts.

framework.py tells the charge of a linker from its atoms and bonds, and clean.py balances the formula with it. About 143,000 supplied files are called neutral
by their collection, from the CSD's own chemical diagrams. Held against them, the rule fails for a few kinds of linkers nearly every time:

- Porphyrins and phthalocyanines. The rule counts every pyrrole nitrogen without hydrogen as an anion, so -4 for a porphyrin on a metal. Two of the four are
  imines, and the charge is -2. In the same way a dipyrrin is -1, not -2, and a corrole -3.
- N-oxides of pyridines, and rings that share a nitrogen, such as triazolopyrimidine. The rule takes that nitrogen for a pyridinium, but the molecule is neutral.
- Cyanocarbons such as TCNQ. They take one or two electrons from the metal, so their atoms do not tell their charge.
- Whatever the rule does not know at all: cyclopentadienyl, alkyl groups on tin, deprotonated amides, a lone nitrogen that lost its hydrogens. A molecule with
  all its electrons paired has an even number of them. If the counted charge leaves an odd number, the rule has failed and the charge is unknown. Radicals end up here too.

Before it calls a formula unbalanced, clean.py also accepts every oxidation state that was ever reported for the metal. That was meant for rhodium(II), but it lets
zinc(I) or copper(IV) excuse a file that lacks ions. Here only the metals in LOW may have a lower state than their inorganic compounds.

X-rays hardly see hydrogen. The original rule allows for it where oxygens on a metal lack hydrogens; here the same holds the other way round. On the metals in HARD
bound water gives up a proton in neutral water, so water, hydroxide and oxide occur side by side, and a file may give all of them hydrogens or lose the hydroxide with the solvent.
"""
from __future__ import annotations
import tempfile
from collections import Counter, defaultdict
import networkx as nx, numpy as np
from ase.data import atomic_numbers
from ase.geometry import find_mic, get_distances
from .. import framework
from . import clean

LOW = {"Re", "Ru", "Os", "Rh", "Ir"}          # judgement call: complexes of these metals with a metal-metal bond, carbon monoxide or olefins are stable at +1 and +2 and are used to build frameworks
HARD = {"Al", "Ga", "In", "Sc", "Ti", "V", "Cr", "Fe", "Zr", "Hf", "Th"}          # as ions of charge +3 or +4 they give up a proton at about pH 5 or below, lanthanides near pH 8 (Baes and Mesmer, 10.2475/ajs.281.7.935)
FLAT = {"Pd", "Pt", "Au"}          # with four ligands in a square they are complete
RULE = clean.Graph.fragment_charge


def pyrroles(f, comp) -> tuple:
    """(by how much the rule counts the pyrrole rings of a linker too negative, hydrogens missing on them). The first is None for a conjugated chain or cycle of rings that is not one of the known kinds."""
    ring, at = {}, defaultdict(list)
    for k, (ids, _) in enumerate(f.rings):
        n = [i for i in ids if f.sym[i] == "N"]
        if len(ids) == 5 and len(n) == 1 and n[0] in comp and all(f.sym[i] == "C" for i in ids if i != n[0]):
            ring[k] = n[0]
            for j, _ in f.nbs(n[0]):
                if j in ids: at[j].append(k)
    if len(ring) < 2: return 0, 0
    G = nx.MultiGraph(); G.add_nodes_from(ring); inside = {i for k in ring for i in f.rings[k][0]}
    bridge = lambda j: j not in inside and (f.sym[j] == "N" and len(f.nbs(j)) == 2 or f.sym[j] == "C" and len(f.nbs(j)) < 4 and not any(f.sym[x] == "O" and len(f.nbs(x)) == 1 for x, _ in f.nbs(j)))
    for c in list(at):
        for j, _ in f.nbs(c):
            ends = [j] if j in at else [e for e, _ in f.nbs(j) if e in at and not any({c, j, e} <= set(r) for r, _ in f.rings)] if bridge(j) else []          # not a corner of a benzene ring between two pyrroles
            for e in ends:
                if e > c: G.add_edges_from((k, m, dict(kind="bond" if e == j else "bridge")) for k in at[c] for m in at[e] if k != m)
    off = gone = 0
    for part in nx.connected_components(G):
        g = G.subgraph(part); b = sum(d["kind"] == "bridge" for *_, d in g.edges(data=True)); x = g.number_of_edges() - b
        if not b: continue
        known = {(2, 1, 0): (1, 1), (4, 4, 0): (2, 2), (4, 3, 1): (1, 3)}.get((len(part), b, x))          # rings, bridges, direct bonds: imine nitrogens, hydrogens of the free molecule
        if known is None: return None, 0
        N = [ring[k] for k in part]; off += known[0]
        if not any(f.metal[j] for i in N for j, _ in f.nb[i]): gone += max(0, known[1] - sum(len(f.nbs(i)) == 3 for i in N))
    return off, gone


def pyridinium(f, comp) -> int:
    """Six-membered rings that the rule takes for cations although each of their substituted nitrogens carries an oxygen or closes a five-membered ring."""
    five = [set(r) for r, _ in f.rings if len(r) == 5]; oxide = lambda i: any(f.sym[j] == "O" and len(f.nbs(j)) == 1 for j, _ in f.nbs(i)); out = 0
    for ids, _ in f.rings:
        if len(ids) != 6 or not set(ids) <= comp or any(f.sym[j] == "O" and len(f.nbs(j)) == 1 for i in ids if f.sym[i] == "C" for j, _ in f.nbs(i)): continue
        N = [i for i in ids if f.sym[i] == "N" and len(f.nbs(i)) == 3]; out += bool(N) and all(oxide(i) or any(i in r for r in five) for i in N)
    return out


def acceptor(f, comp) -> bool:
    """Does it hold a carbon with two nitrile groups, C=C(CN)2, or a cyanoimine, C=N-CN?"""
    nitrile = lambda i: f.sym[i] == "C" and len(f.nbs(i)) == 2 and any(f.sym[j] == "N" and len(f.nbs(j)) == 1 for j, _ in f.nbs(i))
    for i in comp:
        b = [j for j, _ in f.nbs(i)]
        if (f.sym[i] == "C" and len(b) == 3 and sum(map(nitrile, b)) == 2) or (f.sym[i] == "N" and len(b) == 2 and all(f.sym[j] == "C" for j in b) and sum(map(nitrile, b)) == 1): return True
    return False


def on_carbon(f) -> Counter:
    """{carbon: hydrogens that the file lacks on it}. A cleaned structure lacks none; before that some files do."""
    if not hasattr(f, "lacks"):
        new, C = clean.hydrogens(f)[0], np.where(f.sym == "C")[0]; f.lacks = Counter(int(C[get_distances(p, f.pos[C], cell=f.cell, pbc=True)[1][0].argmin()]) for p in new)
    return f.lacks


def bald(f, comp) -> int:
    """Hydrogens that a linker seems to lack, by the rules of clean.hydrogens(). A nitrogen at the end of a single bond lacks two."""
    lacks = on_carbon(f); out = sum(lacks[i] for i in comp) if lacks else 0
    for i in comp:
        N, s = f.nb[i], f.sym[i]
        if s not in "ON" or not N or any(f.sym[j] != "C" for j, _ in N): continue
        d = min(np.linalg.norm(v) for _, v in N); out += (s == "O" and len(N) == 1 and d > 1.30) or (s == "N" and (((d > 1.25) + (d > 1.30)) if len(N) == 1 else len(N) == 2 and d > 1.42))
    return out


def linker(f, comp) -> int | None:
    """Formal charge of a linker or ion, or None where its atoms do not tell it."""
    q = RULE(f, comp)
    if q is None: return None
    if tuple(sorted(map(str, f.sym[list(comp)]))) in clean.IONS: return q
    off, gone = pyrroles(f, comp)
    if off is None or acceptor(f, comp) or any(f.sym[i] == "Te" for i in comp): return None
    q += off - pyridinium(f, comp); return None if (sum(atomic_numbers[f.sym[i]] for i in comp) + bald(f, comp) + gone - q) % 2 else q


def places(f, only=None) -> list:
    """Metals with a bare place where one more ligand would bind. At the length of the metal's own bonds the ligand would keep at least 0.9 of the distance that its neighbours keep among themselves, and no other
    atom would be nearer to it than the metal. An octahedron without its tip gives 1, and somewhat less when the metal sinks into the base; complete shells leave 0.65 (octahedron), 0.71 (tetrahedron) and 0.81 (square antiprism).
    clean.open_sites() asks for a full 1 at tabulated bond lengths and so misses most five-coordinate aluminium, chromium and iron, and it does not see the second copper of a paddle wheel."""
    out, D = [], clean.fib(1000); heavy = np.where(f.sym != "H")[0]
    for m in np.where(f.metal)[0]:
        w = np.array([x for _, x in f.nb[m]])
        if len(w) < 2 or only and f.sym[m] not in only or len(w) == 4 and f.sym[m] in FLAT: continue
        g = np.linalg.norm(w[:, None] - w[None], axis=2)[np.triu_indices(len(w), 1)]; L = np.median(np.linalg.norm(w, axis=1)); P = L * D; P = P[np.linalg.norm(P[:, None] - w[None], axis=2).min(1) >= 0.9 * np.median(np.sort(g)[:len(w)])]
        if not len(P): continue
        v, r = find_mic(f.pos[heavy[heavy != m]] - f.pos[m], f.cell); v = v[r < 2 * L]
        if (np.linalg.norm(P[:, None] - v[None], axis=2) >= L).all(1).any(): out.append(int(m))
    return out


def node_protons(f) -> int:
    """Hydrogens on single oxygens that are bound to a hard metal, and bare places on such metals, each of which may have held a hydroxide."""
    on = lambda c: any(f.sym[j] in HARD for i in c for j, _ in f.nb[i]); return sum(len(c) - 1 for c in f.fragments if len(c) < 5 and sorted(f.sym[list(c)]) == ["H"] * (len(c) - 1) + ["O"] and on(c)) + len(places(f, HARD))


def balance(f, lost=0) -> dict:
    """The balance of clean.Graph with these charges, and with low oxidation states only for the metals that have them. lost: hydrogens missing on linkers."""
    from pymatgen.core import Element
    r = f.charge_balance(); lost += sum(pyrroles(f, c)[1] for c in f.fragments if len(c) > 20)
    if r["verdict"] != "unbalanced": return r
    need, (low, top) = r["metal_charge_required"], r["reachable"]
    if 0 < need - top <= 2 * r["bare_oxygens"] + lost: return dict(r, verdict="protons_missing", protons_missing_at_least=need - top)
    if 0 < low - need and HARD & set(map(str, f.sym[f.metal])) and low - need <= node_protons(f): return dict(r, verdict="node_hydroxide_unclear", surplus_charge=low - need)
    tot = {0}
    for s in map(str, f.sym[f.metal]): e = Element(s); st = {int(o) for o in e.icsd_oxidation_states or e.oxidation_states if o > 0} | ({1, 2} if s in LOW else set()); tot = {t + o for t in tot for o in st}
    return dict(r, verdict="undetermined", unusual_state=True) if need in tot else r


class Graph(clean.Graph):
    """The bond graph with these charges."""
    def fragment_charge(self, comp): return linker(self, comp)
    def balance(self, lost=0): return balance(self, lost)


def structure(text) -> dict:
    """The charge balance of a stored structure, for judge.early()."""
    with tempfile.NamedTemporaryFile("w", suffix=".cif") as t: t.write(text); t.flush(); f = Graph(framework.read_p1(t.name))
    r = f.balance(sum(v for k, v in clean.hydrogens(f)[1].items() if k != "oxygen on one metal"))
    if r["verdict"] == "undetermined" and "unusual_state" not in r: r["charge_not_told"] = sorted({clean.formula(f.sym[sorted(c)].tolist()) for c in f.fragments if f.fragment_charge(c) is None})[:5]
    if n := sum(pyrroles(f, c)[0] not in (0, None) for c in f.fragments if len(c) > 10): r["linkers_with_joined_pyrroles"] = n
    return r


def ask(c) -> bool:
    """Is there a formula to balance again? What the first rule could not tell stays untold."""
    q = c.get("charge"); return bool(q and c.get("metals")) and (q["verdict"] != "undetermined" or "unusual_state" in q)
