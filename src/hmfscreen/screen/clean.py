"""One CIF from any source, read and cleaned. The original is only read.

What comes out is a P1 copy, a list of everything that was changed and why, and the facts the cheap checks need.
Unbound neutral molecules are removed. Coordinated solvent and charged species stay. A loose molecule whose charge
cannot be told is removed only if everything else is neutral without it; otherwise it stays and is flagged.
Hydrogens missing on carbon, whose places follow from the geometry, are added to a second copy used for calculations.
"""
from __future__ import annotations
import gzip, math, re
from collections import Counter
from pathlib import Path
import gemmi, numpy as np
from ase import Atoms
from ase.build import niggli_reduce
from ase.data import atomic_numbers, covalent_radii
from ase.geometry import cellpar_to_cell
from ase.neighborlist import neighbor_list
from scipy.spatial import cKDTree
from .. import db, framework, identity, widom
from ..channels import fib
from ..framework import RVDW, Framework
from .settings import limit

# Loose or terminal neutral molecules by their atoms other than hydrogen. Only used to name them and to tell solvent from linker.
SOLVENTS = {"O": "water", "CO": "methanol", "C2O": "ethanol", "C3O": "propanol or acetone", "C4O": "tetrahydrofuran, butanol or diethyl ether", "C3NO": "dimethylformamide", "C4NO": "dimethylacetamide",
            "C5NO": "diethylformamide or N-methylpyrrolidone", "C2NO": "N-methylformamide or acetamide", "CNO": "formamide", "C2N": "acetonitrile, dimethylamine or ethylamine", "C2OS": "dimethyl sulfoxide", "C4O2": "dioxane or ethyl acetate",
            "C2O2": "ethylene glycol or acetic acid", "CO2": "carbon dioxide or formic acid", "CCl2": "dichloromethane", "CCl3": "chloroform", "C6": "benzene or hexane", "C7": "toluene", "C8": "xylene", "C5N": "pyridine", "C5N2O": "1,3-dimethyl-2-imidazolidinone",
            "CN2O": "urea", "CNO2": "nitromethane", "C6NO2": "nitrobenzene", "C6Cl": "chlorobenzene", "C7N": "benzonitrile or benzylamine", "N": "ammonia", "N2": "nitrogen", "O2": "oxygen", "C": "methane", "C2": "ethane, ethene or ethyne", "C3": "propane or propene", "C5NO2": "amino acid ester or similar", "C3O2": "propanediol or dimethoxymethane"}
IONS = {tuple(sorted(re.findall("[A-Z][a-z]?", k))): q for k, q in {"NNN": -1, "CNS": -1, "CNO": -1, "CNSe": -1, "CN": -1, "CCNNN": -1, "CCCCNNN": -1, "NOO": -1, "HS": -1, "SS": -2, "III": -1, "BHHHH": -1, "CFFFOOOS": -1, "AsFFFFFF": -1,
        "COOO": -2, "HCOOO": -1, "HOOOOS": -1, "OOOS": -2, "OOOSe": -2, "OOOOSe": -2, "OOOOP": -3, "HOOOOP": -2, "HHOOOOP": -1, "HOOOP": -2, "HHHO": 1}.items()}          # whole anions and cations, beyond Framework.fragment_charge()
TRIPLE = dict(B=0.73, C=0.60, N=0.54, O=0.53, F=0.53, Si=1.02, P=0.94, S=0.95, Cl=0.93, As=1.06, Se=1.07, Br=1.10, Te=1.21, I=1.25)          # A, 10.1002/chem.200401299
CH = 1.089                    # A, mean C-H length from neutron diffraction, 10.1107/S0108768110012048
NEIGHBOURS = 100              # length of the average-minimum-distance vector


class Unreadable(ValueError): pass


class Graph(Framework):
    """The pipeline's own bond graph, from atoms in memory instead of a file, with a more careful charge balance."""
    def __init__(self, atoms):
        keep = framework.read_p1; framework.read_p1 = lambda a: a.copy()
        try: super().__init__(atoms)
        finally: framework.read_p1 = keep

    def fragment_charge(self, comp):
        """The original rule, but it knows more small ions (it counted thiocyanate and dicyanamide as neutral) and does not guess whether sulfur on one carbon is a thiolate or a thione."""
        if (q := IONS.get(tuple(sorted(map(str, self.sym[list(comp)]))))) is not None: return q
        return None if any(self.sym[k] == "S" and len(self.nbs(k)) == 1 for k in comp) else super().fragment_charge(comp)

    def balance(self, lost=0) -> dict:
        """The original charge balance with two excuses before a formula is called unbalanced: `lost` hydrogens that the file seems to lack on
        its linkers, and oxidation states that exist for a metal but are not among those of its inorganic compounds, such as rhodium(II)."""
        from pymatgen.core import Element
        r = self.charge_balance()
        if r["verdict"] != "unbalanced": return r
        need, top = r["metal_charge_required"], r["reachable"][1]
        if 0 < need - top <= 2 * r["bare_oxygens"] + lost: return dict(r, verdict="protons_missing", protons_missing_at_least=need - top)
        tot = {0}
        for s in map(str, self.sym[self.metal]): st = {int(o) for o in (*Element(s).oxidation_states, *Element(s).icsd_oxidation_states) if o > 0}; tot = {t + o for t in tot for o in st}
        return dict(r, verdict="undetermined", unusual_state=True) if need in tot else r


class Part:
    """Some atoms of a graph, with what identity.signature() needs."""
    def __init__(self, f, ids):
        new = {int(i): k for k, i in enumerate(sorted(ids))}; self.n, self.sym = len(new), f.sym[sorted(new)]
        self.nb = [[(new[j], None) for j, _ in f.nb[i] if j in new] for i in new]
    def count(self, i, s): return sum(self.sym[j] == s for j, _ in self.nb[i])


def element(symbol, label) -> str | None:
    """D is hydrogen. Oxidation states and running numbers are dropped. None if neither column names an element."""
    for t in (symbol, label):
        m = re.match(r"([A-Za-z]{1,2})", str(t or "").strip("'\" "))
        if not m: continue
        for s in (m[1].capitalize(), m[1][0].upper()):
            if s in ("D", "T"): return "H"
            if s in atomic_numbers and s != "X": return s
    return None


def operations(b) -> tuple:
    """The file's symmetry operations, or those of the space group it names. Without either the atoms are taken as the whole cell."""
    for k in ("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz", "_space_group_symop.operation_xyz"):
        if x := [gemmi.cif.as_string(v) for v in b.find_values(k)]: return [gemmi.Op(v) for v in x], None
    for k in ("_space_group_name_H-M_alt", "_symmetry_space_group_name_H-M", "_space_group_name_Hall", "_symmetry_space_group_name_Hall"):
        v = b.find_value(k); g = gemmi.find_spacegroup_by_name(gemmi.cif.as_string(v)) if v else None
        if g: return list(g.operations()), None if g.number == 1 else f"operations taken from the space group name {g.hm}"
    return [gemmi.Op("x,y,z")], "no symmetry given: the listed atoms are taken as the whole cell"


def read(raw: bytes) -> tuple:
    """Atoms of the full unit cell, their occupancies and disorder groups, and notes."""
    if raw[:2] == b"\x1f\x8b": raw = gzip.decompress(raw)
    try: doc = gemmi.cif.read_string(raw.decode("utf-8", "replace"))
    except Exception as e: raise Unreadable(f"not a valid CIF: {str(e)[:160]}")
    have = [b for b in doc if len(b.find_values("_atom_site_fract_x"))]
    if not have: raise Unreadable("no atom coordinates")
    b, notes = have[0], []
    if len(have) > 1: notes.append(dict(action="note", reason=f"the file holds {len(have)} structures; the first is used"))
    par = [gemmi.cif.as_number(b.find_value(f"_cell_{k}") or "?") for k in ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")]
    if not all(math.isfinite(x) and x > 0 for x in par): raise Unreadable("the unit cell is incomplete")
    cell = cellpar_to_cell(par)
    if not np.isfinite(cell).all() or abs(np.linalg.det(cell)) < 1: raise Unreadable("the unit cell has no volume")
    t = b.find("_atom_site_", ["fract_x", "fract_y", "fract_z", "?type_symbol", "?label", "?occupancy", "?disorder_group", "?disorder_assembly"])
    get = lambda r, k: gemmi.cif.as_string(r[k]) if r.has(k) else ""; rows, lost, odd = [], 0, set()
    for r in t:
        x = [gemmi.cif.as_number(r[k]) for k in range(3)]; s = element(get(r, 3), get(r, 4))
        if s is None: odd.add(get(r, 3) or get(r, 4)); continue
        if not all(map(math.isfinite, x)): lost += 1; continue
        o = gemmi.cif.as_number(r[5]) if r.has(5) else 1.0; rows.append((s, x, o if math.isfinite(o) else 1.0, get(r, 6).strip(".? "), get(r, 7).strip(".? ")))
    if not rows: raise Unreadable("no atom coordinates")
    if odd: notes.append(dict(action="removed", what=", ".join(sorted(odd))[:80], count=len(odd), reason="site type is not an element"))
    if lost: notes.append(dict(action="removed", what="sites", count=lost, reason="no coordinates in the file"))
    try: ops, why = operations(b)
    except Exception as e: raise Unreadable(f"symmetry operations cannot be read: {str(e)[:100]}")
    if why: notes.append(dict(action="note", reason=why))
    X = np.array([r[1] for r in rows]); keep, img = [], []
    if len(ops) > 1:
        R = np.array([o.rot for o in ops], float) / gemmi.Op.DEN; T = np.array([o.tran for o in ops], float) / gemmi.Op.DEN; A = np.einsum("oij,aj->aoi", R, X) + T[None]; A -= np.floor(A)
        for i in range(len(X)):
            d = A[i][:, None] - A[i][None]; d = np.linalg.norm((d - np.rint(d)) @ cell, axis=2); first = [k for k in range(len(ops)) if not (d[k, :k] < 0.4).any()]          # copies on a special position are one atom
            keep += [i] * len(first); img += [A[i, k] for k in first]
        notes.append(dict(action="expanded", what=f"{len(X)} sites to {len(keep)} atoms", count=len(ops), reason="symmetry operations applied to get the full cell"))
    else: keep, img = list(range(len(X))), X - np.floor(X)
    return Atoms([rows[i][0] for i in keep], cell=cell, scaled_positions=np.array(img), pbc=True), np.array([rows[i][2] for i in keep]), [rows[i][3:] for i in keep], notes


def disorder(a, occ, group, notes, flags) -> Atoms:
    """Keep the most occupied of the alternatives a file names, one per assembly. Everything kept counts as fully occupied."""
    if (occ > 0.999).all() and not any(g for g, _ in group): return a
    flags.append("disorder"); total = Counter(); keep = np.ones(len(a), bool)
    for o, (g, s) in zip(occ, group):
        if g and g != "0": total[s, g] += o
    best = {s: max((k for k in total if k[0] == s), key=lambda k: (round(total[k], 6), k[1]))[1] for s in {s for s, _ in total}}
    for i, (g, s) in enumerate(group): keep[i] = not g or g == "0" or best[s] == g
    if (~keep).any(): notes.append(dict(action="removed", what="atoms of less occupied alternatives", count=int((~keep).sum()), reason="the file describes disorder; the most occupied alternative is kept"))
    if n := int((occ[keep] < 0.999).sum()): notes.append(dict(action="occupancy", what="atoms set to full occupancy", count=n, reason="the calculations need whole atoms"))
    a = a[keep]; o = occ[keep]; i, j = neighbor_list("ij", a, 0.8)
    if any(o[p] < 0.999 and o[q] < 0.999 for p, q in zip(i, j)): flags.append("disorder_unresolved")
    return a


def merge(a, notes) -> Atoms:
    """Two atoms of one element at the same place are one atom written twice."""
    i, j = neighbor_list("ij", a, 0.05); s = a.get_chemical_symbols(); drop = sorted({int(max(p, q)) for p, q in zip(i, j) if p != q and s[p] == s[q]})
    if drop: notes.append(dict(action="removed", what="atoms listed twice", count=len(drop), reason="same element at the same position")); del a[drop]
    return a


def span(T) -> tuple:
    """Rank of the lattice that integer vectors generate, and its index if the rank is three."""
    M, r, det = [list(t) for t in T], 0, 1
    for c in range(3):
        while len(nz := [i for i in range(r, len(M)) if M[i][c]]) > 1:
            p = min(nz, key=lambda i: abs(M[i][c]))
            for i in nz:
                if i != p: q = M[i][c] // M[p][c]; M[i] = [x - q * y for x, y in zip(M[i], M[p])]
        if nz: M[r], M[nz[0]] = M[nz[0]], M[r]; det *= abs(M[r][c]); r += 1
    return r, det if r == 3 else None


def components(f) -> list:
    """Connected parts: their atoms, in how many directions each repeats, and how many separate nets a three-dimensional one stands for."""
    I = np.repeat(np.arange(f.n), [len(f.nb[i]) for i in range(f.n)]); J = np.array([j for i in range(f.n) for j, _ in f.nb[i]], int); V = np.array([v for i in range(f.n) for _, v in f.nb[i]]).reshape(-1, 3)
    S = np.rint((V - f.pos[J] + f.pos[I]) @ np.linalg.inv(f.cell)).astype(int).tolist() if len(J) else []; at = [[] for _ in range(f.n)]; seen, out = {}, []
    for i, j, s in zip(I.tolist(), J.tolist(), S): at[i].append((j, s))
    for s in range(f.n):
        if s in seen: continue
        seen[s] = (0, 0, 0); q, comp, T = [s], [s], set()
        while q:
            i = q.pop(); o = seen[i]
            for j, d in at[i]:
                t = (o[0] + d[0], o[1] + d[1], o[2] + d[2]); k = seen.get(j)
                if k is None: seen[j] = t; comp.append(j); q.append(j)
                elif t != k: T.add((t[0] - k[0], t[1] - k[1], t[2] - k[2]))
        r, n = span(T); out.append(dict(atoms=sorted(comp), rank=r, nets=n))
    return out


class Contacts:
    """The graph with every metal also joined to each donor atom inside the sum of their van der Waals radii. Used only when the ordinary bond rule
    finds no framework: lead, silver, alkali metals and copper hold many of them by bonds longer than that rule allows."""
    def __init__(self, f):
        self.n, self.pos, self.cell = f.n, f.pos, f.cell; self.nb = {i: list(f.nb[i]) for i in range(f.n)}; r = np.array([RVDW[s] for s in f.sym]); donor = ~f.metal & ~np.isin(f.sym, ["C", "H"])
        i, j, d, D = neighbor_list("ijdD", f.atoms, float(r[f.metal].max() + 2.0) if f.metal.any() else 1.0); k = ((f.metal[i] & donor[j]) | (f.metal[j] & donor[i])) & (d < r[i] + r[j])
        for a, b, v in zip(i[k], j[k], D[k]): self.nb[int(a)].append((int(b), v))


def formula(sym, hydrogen=True) -> str:
    c = Counter(s for s in sym if hydrogen or s != "H"); return "".join(f"{e}{c[e] if c[e] > 1 else ''}" for e in sorted(c, key=lambda e: (e != "C", e != "H", e)))


def reduced(sym) -> str:
    """Formula with the common factor of all counts taken out, carbon and hydrogen first."""
    c = Counter(sym); g = math.gcd(*c.values()); return "".join(f"{e}{c[e] // g if c[e] > g else ''}" for e in sorted(c, key=lambda e: (e != "C", e != "H", e)))


def loose(f, comp) -> tuple:
    """What a molecule bound to nothing is: ion, neutral or unclear, with its name."""
    s = list(f.sym[comp]); name, heavy, nh = formula(s), formula(s, False), s.count("H")
    if f.metal[comp].any(): return ("ion" if len(comp) == 1 else "metal complex"), name
    if heavy == "O": return ({3: "ion"}.get(nh, "neutral")), {0: "water without its hydrogens", 1: "water or hydroxide"}.get(nh, "water" if nh == 2 else "hydronium")
    if heavy in ("Cl", "Br", "I", "F"): return "ion", name
    q = f.fragment_charge(set(comp))
    if q: return "ion", f"{name} ({q:+d})"
    bare = [i for i in comp if f.sym[i] == "N" and len(f.nb[i]) < 3 and not any(i in r for r, _ in f.rings) and all(np.linalg.norm(v) > 1.40 for _, v in f.nb[i])]          # an amine without its hydrogens may be the ammonium ion
    if q is None or bare or not heavy: return "unclear", name
    return "neutral", f"{SOLVENTS[heavy]} ({name})" if heavy in SOLVENTS else name


def balance(f, ids) -> dict:
    """Charge balance of part of the structure."""
    return (f if len(ids) == f.n else Graph(f.atoms[sorted(ids)])).balance()


def unbound(f, parts, notes, flags) -> list:
    """Atoms that stay after everything unbound and neutral is taken out."""
    if not any(p["rank"] for p in parts):
        if any(p["rank"] for p in components(Contacts(f))): flags.append("held_by_long_bonds"); notes.append(dict(action="kept", what="everything", count=f.n, reason="the framework is held together only by long metal contacts, so unbound molecules cannot be told apart"))
        return list(range(f.n))                    # otherwise separate molecules: check B says so
    kind = [(p, *loose(f, p["atoms"])) for p in parts if not p["rank"]]; stay = [i for p in parts if p["rank"] for i in p["atoms"]]; gone, ions, unclear = Counter(), Counter(), []
    for p, k, name in kind:
        if k == "neutral": gone[name] += 1
        elif k == "unclear": unclear.append((p, name))
        else: ions[k, name] += 1; stay += p["atoms"]
    if unclear:
        ok = balance(f, stay)["verdict"] == "balanced"; what = Counter(n for _, n in unclear)
        for n, k in what.items(): notes.append(dict(action="removed" if ok else "kept", what=n, count=k, reason="its charge cannot be told from its atoms; " + ("the rest of the structure is neutral without it, so it is a guest" if ok else "the rest of the structure is not shown to be neutral without it, so it stays")))
        if not ok: flags.append("unclear_molecule_kept"); stay += [i for p, _ in unclear for i in p["atoms"]]
    for n, k in gone.items():
        notes.append(dict(action="removed", what=n, count=k, reason="neutral molecule bound to nothing"))
        if n.startswith("water ") and "without" in n or n == "water or hydroxide": flags.append("water_without_hydrogens_removed")
        elif "(" not in n and n != "water": flags.append("neutral_guest_not_a_common_solvent_removed")
    for (k, n), m in ions.items():
        notes.append(dict(action="kept", what=n, count=m, reason="charged, so it may balance the framework" if k == "ion" else "a separate metal complex; it may balance the framework")); flags.append("counterions" if k == "ion" else "metal_complex_kept")
    return sorted(stay)


def terminal(f) -> list:
    """Neutral solvent-like molecules bound to one metal only: (atoms, name)."""
    out = []
    for c in f.fragments:
        on = {j for i in c for j, _ in f.nb[i] if f.metal[j]}; links = sum(f.metal[j] for i in c for j, _ in f.nb[i])
        if len(on) != 1 or links > 2: continue
        s = [str(x) for x in f.sym[list(c)]]; h = formula(s, False)
        if h == "O": out.append((c, {0: "oxygen without hydrogens", 1: "hydroxide", 2: "water"}.get(s.count("H"), "water")))
        elif h in SOLVENTS and f.fragment_charge(set(c)) == 0: out.append((c, SOLVENTS[h]))
    return out


def hydrogens(f) -> tuple:
    """Places of hydrogens missing on carbon, and how many oxygens and nitrogens seem to lack one. The latter are only counted, because several places are possible."""
    new, bare, u = [], Counter(), lambda v: v / np.linalg.norm(v)
    for i in range(f.n):
        s, N = f.sym[i], f.nb[i]; v = [w for _, w in N]; d = [np.linalg.norm(w) for w in v]
        if s == "C" and len(N) in (1, 2, 3):
            if len(N) == 3:
                b = -sum(map(u, v)); h = abs(np.dot(u(np.cross(v[1] - v[0], v[2] - v[0])), v[0]))          # height of the carbon above its three neighbours: 0 if flat, 0.5 A if tetrahedral
                if h > 0.3: new.append(f.pos[i] + CH * u(b))
            elif len(N) == 2:
                c = np.dot(u(v[0]), u(v[1]))
                if c < math.cos(math.radians(160)) or any(f.metal[j] for j, _ in N): continue
                b = u(-(u(v[0]) + u(v[1])))
                if min(d) > 1.44 or (min(d) > 1.39 and all(f.sym[j] in "NO" for j, _ in N)): n = u(np.cross(v[0], v[1])); new += [f.pos[i] + CH * (math.cos(math.radians(54.75)) * b + k * math.sin(math.radians(54.75)) * n) for k in (1, -1)]          # single bonds only: CH2
                else: new.append(f.pos[i] + CH * b)
            else:
                j = N[0][0]
                if f.metal[j] or d[0] < 1.25: continue                     # carbide, cyanide, carbon monoxide or the end of an alkyne
                o = -u(v[0]); w = next((x for k, x in f.nb[j] if np.linalg.norm(np.cross(u(x), o)) > 0.1), None); e = u(np.cross(o, w)) if w is not None else u(np.cross(o, [1, 0, 0] if abs(o[0]) < 0.9 else [0, 1, 0])); g = np.cross(o, e)
                if d[0] < 1.42: new += [f.pos[i] + CH * (0.5 * o + k * math.sqrt(0.75) * g) for k in (1, -1)]           # =CH2
                else: new += [f.pos[i] + CH * (o / 3 + math.sqrt(8) / 3 * (math.cos(t) * g + math.sin(t) * e)) for t in np.radians([0, 120, 240])]
        elif s == "O" and len(N) == 1 and f.sym[N[0][0]] == "C" and d[0] > 1.30: bare["oxygen on carbon"] += 1
        elif s == "O" and len(N) == 1 and f.metal[N[0][0]]: bare["oxygen on one metal"] += 1
        elif s == "N" and len(N) == 1 and f.sym[N[0][0]] == "C" and d[0] > 1.25: bare["nitrogen on carbon"] += 1
        elif s == "N" and len(N) == 2 and min(d) > 1.42 and all(f.sym[j] == "C" for j, _ in N): bare["nitrogen between carbons"] += 1
    return new, dict(bare)


def open_sites(f) -> list:
    """Metals with a direction in which one more oxygen would fit as well as their own neighbours do. The rule of channels.contacts()."""
    out, D = [], fib(1000)
    for m in np.where(f.metal)[0]:
        w = np.array([x for _, x in f.nb[m]])
        if len(w) < 2: continue
        g = np.linalg.norm(w[:, None] - w[None], axis=2)[np.triu_indices(len(w), 1)]; L = covalent_radii[atomic_numbers[f.sym[m]]] + covalent_radii[8]
        if (np.linalg.norm(L * D[:, None] - w[None], axis=2) >= np.median(np.sort(g)[:len(w)])).all(1).any(): out.append(int(m))
    return out


CENTRED = np.array([(3, 3, 0), (3, 0, 3), (0, 3, 3), (3, 3, 3), (3, 0, 0), (0, 3, 0), (0, 0, 3), (4, 2, 2), (2, 4, 4), (2, 4, 2), (4, 2, 4), (4, 4, 2), (2, 2, 4)])          # sixths of the cell: face-, side- and body-centred, doubled along an axis, rhombohedral


def primitive(a, tol=0.01) -> tuple:
    """The same crystal in its smallest cell, if a fraction of the file's cell already repeats: (atoms, how many times smaller). Atoms keep their places."""
    s, h, z = a.get_scaled_positions() % 1.0, np.array(a.cell), a.numbers; kinds, n = np.unique(z, return_counts=True); order = [kinds[i] for i in np.argsort(n)]; g, first, moves = math.gcd(*n.tolist()), np.arange(len(a)), []
    for t in CENTRED:
        if g % (3 if (t % 3).any() else 2): continue
        to = np.empty(len(a), int)
        for e in order:
            i = np.where(z == e)[0]; tree = cKDTree(s[i] % 1.0, boxsize=1.0); q = (s[i] + t / 6) % 1.0; q[q >= 1.0] = 0.0; _, k = tree.query(q); d = q - s[i][k]; d -= np.rint(d)
            if (np.linalg.norm(d @ h, axis=1) > tol).any() or len(set(k.tolist())) < len(i): break
            to[i] = i[k]
        else: moves.append(t); first = np.minimum(first, to)
    if not moves: return a, 1
    while (first != first[first]).any(): first = first[first]
    B = [r for r in (np.vstack([np.eye(3, dtype=int) * 6, *moves])).tolist()]; H = []          # a basis of the lattice these translations span with the cell's own
    for c in range(3):
        while sum(1 for r in B if r[c]) > 1:
            B.sort(key=lambda r: abs(r[c]) or 10 ** 6); p = B[0]; B = [p] + [[x - r[c] // p[c] * y for x, y in zip(r, p)] for r in B[1:]]
        k = next(i for i, r in enumerate(B) if r[c]); H.append(B.pop(k))
    keep = np.unique(first); m = round(6 ** 3 / abs(np.linalg.det(np.array(H, float))))
    if len(keep) * m != len(a): return a, 1
    out = a[keep]; out.info.clear(); out.set_cell(np.array(H) / 6 @ h); short = out.copy()
    try: niggli_reduce(short)
    except RuntimeError: short = out          # no convergence: a skewed cell is as good, only slower
    short.wrap(); return short, m


def amd(cell, frac, k=NEIGHBOURS) -> list:
    """Mean distance from an atom to its first, second, ... k-th neighbour. The same for every choice of cell and origin."""
    n, V = len(frac), abs(np.linalg.det(cell)); r = (3 * (k + 1) * V / (4 * math.pi * n)) ** (1 / 3) * 1.25; pos = (frac - np.floor(frac)) @ cell
    while True:
        P = widom.images(np.asarray(cell, float), frac - np.floor(frac), r)[0]; d = cKDTree(P).query(pos, k + 1, distance_upper_bound=r)[0] if len(P) > k else np.array([np.inf])
        if np.isfinite(d).all(): return [round(float(x), 4) for x in d[:, 1:].mean(0)]
        r *= 1.3


def defects(f) -> dict:
    """Everything check B looks at. Distances are periodic; the first few offenders are named."""
    a, s = f.atoms, f.sym; cov = covalent_radii[a.numbers]; i, j, d = neighbor_list("ijd", a, 1.4); k = i < j; i, j, d = i[k], j[k], d[k]; name = lambda p, q, x: f"{s[p]}{p + 1}-{s[q]}{q + 1} {x:.2f} A"
    hit = d < np.minimum(cov[i], cov[j]); over = [name(p, q, x) for p, q, x in zip(i[hit], j[hit], d[hit])]
    m = np.where(f.metal)[0]
    if len(m) > 1: p, q, x = neighbor_list("ijd", a[m], 2.7); k = (p < q) & (x > 1.4) & (x < np.minimum(cov[m][p], cov[m][q])); over += [name(m[u], m[v], w) for u, v, w in zip(p[k], q[k], x[k])]
    fac = limit("shortest_bond")["factor"]; short = [name(p, q, x) for p, q, x, h in zip(i, j, d, hit) if not h and s[p] in TRIPLE and s[q] in TRIPLE and x < fac * (TRIPLE[s[p]] + TRIPLE[s[q]])]
    hh = Counter(int(x) for x, y, z in [*zip(i, j, d), *zip(j, i, d)] if s[x] == "H" and z < RVDW["H"] and not f.metal[y]); crowd = [f"H{p + 1} has {n} atoms within {RVDW['H']:.2f} A" for p, n in hh.items() if n > 1]
    crowd += [f"{s[p]}{p + 1} has {len(f.nb[p])} neighbours" for p in np.where((s == "C") | (s == "N"))[0] if len(f.nb[p]) > 4 and not any(f.metal[q] for q, _ in f.nb[p])]
    return {k: dict(n=len(v), first=v[:4]) for k, v in (("overlaps", over), ("impossibly_short_bonds", short), ("too_many_neighbours", crowd)) if v}


def process(raw: bytes, name="x") -> dict:
    """Clean one file. Returns the facts, the cleaned CIF and, where carbon lacked hydrogens, the completed copy."""
    a, occ, group, notes = read(raw); flags = []; read_in = len(a); a = merge(disorder(a, occ, group, notes, flags), notes); a.wrap(); f = Graph(a); parts = components(f); stay = unbound(f, parts, notes, flags)
    if len(stay) < f.n: a = f.atoms[stay]; f = Graph(a); parts = components(f)
    fw = [p for p in parts if p["rank"]]; ends = terminal(f); drop = {i for c, _ in ends for i in c}; core = [i for p in fw for i in p["atoms"] if i not in drop]; heavy = f.sym != "H"
    new, bare = hydrogens(f); full = None; g = f
    if new: full = f.atoms + Atoms("H" * len(new), positions=new); g = Graph(full); flags.append("hydrogens_added_on_carbon"); notes.append(dict(action="added", what="hydrogens on carbon", count=len(new), reason="missing in the file; their places follow from the neighbours. Only in the copy used for calculations"))
    if bare: flags.append("hydrogens_missing_on_oxygen_or_nitrogen"); notes.append(dict(action="note", what=", ".join(f"{v} {k}" for k, v in bare.items()), reason="seem to lack hydrogens; several places are possible, so none were added"))
    small, times = primitive(g.atoms)
    if times > 1: notes.append(dict(action="note", what="primitive cell", count=times, reason=f"the file's cell holds {times} copies of a smaller one; the calculations use the smaller cell, the cleaned CIF keeps the file's"))
    site = open_sites(f); nets = sum(p["nets"] or 0 for p in fw if f.metal[p["atoms"]].any())
    sig = lambda ids: identity.signature(Part(f, ids)) if len(ids) else None; z = Counter(str(x) for x in f.sym[f.metal]); node = {m: sum(1 for i in np.where(f.sym == m)[0] for j, _ in f.nb[i] if f.sym[j] == "O" and any(j in o for _, o in f.carboxylates)) / z[m] for m in ("Zr", "Hf") if m in z}
    return dict(cif=db.cif_text(f.atoms, name=name), calc=db.cif_text(small, name=name) if full is not None or times > 1 else None, audit=notes, flags=sorted(set(flags)), atoms_read=read_in, n=f.n, n_calc=len(small), elements=sorted(set(map(str, f.sym))), formula=reduced(f.sym.tolist()), cell_formula=formula(f.sym.tolist()),
                mass=float(g.atoms.get_masses().sum()), volume=float(f.atoms.get_volume()), metals=dict(z), rank=max((p["rank"] for p in fw), default=0), metal_framework=bool(any(f.metal[p["atoms"]].any() for p in fw)), nets=nets or len([p for p in fw if f.metal[p["atoms"]].any()]), defects=defects(g), charge=g.balance(sum(v for k, v in bare.items() if k != "oxygen on one metal")), linkages=f.linkages, open_metals=dict(Counter(str(f.sym[i]) for i in site)),
                coordinated=dict(Counter(n for _, n in ends)), hydrogens_missing=bare, carboxylate_oxygens_per_metal=node, signature=sig(range(f.n)), core=sig(core), amd=amd(f.cell, f.atoms.get_scaled_positions()[heavy]) if heavy.any() else None)
