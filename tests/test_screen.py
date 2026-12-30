"""bin/run.py screen: the 39 behaviours the brief asks to be tested, in its order. Small structures and stand-ins; nothing here runs UMA, CP2K or a long search."""
import csv, functools, gzip, json, re, shutil, tempfile
from collections import Counter
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pytest
from ase import Atoms
from ase.data import atomic_numbers
from scipy.spatial import cKDTree
from ase.geometry import cellpar_to_cell
from hmfscreen import db, dft, guests, ml, prov, rank, raspa, widom
from hmfscreen.framework import Framework, read_p1
from hmfscreen.screen import balance, baseline, clean, discover, ends, eqeq, evidence, feed, gate, grip, heavy, hold, insert, ions, judge, lattice, loose, main, nets, order, outputs, papers, pores, props, protect, report, settings, settle, skeleton, store, warn
from hmfscreen.screen.clean import Graph

MIL, ZIF, UIO, HKUST = "2019[Al][bpq]3[ASR]3", "2015[Zn][sod]3[ASR]1", "2015[Zr][fcu]3[ASR]1", "2020[Cu][tbo]3[ASR]1"
WATER = [("O", (0, 0, 0)), ("H", (0.96, 0, 0)), ("H", (-0.24, 0.93, 0))]
METHANOL = [("C", (0, 0, 0)), ("O", (1.42, 0, 0)), ("H", (1.74, 0.91, 0)), ("H", (-0.36, 1.03, 0)), ("H", (-0.36, -0.51, 0.89)), ("H", (-0.36, -0.51, -0.89))]


def around(t, r=1.0): return r * np.cos(np.radians(t)), r * np.sin(np.radians(t)), 0.0
GUANIDINIUM = [("C", (0, 0, 0)), *(x for t in (90, 210, 330) for x in (("N", around(t, 1.33)), *(("H", tuple(np.add(around(t, 1.33), around(t + d, 1.01)))) for d in (60, -60))))]


@functools.lru_cache
def atoms(i): return read_p1(prov.ROOT / db.cif(i))


def cif(a, extra=None) -> str:
    """A CIF of the atoms; extra: {column: values}."""
    t = db.cif_text(a, name="t")
    if not extra: return t
    head, rows = t[:t.rindex("_atom_site_")], t[t.rindex("_atom_site_"):].splitlines(); return head + "\n".join([rows[0], *(f"_atom_site_{k}" for k in extra), *(" ".join([r, *(str(v[n]) for v in extra.values())]) for n, r in enumerate(rows[1:]))]) + "\n"


@functools.lru_cache
def hole(i) -> tuple:
    """The point of a framework farthest from every atom."""
    a = atoms(i); g = np.stack(np.meshgrid(*[np.arange(12) / 12] * 3, indexing="ij"), -1).reshape(-1, 3); d = g[:, None] - a.get_scaled_positions()[None]; d -= np.rint(d); return tuple(g[np.linalg.norm(d @ np.array(a.cell), axis=2).min(1).argmax()] @ np.array(a.cell))


def plus(i, mol, at=None): a = atoms(i).copy(); a.info.clear(); x = np.array(at if at is not None else hole(i)); return a + Atoms([s for s, _ in mol], positions=[x + np.array(p) for _, p in mol])
@functools.lru_cache
def cleaned(i): return clean.process((prov.ROOT / db.cif(i)).read_bytes())
def proc(a, **k): return clean.process(cif(a, **k).encode())


@pytest.fixture
def folder(tmp_path):
    """Two collections, one nested and one with a table of papers, and folders that must not be searched."""
    r = tmp_path / "given"; (r / "alpha").mkdir(parents=True); (r / "deep/er/beta").mkdir(parents=True); (r / "results").mkdir(); (r / "tmp_x").mkdir(); (r / ".venv/lib").mkdir(parents=True)
    (r / "alpha/README.md").write_text("Some structures"); (r / "alpha/mil.cif").write_text(cif(atoms(MIL))); (r / "alpha/uio.cif.gz").write_bytes(gzip.compress(cif(atoms(UIO)).encode()))
    a = atoms(UIO).copy(); a.positions += (1.0, 2.0, 0.5); a.wrap(); (r / "deep/er/beta/same.cif").write_text(cif(a[::-1])); (r / "deep/er/beta/broken.cif").write_text("data_x\n_cell_length_a 10\n"); (r / "deep/er/beta/zif.cif").write_text(cif(atoms(ZIF)))
    (r / "deep/er/beta/table.csv").write_text("coreid,refcode,DOI,name\nzif,ABCDEF_x,10.1000/zif,ZIF-8\n")
    for d in ("results", "tmp_x", ".venv/lib"): (r / d / "old.cif").write_text(cif(atoms(MIL)))
    return r


@pytest.fixture
def screen(folder, tmp_path): s = main.Screen(folder, tmp_path / "out", 2); s.inventory(); return s


def stand_in(s, work):
    """Ranking values made up per framework, so that ordering and writing can be tested without the slow calculations."""
    def fill(ids):
        for k, i in enumerate(sorted(ids)):
            v = dict(geometry=dict(limiting_A=5.0 + k, largest_cavity_A=9.0 + k, cavity_on_path_A=9.0 + k, along_a_A=5.0 + k, along_b_A=0.0, along_c_A=0.0, density_g_cm3=1.0, surface_m2_g=1000.0, volume_cm3_g=0.4, void_fraction=0.4), room=dict(packed_mg_g=100.0 * (k + 1), spread_mg_g=5.0), acid=dict(HMF=dict(fits=0, attempts=10), levulinic_acid=dict(fits=0, attempts=10)),
                     contacts=dict(strict=dict(faces_mmol_g=1.0 + k, donors_mmol_g=0.0, acceptors_mmol_g=0.5), soft=dict(faces_mmol_g=1.0, donors_mmol_g=0.0, acceptors_mmol_g=0.5), amines={}), water=dict(henry_mol_kg_Pa=1e-6, converged=True, dry=6.0, dry_error=0.1), water_eqeq=dict(not_assessed="stand-in"))
            for st, x in v.items(): s.st.put(st, [(i, "test", x)])
    work.setattr(s, "properties", fill)


# ---- input, cleaning, duplicates (1 to 8)
def test_01_any_folder_of_cifs(tmp_path):
    (tmp_path / "in").mkdir(); (tmp_path / "in/a.cif").write_text(cif(atoms(MIL))); (tmp_path / "in/b.CIF").write_text("x"); (tmp_path / "in/c.cif.gz").write_bytes(gzip.compress(cif(atoms(ZIF)).encode())); (tmp_path / "in/notes.txt").write_text("no")
    f = discover.find(tmp_path / "in"); assert sorted(r["name"] for r in f["files"]) == ["a.cif", "b.CIF", "c.cif.gz"] and [d["provenance"] for d in f["datasets"]] == ["unresolved"]
    assert clean.process((tmp_path / "in/c.cif.gz").read_bytes())["formula"] == cleaned(ZIF)["formula"]


def test_02_several_sources(folder): assert {d["id"]: d["cifs"] for d in discover.find(folder)["datasets"]} == {"alpha": 2, "beta": 3}


def test_03_cleaning_keeps_the_framework_and_says_what_it_did():
    a = plus(MIL, WATER); c = proc(a); assert c["n"] == len(atoms(MIL)) and c["atoms_read"] == len(a) and any(x["action"] == "removed" and "water" in x["what"] and x["count"] == 1 for x in c["audit"]); assert c["signature"] == cleaned(MIL)["signature"]


def test_04_counterions_stay(): c = proc(plus(MIL, [("Cl", (0, 0, 0))])); assert "Cl" in c["elements"] and "counterions" in c["flags"] and any(x["action"] == "kept" and x["what"] == "Cl" for x in c["audit"])


def test_04_ions_written_in_unusual_ways_stay():
    """Each is a neutral molecule by the first cleaning. The second look keeps what must be an ion, and what may be one if the framework needs it."""
    u = around; cube = [(x, y, z) for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)]; look = lambda a: ions.process(cif(a).encode())
    methyl = lambda c, d: [("H", tuple(np.array(c) + 1.09 * v)) for v in tetrahedron(np.array(d, float))]; amine = [("N", (0, 0, 0)), ("H", (-0.4, 0.93, 0)), ("H", (-0.4, -0.5, 0.8)), ("C", (1.47, 0, 0)), *methyl((1.47, 0, 0), (1, 0, 0))]
    nitroxide = [("N", (0, 0, 0)), ("O", (1.28, 0, 0)), *(x for t in (120, 240) for x in (("C", u(t, 1.46)), *methyl(u(t, 1.46), u(t))))]; twice = lambda e, r: [(e, (0, 0, 0)), *(("H", tuple(r / 3 ** 0.5 * np.array(v))) for v in cube)]
    kept = lambda c: any(x["action"] == "kept" for x in c["audit"]); n = len(atoms(MIL)); a = plus(MIL, GUANIDINIUM); assert not kept(clean.process(cif(a).encode())); c = look(a); assert kept(c) and "counterions" in c["flags"] and c["n"] == n + 10 and c["second_look"]
    c = look(plus(MIL, twice("N", 1.02))); assert "disorder_unresolved" in c["flags"] and not c["defects"] and judge.early(c)[-1][:2] == ("B", judge.OPEN)          # ammonium in two orientations: which hydrogens belong together is not known
    for m in (twice("O", 0.96), nitroxide, METHANOL, WATER, amine): c = look(plus(MIL, m)); assert c["n"] == n and not kept(c)          # water in four orientations, a neutral radical, solvents, and an amine that a neutral framework does not need
    a = plus(MIL, amine); a.symbols[[k for k, e in enumerate(a.get_chemical_symbols()) if e == "Al"]] = "Zn"; assert clean.process(cif(a).encode())["charge"]["verdict"] == "unbalanced"; c = look(a); assert kept(c) and c["charge"]["verdict"] == "undetermined" and judge.early(c)[-1][:2] == ("C", judge.PASS)          # zinc gives one charge less than aluminium: the amine is the ammonium ion
    assert not ions.doubtful(cleaned(MIL)) and clean.loose.__module__.endswith("clean")


def test_04_an_anion_stays_although_copper_could_do_without_it():
    """Copper takes one or two charges, so a file can look neutral once its anion is gone."""
    x = lambda d: tetrahedron(np.array(d, float)); sulfonate = [("S", (0, 0, 0)), ("C", (1.76, 0, 0)), *(("O", tuple(1.45 * v)) for v in x((-1, 0, 0))), *(("H", tuple((1.76, 0, 0) + 1.09 * v)) for v in x((1, 0, 0)))]; n = len(atoms(HKUST))
    for m in (sulfonate, [("Br", (2.5 * k, 0, 0)) for k in (-1, 0, 1)]):
        a = cif(plus(HKUST, m)).encode(); assert clean.process(a)["n"] == n; c = ions.process(a); assert c["n"] == n + len(m) and "counterions" in c["flags"] and judge.early(c)[-1][:2] == ("C", judge.PASS)
    sulfoxide = [("S", (0, 0, 0)), ("O", (1.5, 0, 0)), *(y for v in ((-0.35, 1.3, 1.16), (-0.35, 1.3, -1.16)) for y in (("C", v), *(("H", tuple(np.array(v) + 1.09 * w)) for w in x(v))))]
    for m in (sulfoxide, [("I", (1.33 * k, 0, 0)) for k in (-1, 1)]): assert ions.process(cif(plus(HKUST, m)).encode())["n"] == n          # a solvent and elemental iodine go, although their charge was not told from the atoms


def test_04_files_cleaned_before_the_second_look_get_it(tmp_path):
    (tmp_path / "in").mkdir(); raw = cif(plus(MIL, GUANIDINIUM)).encode(); (tmp_path / "in/a.cif").write_bytes(raw); (tmp_path / "in/b.cif").write_text(cif(atoms(MIL))); new = lambda: main.Screen(tmp_path / "in", tmp_path / "out", 1)
    s = new(); s.files = [dict(path=f"{n}.cif", dataset="in", part="", name=f"{n}.cif", ref=n, doi=None, made="unknown", evidence="", label=None, size=1, mtime=1, sha=discover.sha(tmp_path / f"in/{n}.cif")) for n in "ab"]; x, y = (r["sha"] for r in s.files)
    d = clean.process(raw, "cleaned"); s.st.put("clean", [(x, s.key["clean"], {k: v for k, v in d.items() if k not in ("cif", "calc")} | dict(cid="S0"))]); rows = s.files; s.read(rows); assert s.st.keys("clean") == {x: s.key["ions"], y: s.key["clean"]} and "counterions" in s.facts[x]["flags"] and s.facts[x]["cid"] != "S0"
    t = new(); t.clean = lambda paths: pytest.fail("cleaned again") if paths else None; t.read(rows); assert t.facts == s.facts          # nothing is done twice


def tetrahedron(d):
    """The three other directions of a tetrahedral atom whose fourth neighbour lies opposite to d."""
    d = d / np.linalg.norm(d); e = np.cross(d, (0.3, 0.5, 0.8)); e /= np.linalg.norm(e); g = np.cross(d, e); return [d / 3 + 8 ** 0.5 / 3 * (np.cos(t) * e + np.sin(t) * g) for t in np.radians([0, 120, 240])]


def test_05_coordinated_water_stays():
    f = clean.Graph(atoms(HKUST).copy()); m = clean.open_sites(f)[0]; w = np.array([v for _, v in f.nb[m]]); u = -w.sum(0); u = u / np.linalg.norm(u) if np.linalg.norm(u) > 0.3 else np.cross(w[0], w[1]) / np.linalg.norm(np.cross(w[0], w[1])); d = min((u, -u), key=lambda x: (w @ x).max()); e = np.cross(d, w[0]); e /= np.linalg.norm(e); at = f.pos[m] + 2.2 * d
    c = proc(plus(HKUST, [("O", (0, 0, 0)), ("H", 0.6 * d + 0.75 * e), ("H", 0.6 * d - 0.75 * e)], at)); assert c["n"] == len(atoms(HKUST)) + 3 and c["coordinated"] == {"water": 1} and c["core"] == cleaned(HKUST)["core"]


def test_06_solvent_goes(): c = proc(plus(MIL, METHANOL)); assert c["n"] == len(atoms(MIL)) and any(x["action"] == "removed" and "methanol" in x["what"] for x in c["audit"])


def test_07_disorder_and_missing_hydrogens_are_flagged():
    a = atoms(MIL).copy(); h = next(i for i, s in enumerate(a.get_chemical_symbols()) if s == "H" and min(a.get_distances(i, [j for j, t in enumerate(a.get_chemical_symbols()) if t == "C"], mic=True)) < 1.2); b = a.copy(); del b[h]; c = proc(b)
    assert "hydrogens_added_on_carbon" in c["flags"] and c["n"] == len(b) and c["n_calc"] == len(a) and "H" in c["calc"]
    d = plus(MIL, [("O", (0, 0, 0)), ("O", (0.5, 0, 0))]); n = len(d); occ = ["1"] * (n - 2) + ["0.6", "0.4"]
    named = proc(d, extra=dict(occupancy=occ, disorder_group=["."] * (n - 2) + ["1", "2"])); assert "disorder" in named["flags"] and "disorder_unresolved" not in named["flags"] and any("less occupied" in str(x.get("what")) for x in named["audit"])
    unnamed = proc(d, extra=dict(occupancy=occ)); assert "disorder_unresolved" in unnamed["flags"] and judge.verdict(unnamed)["status"] == judge.OPEN


def test_08_duplicates_are_found_and_relatives_are_not(screen):
    screen.read(screen.files); screen.group(screen.files); at = {r["name"]: screen.rep[r["sha"]] for r in screen.files}; assert at["uio.cif.gz"] == at["same.cif"] and len({at["mil.cif"], at["uio.cif.gz"], at["zif.cif"]}) == 3
    a = atoms(MIL).copy(); h = next(i for i, s in enumerate(a.get_chemical_symbols()) if s == "H"); a.symbols[h] = "F"; assert clean.process(cif(a).encode())["signature"] != cleaned(MIL)["signature"]


# ---- checks (9 to 20)
def test_09_unsupported_elements_fail_check_a(): c = dict(cleaned(MIL), elements=["Al", "C", "No"]); v = judge.verdict(c); assert (v["status"], v["check"]) == (judge.FAIL, "A") and "No" in v["reason"]


def test_10_overlapping_atoms_fail_check_b(): a = atoms(MIL).copy(); a += Atoms("C", positions=[a.positions[[*a.symbols].index("C")] + (0.5, 0, 0)]); v = judge.verdict(proc(a)); assert (v["status"], v["check"]) == (judge.FAIL, "B") and "overlaps" in v["reason"]


def test_10_wrong_hydrogens_or_ions_are_a_doubt_about_the_file():
    a = atoms(MIL).copy(); h = a.positions[[*a.symbols].index("H")]; c = proc(a + Atoms("H", positions=[h + (0.6, 0, 0)])); assert "too_many_neighbours" in c["defects"] and judge.verdict(c)["check"] == "B"          # what the file shows cannot be
    ion = lambda r: [("Cl", (0, 0, 0))] + [("O", tuple(r * np.array(v) / 3**0.5)) for v in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]; d = proc(plus(MIL, ion(1.22))); assert "impossibly_short_bonds" in d["defects"]          # a turning perchlorate looks too small
    e = proc(plus(MIL, ion(1.30))); own = skeleton.check(e["cif"]); assert "impossibly_short_bonds" in e["defects"] and own["usual"] and ("B", judge.PASS) in [t[:2] for t in judge.early(dict(e, skeleton=own))]          # 1.30 A is within 10% of the usual 1.42 A
    for x in (c, d):
        own = skeleton.check(x["cif"]); y = dict(x, skeleton=own); s = judge.early(y); assert own["defects"] == {} and ("B", judge.REVIEW) in [t[:2] for t in s] and judge.status(s)[0] == judge.REVIEW and "doubt about the file" in judge.status(s)[2]
        wide = dict(verdict="pass", limiting_A=8.0, largest_cavity_A=9.0, along_a_A=8.0, along_b_A=0.0, along_c_A=0.0, accuracy="full"); v = judge.verdict(y, wide, dict(fits=True, attempts=5)); assert v["status"] == judge.REVIEW and not v["apart"]
        assert judge.verdict(y, wide, dict(fits=True, attempts=5), hold=dict(touch=True, gap_A=0.0))["check"] == "B" and judge.verdict(dict(y, rank=2), wide, dict(fits=True, attempts=5), hold=dict(touch=True, gap_A=3.0))["apart"]
    b = proc(atoms(MIL) + Atoms("C", positions=[atoms(MIL).positions[[*atoms(MIL).symbols].index("C")] + (0.5, 0, 0)])); own = skeleton.check(b["cif"]); assert own["defects"] and judge.verdict(dict(b, skeleton=own))["status"] == judge.FAIL          # two carbons in one place are no such case


def test_11_formula_and_charge():
    c = cleaned(MIL); assert c["charge"]["verdict"] == "balanced" and judge.early(c)[-1][:2] == ("C", judge.PASS)
    q = dict(c, charge=dict(c["charge"], verdict="unbalanced", metal_charge_required=9, reachable=[3, 3])); assert judge.early(q)[-1][:2] == ("C", judge.FAIL) and judge.early(q, "neutral")[-1][:2] == ("C", judge.REVIEW)
    assert judge.early(dict(c, charge=dict(c["charge"], verdict="undetermined")))[-1][:2] == ("C", judge.PASS)          # not knowing the charge is not a failure
    f = clean.Graph(Atoms("SCN", positions=[(0, 0, 0), (1.63, 0, 0), (2.79, 0, 0)], cell=[20] * 3, pbc=True)); assert f.fragment_charge({0, 1, 2}) == -1


@functools.lru_cache
def molecule(smiles, drop=0) -> Atoms:
    """A molecule in an empty box, relaxed with a force field. drop: remove this many hydrogens from nitrogen."""
    from rdkit import Chem; from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles(smiles)); assert AllChem.EmbedMolecule(m, randomSeed=7) == 0; AllChem.UFFOptimizeMolecule(m, 2000); x = m.GetConformer().GetPositions(); a = Atoms([t.GetSymbol() for t in m.GetAtoms()], positions=x - x.mean(0) + 15, cell=[30] * 3, pbc=True)
    gone = [t.GetIdx() for t in m.GetAtoms() if t.GetSymbol() == "H" and t.GetNeighbors()[0].GetSymbol() == "N"][:drop]; del a[gone]; return a


PORPHINE, BODIPY, BIPYRROLE = "C1=CC2=CC3=CC=C(N3)C=C4C=CC(=N4)C=C5C=CC(=CC1=N2)N5", "C1=CC2=CC3=CC=CN3[B-](F)(F)[N+]2=C1", "c1cc([nH]c1)-c1ccc[nH]1"
def told(a) -> tuple: f = balance.Graph(a); c = max(f.fragments, key=len); return balance.RULE(f, c), f.fragment_charge(c)


def test_11_linkers_whose_charge_the_first_rule_miscounts():
    zinc = molecule(PORPHINE, 2); n = zinc.positions[zinc.symbols == "N"].mean(0); assert told(molecule(PORPHINE)) == (-2, 0) and told(zinc + Atoms("Zn", positions=[n])) == (-4, -2)
    bodipy = molecule(BODIPY).copy(); at = bodipy.positions[bodipy.symbols == "N"]; out = bodipy.positions[bodipy.symbols == "B"][0] - at.mean(0); del bodipy[[k for k, x in enumerate(bodipy.symbols) if x in "BF"]]; assert told(bodipy + Atoms("Zn", positions=[at.mean(0) + 1.55 * out / np.linalg.norm(out)])) == (-2, -1)          # a dipyrrin
    assert told(molecule(BIPYRROLE)) == (0, 0)                                          # two pyrroles joined by one bond keep their hydrogens and their charge
    assert told(molecule("[O-][n+]1ccccc1")) == (1, 0) and told(molecule("c1ccn2ncnc2n1")) == (1, 0) and told(molecule("C[n+]1ccccc1"))[1] == 1          # an N-oxide, a triazolopyrimidine, a true pyridinium
    assert told(molecule("N#CC(C#N)=C1C=CC(=C(C#N)C#N)C=C1"))[1] is None and told(molecule("[cH-]1cccc1"))[1] is None and told(molecule("[O-]C(=O)c1ccc(cc1)C([O-])=O")) == (-2, -2)          # TCNQ, cyclopentadienyl, terephthalate


def test_11_metals_need_a_charge_they_have(monkeypatch):
    def rule(metal, need, reach, extra=None):
        a = atoms(HKUST).copy(); a.symbols[a.symbols == "Cu"] = metal; f = balance.Graph(a); monkeypatch.setattr(type(f), "charge_balance", lambda self: dict(verdict="unbalanced", metal_charge_required=need, reachable=list(reach), bare_oxygens=0)); return f.balance()
    n = int(sum(atoms(HKUST).symbols == "Cu")); assert rule("Rh", 2 * n, (3 * n, 3 * n)).get("unusual_state") and rule("Zn", n, (2 * n, 2 * n))["verdict"] == "unbalanced"          # rhodium(II) has compounds, zinc(I) would excuse missing ions
    r = rule("Al", 2 * n, (3 * n, 3 * n)); assert r["verdict"] == "node_hydroxide_unclear" and r["surplus_charge"] == n          # each aluminium has a bare place, where the solvent may have taken a hydroxide along
    assert rule("Al", 2 * n - 1, (3 * n, 3 * n))["verdict"] == "unbalanced" and rule("Zn", n, (2 * n, 2 * n))["verdict"] == "unbalanced"
    c = dict(cleaned(HKUST), charge=r); assert judge.early(c)[-1][:2] == ("C", judge.PASS) and "hydroxide" in warn.warnings(c, {})["charge"]


def test_11_the_new_balance_replaces_the_one_of_the_cleaning(screen):
    s = screen; s.read(s.files); s.group(s.files); s.balances(); i = next(i for i in s.of if i[0] == "S" and "Al" in s.fact(i)["metals"]); assert s.fact(i)["charge"]["verdict"] == "balanced" and s.st.keys("balance")[i] == s.key["balance"]
    assert balance.ask(dict(metals={"Zn": 1}, charge=dict(verdict="undetermined", unusual_state=True))) and not balance.ask(dict(metals={"Zn": 1}, charge=dict(verdict="undetermined"))) and not balance.ask(dict(unreadable="x"))


def test_bare_metals_have_a_free_corner():
    corner = lambda *v, d=1.9: [tuple(d * np.array(x) / np.linalg.norm(x)) for x in v]; o = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, -1), (0, 0, 1)]
    def bare(el, places, sink=0.0, more=()): f = Graph(Atoms(el + "O" * len(places) + "".join(e for e, _ in more), positions=[(0, 0, -sink), *places, *(p for _, p in more)], cell=[15] * 3, pbc=True)); assert len(f.nb[0]) == len(places); return len(balance.places(f)), len(clean.open_sites(f))
    assert bare("Al", corner(*o)) == (0, 0) and bare("Al", corner(*o[:5]))[0] == 1 and bare("Al", corner(*o[:5]), 0.15) == (1, 0)          # whole octahedron; without its tip; with the metal drawn towards the fifth oxygen, which the old rule misses
    assert bare("Zn", corner((1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1), d=1.95))[0] == 0 and bare("Pd", corner(*o[:4], d=2.0))[0] == 0 and bare("Ni", corner(*o[:4]))[0] == 1
    f = Graph(atoms(HKUST)); assert len(balance.places(f)) == len(clean.open_sites(f)) == int(f.metal.sum()) and balance.places(f, {"Al"}) == [] and balance.places(Graph(atoms(UIO))) == []          # paddle wheels are open on the outside only
    a = atoms(HKUST).copy(); g = Graph(a); cu = np.where(g.metal)[0]; add = []
    for m in cu: w = np.array([x for _, x in g.nb[m]]).sum(0); add.append(a.positions[m] - 2.15 * w / np.linalg.norm(w))
    assert balance.places(Graph(a + Atoms("O" * len(add), positions=add))) == []          # with water on every copper the other copper blocks the last place


def test_11_files_without_their_ions(screen):
    c = cleaned(MIL); wide = dict(verdict="pass", limiting_A=8.0, largest_cavity_A=9.0, along_a_A=8.0, along_b_A=0.0, along_c_A=0.0, accuracy="full"); narrow = dict(wide, verdict="fail", limiting_A=2.0, along_a_A=0.0); fits = dict(fits=True, attempts=5)
    v = judge.verdict(c, wide, fits, lost=("ions missing", "its ions were taken out")); assert (v["status"], v["check"], v["missing"]) == (judge.REVIEW, "C", "ions missing") and "taken out" in v["reason"]
    v = judge.verdict(c, wide, fits); assert v["status"] == judge.PASS and not v["missing"] and judge.verdict(c, narrow, lost=("ions missing", "x"))["status"] == judge.FAIL          # too narrow even without them
    q = dict(c, charge=dict(c["charge"], verdict="unbalanced", metal_charge_required=9, reachable=[3, 3])); assert judge.early(q, "charged", ("ions missing", "x"))[-1][:2] == ("C", judge.FAIL)
    s = screen; s.read(s.files); s.group(s.files); i, j, k = [x for x in s.of if x[0] == "S"][:3]; old = dict(s.of), dict(s.facts); row = lambda x, ref, label=None: [dict(old[0][x][0], ref=ref, label=label, name=ref + ".cif")]
    def case(label, ref="ABCDEF", flags=(), charge="balanced", core="g", named=None, more=(), need=8, doi=None, **q):
        s.of.clear(); s.of.update({i: [dict(x, doi=doi) for x in row(i, "ABCDEF_FSR_pacman", label)] + [x for y in more for x in row(i, *y)], j: row(j, ref, named), k: row(k, "GHIJKL")})
        for x, f, g, h in ((i, flags, charge, "g"), (j, ("counterions",), "balanced", core), (k, (), "balanced", "g")):
            s.facts[s.sha_of[x]] = dict(old[1][s.sha_of[x]], flags=list(f), core=h, nets=1, formula="C6CrMnO12", metals={"Cu": 4}, charge=dict(verdict=g, metal_charge_required=need if x == i else 8) | (q if x == i else {}))
        return s.without_ions()
    try:
        assert set(case("charged;x")) == {i} and "ABCDEF.cif holds" in case("charged;x")[i] and "missing" in case("charged;x", "OTHERS")[i]
        assert "same crystal" in case(None)[i] and case("neutral;x") == {} and case(None, "OTHERS") == {} and case(None, core="h") == {} and case(None, flags=("counterions",)) == {}
        assert set(case("charged;x", "OTHERS", core="h", charge="node_protons_missing")) == {i} and case(None, "OTHERS", core="h", charge="node_protons_missing") == {}          # that hydrogens may be missing does not weaken the word of the collection
        assert set(case("charged;x", "OTHERS", charge="node_hydroxide_unclear")) == {i}          # too much positive charge and a collection that says so: an anion is missing, not a proton too many
        assert "no ion was found" in case("framework charged;x", "OTHERS")[i] and case("framework charged;x", "OTHERS", flags=("counterions",)) == {}          # a collection that keeps the ions
        assert "this file holds no ion. Another collection calls it neutral" in case("neutral;x", named="framework charged;x")[i] and case("neutral;x", "OTHERS", named="framework charged;x") == {} and case("neutral;x", core="h", named="framework charged;x") == {}          # what it says of one file holds for the others of that crystal
        assert set(case(None, flags=("counterions",), named="framework charged;x")) == set() and case("framework charged;x", "OTHERS") and case("framework charged;x", "OTHERS", more=[("QRSTUV", "framework uncharged;x")]) == {}          # another crystal shows the same framework without a charge
        assert "another crystal of the same framework, is named as a charged framework" in case("neutral;x", "OTHERS", named="framework charged;x", need=9)[i] and case("neutral;x", "OTHERS", named="framework charged;x", need=9, more=[("QRSTUV", "framework uncharged;x")]) == {}          # it holds for the whole framework where the formula does not show otherwise
        out = case(None, "OTHERS", charge="node_protons_missing", protons_missing_at_least=12, lacks="loose cations", room_for_hydrogens=5); assert "lacks 12 positive charges" in out[i] and "only 5" in out[i]          # more is missing than hydrogens can make up for
        assert "iron(III) complex cations" in case(None, core="h", doi="10.1039/c001067g")[i] and "10.1039/c001067g" in case("neutral;x", core="h", doi="10.1039/c001067g")[i] and case(None, core="h", doi="10.1/y") == {}          # its own paper names the ions
        assert "1 of the 1 crystals" in case(None, "OTHERS", need=9)[i] and "Another collection calls it neutral" in case("neutral;x", "OTHERS", need=9, more=[("OTHERS2", "framework charged;x")])[i]          # most crystals of the framework are charged, and the formula does not show otherwise
        assert case(None, "OTHERS", need=9, more=[("QRSTUV", "neutral;x")]) == {} and case("neutral;x", need=9) == {} and case(None, "OTHERS", core="h", need=9) == {}
        s.of.clear(); s.of.update({i: row(i, "ABCDEF_FSR_pacman", "charged;x"), j: row(j, "ABCDEF", "metal replaced by computer")})          # a computer model of the same crystal lacks the same ions
        for x, m, g in ((i, {"Zn": 4}, "g"), (j, {"Zn": 2, "Cd": 2}, "h")): s.facts[s.sha_of[x]] = dict(old[1][s.sha_of[x]], flags=[], core=g, nets=1, n=99, elements=sorted({"C", "O", *m}), metals=m, volume=900.0, charge=dict(verdict="balanced"))
        out = s.incomplete(); assert set(out) == {i, j} and out[j][0] == "ions missing" and "computer model made from" in out[j][1]
        s.facts[s.sha_of[j]]["n"] = 98; assert set(s.incomplete()) == {i}
    finally: s.of.clear(); s.of.update(old[0]); s.facts.update(old[1])
    assert [evidence.crystal(x) for x in ("d0cc03472j2_4_FSR_pacman", "c8ce01015c2_3_ion_pacman", "ABCDEF01", None)] == ["d0cc03472j2_4", "c8ce01015c2_3", "ABCDEF01", ""]


def test_11_room_for_the_hydrogens_that_a_file_does_not_show(screen):
    """An oxygen forms at most four bonds, so not every missing charge can be a missing hydrogen."""
    def takes(metal, places, d, h=0):
        f = Graph(Atoms(f"O{metal}{len(places)}" + "H" * h, positions=[(0, 0, 0), *(d * np.array(p) / np.linalg.norm(p) for p in places), *[(0, 0, 0.97)] * h], cell=[20] * 3, pbc=True)); return loose.takes(f, 0)
    flat = [(np.cos(t), np.sin(t), -0.1) for t in np.radians((0, 120, 240))]; square = [(1, 1, -0.5), (1, -1, -0.5), (-1, 1, -0.5), (-1, -1, -0.5)]; around_it = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    assert [takes("Zn", around_it, 1.95), takes("Ni", square, 2.1), takes("Zr", flat, 2.2), takes("Zr", [(0, 0, -1)], 2.1), takes("U", [(0, 0, -1)], 1.77), takes("U", [(0, 0, -1)], 2.4), takes("V", [(0, 0, -1)], 1.6)] == [0, 2, 1, 2, 0, 2, 0]
    q = lambda need, verdict="balanced": dict(verdict=verdict, metal_charge_required=need, protons_missing_at_least=need); r = dict(high=12, low=12, room={"oxygen on metals": 2}, spots=1); go = lambda need, v="balanced", n=1: loose.lacks(q(need, v), r, n)
    assert [go(12), go(14), go(15), go(11), go(10), go(2, "protons_missing"), go(3, "protons_missing"), go(3, "protons_missing", 2)] == [None, "hydrogens", "cations", "hydroxide", "anions", "hydrogens", "loose cations", "hydrogens"]
    plain = lambda need, **m: loose.plain(dict(metals=m, charge=q(need))); assert plain(8, Zn=4) and not plain(9, Zn=4) and plain(9, Fe=3) and not plain(8, Fe=3) and plain(4, Cu=4) and not plain(6, Cu=4) and not loose.plain(dict(metals={"Zn": 4}, charge=q(8, "undetermined")))
    want = lambda need, verdict="balanced", **m: loose.wanted(dict(metals=m, charge=q(need, verdict))); assert want(16, Ni=6) and not want(12, Ni=6) and want(3, Cu=1) and not want(8, Fe=3) and not want(2, "undetermined", Zr=1) and want(2, "protons_missing", Zr=1)
    assert want(36, V=18) and not want(54, V=18) and not want(72, V=18) and want(8, Cr=3) and not want(4, Cr=1, Cu=1) and want(3, Cr=1, Cu=1) and not want(2, Ru=1) and want(11, In=4) and want(23, Zr=6)
    def says(p): t = clean.process((prov.ROOT / "dataset" / p).read_bytes()); t = t["calc"] or t["cif"]; return loose.lacks(balance.structure(t), loose.look(t))
    assert [says(p) for p in ("SI/CR/ja9b05580_si_002_ASR_pacman.cif", "CSD_MOF_Collection-2/didqug_P1_H.cif", "SI/NCR/s42256-020-00271-1_5_ASR_pacman.cif", "CSD-modified/cifs/NCR/HAFTOZ_ASR_pacman.cif")] == ["loose cations", "loose cations", "hydrogens", "hydrogens"]
    # PCN-137, whose paper names the cations; a europium cluster with two charges too many; a zirconium node drawn without the hydrogens of its hydroxide; Ni8(OH)4(OH2)2 clusters, whose oxygens sit between four metals and hold hydroxide or water
    s = screen; s.read(s.files); s.group(s.files); i = next(i for i in s.of if i[0] == "S"); old = s.facts[s.sha_of[i]]
    try:
        s.facts[s.sha_of[i]] = dict(old, cells=2, metals={"Zr": 2}, charge=dict(verdict="node_protons_missing", metal_charge_required=20, protons_missing_at_least=12, reachable=[8, 8])); s.st.put("loose", [(i, s.key["loose"], dict(high=4, low=4, room={"oxygen on metals": 5}, spots=0))])
        s.lacking(); assert s.fact(i)["charge"]["lacks"] == "loose cations" and s.fact(i)["charge"]["room_for_hydrogens"] == 10 and i in s.without_ions()
    finally: s.facts[s.sha_of[i]] = old


def chains(a, n=6): return Atoms(f"C{n}", positions=[(0, 0, 1.54 * k) for k in range(n)], cell=[a, a, 1.54 * n], pbc=True)


def test_10_parts_that_do_not_touch_go_to_review():
    r = 2 * 1.77; near, apart, far = (hold.parts(cif(chains(a))) for a in (3.6, 7.0, 13.0)); assert near["touch"] and abs(near["gap_A"] - (3.6 - r)) < 1e-3 and abs(apart["gap_A"] - (7.0 - r)) < 1e-3 and far == dict(parts=1, touch=False, gap_A=None)
    a = chains(7.0) + Atoms("C6", positions=[(3.5, 3.5, 1.54 * k) for k in range(6)]); both = hold.parts(cif(a)); assert both["parts"] == 2 and abs(both["gap_A"] - (3.5 * 2 ** 0.5 - r)) < 1e-3
    f = Graph(chains(7.0)); f.pos = f.pos + np.random.default_rng(0).integers(-2, 3, (6, 3)) @ f.cell; assert abs(hold.gap(f)["gap_A"] - apart["gap_A"]) < 1e-3          # whichever cell the file places the atoms in
    c = dict(cleaned(MIL), rank=1); wide = dict(verdict="pass", limiting_A=8.0, largest_cavity_A=9.0, along_a_A=8.0, along_b_A=0.0, along_c_A=0.0, accuracy="full"); fits = dict(fits=True, attempts=5); go = lambda h, z=wide: judge.verdict(c, z, fits, hold=h)
    v = go(apart); assert (v["status"], v["check"], v["apart"]) == (judge.REVIEW, "B", True) and "chains do not touch" in v["reason"] and "3.5 A wider" in v["reason"] and "more than 9 A" in go(far)["reason"]
    v = go(near); assert (v["status"], v["apart"]) == (judge.PASS, False) and go(dict(not_assessed="stopped"))["status"] == judge.OPEN and go(apart, dict(wide, verdict="fail", limiting_A=2.0, along_a_A=0.0))["status"] == judge.FAIL


def test_10_files_that_hold_part_of_their_crystal(screen, monkeypatch, tmp_path):
    s = screen; s.read(s.files); s.group(s.files); i, j = [x for x in s.of if x[0] == "S"][:2]; old = dict(s.of), dict(s.facts); cod = {}; monkeypatch.setattr(evidence, "compared", lambda: cod)
    def case(mine, other, ref="ABCDEF", data="beta", **k):
        s.of.clear(); s.of.update({x: [dict(old[0][x][0], ref=q, dataset=d, part=None, name=q + ".cif", label=None)] for x, q, d in ((i, "ABCDEF_FSR_pacman", "alpha"), (j, ref, data))})
        for x, n, more in ((i, mine, {}), (j, other, k)): s.facts[s.sha_of[x]] = dict(old[1][s.sha_of[x]], flags=[], metals={"Zn": n}, volume=1000.0) | more
        return s.incomplete()
    try:
        kind, why = case(4, 12)[i]; assert kind == "part missing" and "holds 4 metal atoms" in why and "ABCDEF.cif, another file of the same crystal, holds 12" in why and j not in s.incomplete() and s.second(i) is None
        assert case(12, 12) == {} and s.second(i) == "beta/ABCDEF.cif" and case(4, 12, "GHIJKL") == {} and s.second(i) is None
        assert case(4, 12, defects=dict(overlaps=dict(n=1, first=["Zn1 Zn2"]))) == {}                                     # a file with atoms on top of each other proves nothing
        cod["ABCDEF"] = dict(entry="1234567", doi="10.1/x", metals_in_file=4, metals_in_entry=12, share=1 / 3); assert "1234567, 10.1/x" in case(4, 12, "GHIJKL")[i][1] and s.second(i) is None
        cod["ABCDEF"]["share"] = 1.0; assert case(12, 12, "GHIJKL") == {} and s.second(i) == "Crystallography Open Database 1234567"
        monkeypatch.setitem(settings.cfg(), "same_makers", [["alpha", "beta"]]); cod.clear(); case(12, 12); assert s.second(i) is None          # two collections of one group do not confirm each other
    finally: s.of.clear(); s.of.update(old[0]); s.facts.update(old[1])
    monkeypatch.undo(); f = tmp_path / "c.json"; f.write_text('{"crystals": {"ABCDEF": {"share": 0.5}}}'); evidence.compared.cache_clear(); monkeypatch.setattr(evidence, "COD", f); assert evidence.compared() == {"ABCDEF": {"share": 0.5}}
    evidence.compared.cache_clear(); monkeypatch.setattr(evidence, "COD", tmp_path / "none.json"); assert evidence.compared() == {}; evidence.compared.cache_clear()
    w = warn.warnings(cleaned(MIL), {}, second=None); assert "no second source" in w["one_source"] and "one_source" not in warn.warnings(cleaned(MIL), {}, second="beta/x.cif")


def test_12_opening_against_hmfs_width(): w = pores.width(); assert abs(w - 4.137) < 0.01 and pores.settle(w, 0, 0) == "pass" and pores.settle(w - 0.01, 0, 0) == "review" and pores.settle(w - 0.1, 0, 0.2) is None


def test_13_one_angstrom_margin_goes_to_review():
    w = pores.width(); assert pores.settle(w - 0.999, 0, 0) == "review" and pores.settle(w - 1.001, 0, 0) == "fail" and settings.limit("pore_review_margin")["kind"] == "judgement_call"
    z = dict(limiting_A=w - 0.5, largest_cavity_A=9.0, along_a_A=0, along_b_A=0, along_c_A=0, accuracy="full", verdict="review"); s = judge.pore(z, dict(fits=True, attempts=5), None); assert [x[:2] for x in s] == [("D", judge.REVIEW), ("E", judge.REVIEW), ("F", judge.PASS)] and "judgement call" in s[0][2]


def test_14_channels():
    z = dict(limiting_A=5.0, largest_cavity_A=8.0, along_a_A=5.0, along_b_A=1.0, along_c_A=4.5); assert pores.directions(z) == ["a", "c"] and pores.network(z) == "continuous channel"
    assert pores.network(dict(z, limiting_A=2.0)).startswith("cavity behind") and pores.network(dict(z, limiting_A=0.0)) == "closed cavity" and pores.network(dict(z, limiting_A=2.0, largest_cavity_A=3.0)).startswith("no cavity")


def test_15_placement_search():
    f = pores.load(cleaned(MIL)["cif"]); r = pores.place(f, 0.4, most=100_000); assert r["fits"] and r["attempts"] <= 5 * 100_000 and len(r["xyz"]) == 15 and r == pores.place(f, 0.4, most=100_000)
    x = np.array(r["xyz"]); d = x[:, None] - f.atoms.positions[None]; d -= np.rint(d @ np.linalg.inv(f.cell)) @ f.cell; from hmfscreen.framework import RVDW; rad = np.array([RVDW[s] for s in f.sym]); assert (np.linalg.norm(d, axis=2) + 0.4 + 1e-2 > rad[None] + 1.1).all()
    tight = clean.Graph(Atoms("Al", positions=[(0, 0, 0)], cell=[3.5] * 3, pbc=True)); n = pores.place(tight, 0.4, most=20_000); assert not n["fits"] and n["stopped"] == "search budget used up" and n["attempts_per_conformer"] == [20_000] * len(n["attempts_per_conformer"])


FLEX = dict(name="X", doi="10.1000/flex", evidence="it opens")
def test_16_published_flexibility_overrides_the_rigid_crystal():
    z = dict(limiting_A=2.0, largest_cavity_A=9.0, along_a_A=0, along_b_A=0, along_c_A=0, accuracy="full", verdict="fail"); s = judge.pore(z, dict(fits=False, attempts=10), FLEX); assert [x[:2] for x in s] == [(k, judge.PASS) for k in "DEF"] and all("flexibility_override" in x[2] and "10.1000/flex" in x[2] and "not decisive" in x[2] for x in s)
    assert judge.pore(z, None, None) == [("D", judge.FAIL, s[0][2].split("flexibility_override: ")[1].split(" in the rigid")[0])]


def test_opening_for_smaller_guests_only_means_review():
    z = dict(limiting_A=2.0, largest_cavity_A=9.0, along_a_A=0, along_b_A=0, along_c_A=0, accuracy="full", verdict="fail"); miss, hit = dict(fits=False, attempts=10), dict(fits=True, attempts=10); s = judge.pore(z, miss, None, FLEX)
    assert [x[:2] for x in s] == [(k, judge.REVIEW) for k in "DEF"] and all(judge.ONLY_SMALLER in x[2] and "10.1000/flex" in x[2] and "override" not in x[2] for x in s) and judge.pore(z, hit, None, FLEX)[-1][1] == judge.PASS and all(x[1] == judge.PASS for x in judge.pore(z, miss, FLEX, FLEX))
    wide = z | dict(limiting_A=6.0, along_a_A=6.0, verdict="pass"); assert [x[1] for x in judge.pore(wide, miss, None, FLEX)] == [judge.PASS, judge.PASS, judge.REVIEW] and [x[1] for x in judge.pore(wide, miss, None)] == [judge.PASS, judge.PASS, judge.FAIL]
    unknown = {k: dict(call="unknown", note="", evidence="none", doi=None) for k in "AB"}; v = judge.verdict(cleaned(MIL), z, miss, unknown, None, None, FLEX); assert v["status"] == judge.REVIEW and v["opens_for_smaller_guests"] and not v["flexibility_override"]; w = judge.verdict(cleaned(MIL), wide | dict(limiting_A=9.0), hit, unknown, None, None, FLEX); assert w["status"] == judge.PASS and not w["opens_for_smaller_guests"]
    M = evidence.openers(); sure = {f["doi"].lower() for f in evidence.flexible(named()).values()}; assert len(M) == len(evidence.cfg()["flexible_for_smaller_guests"]) and not set(M) & sure and all(m["doi"].startswith("10.") and len(m["evidence"]) > 30 for m in M.values())


def test_a_statement_about_opening_applies_to_the_frameworks_it_names(monkeypatch):
    a = dict(doi="10.1/a", evidence="It opens."); monkeypatch.setitem(evidence.openers(), "10.1/a", a | dict(metals=["W"])); monkeypatch.setitem(evidence.openers(), "10.1/b", a | dict(files=["ABCDEF"])); w, cr = dict(metals={"W": 1}), dict(metals={"Cr": 1}); r = lambda d, n: dict(doi=d, name=n)
    assert evidence.opens(r("10.1/A", "x.cif"), w) and not evidence.opens(r("10.1/a", "x.cif"), cr) and evidence.opens(r("10.1/b", "abcdef_P1.cif"), cr) and not evidence.opens(r("10.1/b", "GHIJKL.cif"), w) and not evidence.opens(r(None, "ABCDEF.cif"), w)
    out = evidence.opening_frameworks([(1, r("10.1/a", "x.cif"), w), (2, r("10.1/a", "y.cif"), cr), (3, r("10.1/b", "ABCDEF.cif"), {})], {1: "one", 2: "two", 3: None}.get); assert list(out) == ["one"]


@functools.lru_cache
def named():
    """The reference frameworks, read once for all tests."""
    return evidence.references(store.Store(Path(tempfile.mkdtemp()) / "s.sqlite"))
def test_17_stability_evidence_and_unknown():
    refs = named(); names = evidence.names(refs); c = cleaned(ZIF); n = nets.framework(c["calc"] or c["cif"]); k = (n["core"], n["nets"], n["net"]); z = evidence.stable(c, "A", names[k], None); assert "ZIF-8" in names[k] and evidence.loose(c) == refs["ZIF-8"]["loose"] and z["call"] == "degrades" and z["doi"].startswith("10.") and z["evidence"] == "this_framework"
    u = evidence.stable(dict(cleaned(MIL), linkages={}, metals={"Mn": 1}, charge={}), "A", [], None); assert u["call"] == "unknown" and judge.stability(u) == ("G", judge.PASS, "stability = unknown")


@functools.lru_cache
def litmof(n):
    """Cleaning record, structure identity and nitrogen rings of one of the supplied crystals."""
    d = clean.process((prov.ROOT / (f"dataset/litmof_db_ccdc/FSR/neutral/{n}.cif" if n.isupper() else f"dataset/CSD_MOF_Collection-2/{n}.cif")).read_bytes()); t = d["calc"] or d["cif"]; r = nets.framework(t); return dict(d, rings=main.stability.azoles(pores.load(t))), (r["core"], r["nets"], r["net"])


def test_the_acid_rule_for_azolates_reads_the_rings():
    """Ni3(BTP)2 survives in acid by its own paper, zinc and cobalt with the same linker fall under the rule for azolates, and a framework held by neutral imidazole rings does not."""
    names = evidence.names(named()); say = lambda n, a: evidence.stable(litmof(n)[0], a, names.get(litmof(n)[1], []), None)
    x = say("UTEWOG", "A"); assert x["call"] == "supported" and x["doi"] == "10.1039/c1sc00136a" and x["evidence"] == "this_framework" and x["metal_linker_class"] == "nickel_pyrazolate"
    x = say("UTEXIB", "A"); assert x["call"] == "degrades" and x["metal_linker_class"] == "low_valent_azolate" and x["evidence"] == "metal_linker_class"
    c = cleaned("2022[Co][sql]2[ASR]1"); assert evidence.rings_matter(c) and evidence.metal_class(c) == "low_valent_azolate"; c = dict(c, rings=main.stability.azoles(pores.load(c["calc"] or c["cif"]))); x = evidence.stable(c, "A", [], None)
    assert x["metal_linker_class"] == "pyridyl_or_neutral_donor" and x["call"] == "unknown" and judge.stability(x)[1] == judge.PASS and not evidence.rings_matter(cleaned(MIL)) and evidence.stable(dict(c, rings={}), "A", [], None)["call"] == "unknown"          # rings that could not be read reject nothing
    assert [say(n, "B")["call"] for n in ("POSWUS", "POSXAZ", "POSWOM", "bolzin_P1")] == ["supported", "supported", "degrades", "supported"] and say("UTEWUM", "B")["call"] == "contested"


def test_statements_of_papers_apply_to_the_right_metals_and_disagreement_is_contested(monkeypatch):
    s, known, _ = evidence.tables(); L = [*s["papers"], *s["screen_papers"]]; assert len(known) == len(L) > 250 and all(p["scope"] in ("same", "series") and p["note"] and {p["A"], p["B"]} <= {"supported", "contested", "degrades", None} for p in L)
    from hmfscreen import stability; assert not stability.check_ranges(L, stability.scenario_pH()) and not {p["doi"].lower() for p in s["screen_papers"]} & set(stability.db.table().DOI.astype(str).str.lower()) - {p["doi"].lower() for p in L if p.get("metals")}          # the original stage gets every statement it can use
    p = dict(doi="10.1/a", scope="same", pH="water", A=None, B="supported", note="Stays whole.", metals=["Cd"]); q = p | dict(doi="10.1/b", B="degrades", note="Dissolves."); r = p | dict(doi="10.1/c", B="contested", note="Unclear."); monkeypatch.setitem(known, "10.1/a", p); monkeypatch.setitem(known, "10.1/b", q); cd, ni = dict(metals={"Cd": 1}), dict(metals={"Ni": 1})
    assert evidence.said("10.1/A", cd) == p and evidence.said("10.1/A", ni) == {} and evidence.own("10.1/a", cd) and not evidence.own("10.1/a", ni) and not evidence.own(None, cd) and evidence.by_paper([(1, "10.1/b", cd), (2, "10.1/a", cd), (3, "10.1/a", ni)], lambda i: "x") == {"x": [p, q]}
    two = evidence.agreed([p, q], "B"); assert two["B"] == "contested" and two["doi"] == "10.1/b" and "Dissolves. Against that: Stays whole. (10.1/a)" == two["note"] and evidence.agreed([p, r], "B") == evidence.agreed([r, p], "B") == p and evidence.agreed([q], "B") == q and evidence.agreed([p, q], "A") is None and evidence.agreed([], "B") is None
    c = cleaned(MIL) | dict(metals={"Cd": 1}, linkages={}, charge={}); assert evidence.stable(c, "B", [], [p, q])["call"] == "contested" and evidence.stable(c, "B", [], None, "10.1/b")["call"] == "degrades" and evidence.stable(c | dict(metals={"Ni": 1}), "B", [], None, "10.1/b")["call"] == "unknown"


def passed(call_a, call_b): z = dict(limiting_A=9.0, largest_cavity_A=9.0, along_a_A=9.0, along_b_A=0, along_c_A=0, accuracy="full", verdict="pass"); one = lambda c: dict(call=c, note="n.", evidence="this_framework", doi="10.1000/x"); return judge.verdict(cleaned(MIL), z, dict(fits=True, attempts=3), {"A": one(call_a), "B": one(call_b)})
def test_18_the_two_ph_cases_are_judged_apart():
    v = passed("degrades", "supported"); assert v["cases"]["A"]["status"] == judge.FAIL and v["cases"]["B"]["status"] == judge.PASS and v["status"] == judge.PASS and "pH 2.2: FAIL" in v["differs"] and passed("supported", "supported")["differs"] is None


def test_19_nothing_is_checked_after_the_first_failure():
    v = judge.verdict(dict(cleaned(MIL), defects=dict(overlaps=dict(n=1, first=["a"]))), dict(verdict="fail"), None, None); assert [x[0] for x in v["cases"]["A"]["steps"]] == ["A", "B"]
    z = dict(limiting_A=1.0, largest_cavity_A=2.0, along_a_A=0, along_b_A=0, along_c_A=0, accuracy="quick", verdict="fail"); assert [x[0] for x in judge.verdict(cleaned(MIL), z)["cases"]["A"]["steps"]] == ["A", "B", "C", "D"]


def test_20_statuses():
    P, F, R, O = judge.PASS, judge.FAIL, judge.REVIEW, judge.OPEN; assert judge.status([("A", P, None), ("D", R, "r"), ("F", F, "f")]) == (F, "F", "f") and judge.status([("D", R, "r"), ("F", O, "o")]) == (O, "F", "o") and judge.status([("D", R, "r")]) == (R, "D", "r") and judge.status([("A", P, None)]) == (P, None, None)
    assert judge.verdict(dict(not_assessed="crash"))["status"] == O and judge.verdict(dict(unreadable="no cell"))["status"] == F and judge.verdict(cleaned(MIL), dict(not_assessed="Zeo++ crashed"))["status"] == O


# ---- order and missing values (21, 22)
def some(n, seed=0): g = np.random.default_rng(seed); return [dict(id=f"S{i:03d}", core=i, names=[], others=[], measured=None, room=0.1 + abs(float(a)), pi=float(b), hbond=float(c), dry=float(d), dry_eqeq=float(d + e)) for i, (a, b, c, d, e) in enumerate(g.normal(size=(n, 5)))]
def test_21_ranking():
    X = np.random.default_rng(3).integers(0, 5, (150, 4)); assert (order.tiers(X, 16) == rank.tiers(X)).all()
    R = some(30); R[7]["measured"] = dict(low_mg_g=100.0, high_mg_g=120.0, not_ranked_because=None); R[9]["measured"] = dict(low_mg_g=None, high_mg_g=None, not_ranked_because="a mixture"); o = order.put(R); assert o[0]["id"] == "S007" and [r["rank"] for r in o] == list(range(1, 31)) and [r["tier"] for r in o[1:]] == sorted(r["tier"] for r in o[1:])
    s = [r["equal_weight_score"] for r in o]; assert all(0 <= x <= 1 for x in s) and [r["equal_weight_rank"] for r in o] == [1 + sum(y > x for y in s) for x in s]; order.weights(o, trials=400); again = {r["id"]: r["weights"] for r in o}; order.weights(o, trials=400); assert again == {r["id"]: r["weights"] for r in o} and sum(r["weights"]["times_in_top_10"] for r in o) >= 4000          # ties share a place, so ten or more are among the first ten
    order.other_charges(o); assert all(r["other_charges"]["moves_by"] == r["other_charges"]["rank_eqeq"] - r["other_charges"]["rank_pacman"] for r in o)


def test_22_missing_values_stay_missing():
    R = some(12); R[3]["dry"] = R[3]["dry_eqeq"] = None; o = {r["id"]: r for r in order.put(R)}; assert o["S003"]["equal_weight_score"] is None and o["S003"]["equal_weight_rank"] is None and o["S003"]["tier"] >= 1 and o["S003"]["rank"]; order.weights(list(o.values()), trials=50); order.other_charges(list(o.values())); assert o["S003"]["weights"] is None and o["S003"]["other_charges"] is None
    assert outputs.cell(None) == "" and np.isnan(order.share([1.0, None, 3.0])[1])


# ---- records (23 to 28)
def test_23_a_changed_setting_or_code_recomputes(tmp_path):
    st = store.Store(tmp_path / "s.sqlite"); jobs = [("a", 1), ("b", 2)]; assert store.compute(st, "t", jobs, double, "k1", 2, 20) == 2 and store.compute(st, "t", jobs, double, "k1", 2, 20) == 0 and store.compute(st, "t", jobs, double, "k2", 2, 20) == 2
    assert settings.key(1, "a") != settings.key(1, "b") and settings.key(clean) != settings.key(judge) and settings.key(double) == settings.key(double)


def double(x):
    if x == 13: raise ValueError("unlucky")
    return dict(y=2 * x)


def test_24_a_stopped_run_goes_on(tmp_path):
    st = store.Store(tmp_path / "s.sqlite"); store.compute(st, "t", [("a", 1), ("c", 13)], double, "k", 2, 20); assert store.compute(st, "t", [("a", 1), ("b", 2), ("c", 13)], double, "k", 2, 20) == 1
    r = dict(st.all("t")); assert r["b"]["y"] == 4 and "unlucky" in r["c"]["not_assessed"]; assert store.guarded(__import__("time").sleep, 0.2, 5)["not_assessed"].startswith("stopped after")


def test_25_the_lock_refuses():
    """In the pilot's gate the run itself holds the lock, and the first attempt must already be refused."""
    try:
        with prov.exclusive("test"):
            with pytest.raises(SystemExit, match="refused"):
                with prov.exclusive("second"): pass
    except SystemExit as e: assert str(e).startswith("refused: ") and str(e).endswith(" is running")


class Heavy(SimpleNamespace):
    """A ranking of n frameworks and a stand-in for the calculations."""
    def __init__(self, tmp, n, fail=()):
        R = order.put(some(n)); v = passed("supported", "supported"); super().__init__(st=store.Store(tmp / "h.sqlite"), out=tmp, ranking=R, key=dict(pacman="k"), verdicts={r["id"]: v for r in R}, log=[], busy=False, fail=fail)
    def work(self, s, i, task, g):
        assert not self.busy; self.busy = True; self.log.append((i, task, g)); self.busy = False; return dict(not_assessed="SCF did not converge", kind="failed") if (i, task) in self.fail else dict(energy_kJ_mol=-50.0, seconds=0.0)
    def go(self, hours, **k): return heavy.run(self, hours, self.out, work=self.work, **k)


def test_26_one_heavy_job_at_a_time(tmp_path): s = Heavy(tmp_path, 3); s.go(1); assert len(s.log) == 3 * len(heavy.tasks()) == len(set(s.log))


@pytest.mark.parametrize("i", [MIL, ZIF, UIO, HKUST])
def test_27_core_baseline(i):
    """Verdicts of the original screen, with the one change the new brief makes for these four: up to 1 A too narrow is no longer rejected outright."""
    c = cleaned(i); e = baseline.entries()[i]; text = c["calc"] or c["cif"]; z = pores.opening(text); assert abs(pores.diameters(text, "full")["limiting_A"] - float(e["pld_table_A"])) < 0.05
    f = pores.fit(text) if z["verdict"] != "fail" else None; new = judge.verdict(c, z, f, {k: dict(call="degrades" if e[n]["failed"] == "s3_stability" else "unknown", note="", evidence="none", doi=None) for k, n in settings.CASES.items()}, FLEX if i in (ZIF, UIO) else None)
    for k, n in settings.CASES.items(): assert baseline.why(e[n], new["cases"][k], c, z, f, float(e["pld_table_A"]))[0] == "same"


def test_28_protected_work_is_unchanged(): assert protect.changed() == []


# ---- collections (29 to 35)
def test_29_nested_folders(folder): f = discover.find(folder); assert {r["path"] for r in f["files"]} == {"alpha/mil.cif", "alpha/uio.cif.gz", "deep/er/beta/same.cif", "deep/er/beta/broken.cif", "deep/er/beta/zif.cif"}


def test_a_collection_can_say_in_the_file_name_that_a_framework_is_charged(tmp_path):
    (tmp_path / "00_README.txt").write_text("Non-disordered MOF subset of the Cambridge Structural Database v601")
    for n in ("abcdef_P1_charged.cif", "abcdeg_P1.cif"): (tmp_path / n).write_text(cif(atoms(MIL)))
    assert {r["name"]: r["label"].split(";")[0] for r in discover.find(tmp_path)["files"]} == {"abcdef_P1_charged.cif": "framework charged", "abcdeg_P1.cif": "framework uncharged"}


def test_30_registry_and_manifest(screen, folder):
    m = list(csv.DictReader(open(screen.out / "dataset_manifest.csv"))); g = json.loads((screen.out / "dataset_registry.json").read_text()); assert len(m) == 5 and all(len(r["sha256"]) == 64 and int(r["bytes"]) > 0 and r["stable_id"] for r in m) and {d["id"] for d in g["datasets"]} == {"alpha", "beta"} and g["log"]["left_out"]
    (folder / "alpha/mil.cif").write_text("changed"); (folder / "alpha/new.cif").write_text("x"); (folder / "deep/er/beta/zif.cif").unlink(); d = discover.changes(screen.st.files(), discover.find(folder)["files"]); assert d == dict(added=["alpha/new.cif"], removed=["deep/er/beta/zif.cif"], changed=["alpha/mil.cif"])


def test_31_provenance_of_every_file(screen):
    r = {x["name"]: x for x in screen.files}; assert (r["zif.cif"]["dataset"], r["zif.cif"]["doi"], r["zif.cif"]["made"]) == ("beta", "10.1000/zif", "made") and "10.1000/zif" in r["zif.cif"]["evidence"]
    assert r["mil.cif"]["made"] == "unknown" and r["mil.cif"]["doi"] is None                    # being in a folder of structures proves nothing


def test_32_duplicates_keep_every_source(screen): screen.read(screen.files); screen.group(screen.files); i = next(i for i, R in screen.of.items() if len(R) == 2); assert {r["path"] for r in screen.of[i]} == {"alpha/uio.cif.gz", "deep/er/beta/same.cif"} and sum(map(len, screen.of.values())) == 5


def test_33_outputs_and_temporary_folders_are_not_input(folder): f = discover.find(folder); assert not any("old.cif" in r["path"] for r in f["files"]) and f["log"]["left_out"] == {"results": 1, "tmp_x": 1, ".venv": 1}


@pytest.mark.parametrize("ok, flags, done", [(True, [], ["pilot", "full", "heavy", "final", "write"]), (True, ["--full"], ["pilot", "full", "heavy", "final", "write"]), (True, ["--pilot-only"], ["pilot"]), (False, [], ["pilot"])])
def test_34_the_full_run_follows_the_pilot(folder, tmp_path, monkeypatch, ok, flags, done):
    import contextlib
    log = []; monkeypatch.setattr(prov, "exclusive", lambda job: contextlib.nullcontext()); monkeypatch.setattr(gate, "pilot", lambda s: log.append("pilot") or ok); monkeypatch.setattr(main.Screen, "run", lambda s, rows, where: log.append(where) or len(rows) == 5); monkeypatch.setattr(heavy, "run", lambda *a, **k: log.append("heavy")); monkeypatch.setattr(gate, "final", lambda s: log.append("final")); monkeypatch.setattr(outputs, "write", lambda *a: log.append("write")); monkeypatch.setattr(report, "closing", lambda *a: "the end")
    go = lambda: main.main([str(folder), "--out", str(tmp_path / "o"), *flags])
    if ok: go()
    else:
        with pytest.raises(SystemExit, match="quality gate"): go()
    assert log == done and (tmp_path / "o/closing.md").exists() == ("write" in done)


def test_35_counts_and_rankings_per_collection_and_overall(screen, monkeypatch):
    stand_in(screen, monkeypatch); c = screen.run(screen.files, "full"); assert gate.reconcile(screen, screen.files) == [] and c["files"] == 5 and c["structures"] == 4 and sum(c["status"]["overall"].values()) == 4 and c["status"]["overall"][judge.FAIL] == 1
    read = lambda p: list(csv.DictReader(open(screen.out / p))); R = read("ranking.csv"); assert [r["rank"] for r in R] == [str(k) for k in range(1, len(R) + 1)] and len(R) == c["status"]["overall"][judge.PASS] and "unreadable" not in R[0]["notes_and_missing_values"]
    d = {r["dataset"]: r for r in read("dataset_summary.csv")}; assert (d["alpha"]["unique_structures"], d["beta"]["unique_structures"], d["beta"]["cifs_unreadable"], d["beta"]["also_in_another_dataset"]) == ("2", "3", "1", "1")
    a, b = read("datasets/alpha/ranking.csv"), read("datasets/beta/ranking.csv"); assert {r["mof_id"] for r in a} | {r["mof_id"] for r in b} == {r["mof_id"] for r in R} and (screen.out / "datasets/beta/summary.md").exists() and "recommended experimental testing order" in (screen.out / "REPORT.md").read_text()
    s = read("structures.csv"); assert sum(r["all_source_files"].count(": ") for r in s) == 5 and read("failed.csv")[0]["original_filename"] == "broken.cif"
    t = report.closing(screen, c); assert [l[3:5] for l in t.splitlines() if l.startswith("## ")] == [f"{k}." for k in range(1, 10)] and "5 CIFs, 5 distinct contents, 4 distinct structures" in t and "None was run." in t and all(r["original_filename"] in t for r in R)          # the nine items shown at the end of a run


# ---- heavy queue (36 to 39)
def test_36_rank_one_first(tmp_path): s = Heavy(tmp_path, 4); s.go(1); first = list(dict.fromkeys(i for i, _, _ in s.log)); assert first == [r["id"] for r in s.ranking] and [x[1:] for x in s.log[:6]] == heavy.tasks()


def test_37_no_cap_at_ten(tmp_path): s = Heavy(tmp_path, 23); s.go(1); assert len({i for i, _, _ in s.log}) == 23 and heavy.progress(s)["highest_rank_complete"] == 23 and heavy.progress(s)["next"] is None


def test_38_a_failed_job_changes_nothing_else(tmp_path):
    ids = [r["id"] for r in order.put(some(5))]; s = Heavy(tmp_path, 5, fail={(ids[1], "dft")}); before = json.dumps(s.ranking, default=str); s.go(1); assert json.dumps(s.ranking, default=str) == before and len(s.log) == 30
    q = list(csv.DictReader(open(tmp_path / "heavy_computation_queue.csv"))); bad = [r for r in q if r["status"] == "failed"]; assert {r["mof_id"] for r in bad} == {ids[1]} and all(r["reason"] == "SCF did not converge" for r in bad) and [r["rank"] for r in q] == sorted((r["rank"] for r in q), key=int)


def test_38_the_queue_says_what_is_too_large_for_this_computer(tmp_path):
    s = Heavy(tmp_path, 12); ids = [r["id"] for r in s.ranking]; s.fact = lambda i: dict(metals={"Cu": 1} if i == ids[2] else {"Zn": 1}); s.st.put("heavy_size", [(i, "k", dict(atoms=n, grid_points=v)) for i, n, v in zip(ids, (1200, 400, 100, 100, 150), (6e7, 1.5e7, 6e6, 6e6, 3.2e7))])
    s.go(0); q = {(r["mof_id"], r["task"], r["molecule"]): r for r in csv.DictReader(open(tmp_path / "heavy_computation_queue.csv"))}; at = lambda k, t: (r := q[ids[k], t, "HMF"])["status"] + ": " + " ".join(r["reason"].split()[:2])
    assert [at(k, "UMA binding estimate") for k in range(4)] == ["not applicable: 1,200 atoms", *["queued: "] * 3] and [at(k, "DFT check") for k in range(5)] == ["not applicable: 1,200 atoms", "not applicable: 403 atoms", "not applicable: Cu: a", "queued: ", "not applicable: about 21"]
    assert "more than 1,000 atoms): 1 of the first 10, 1 of all 12 ranked frameworks" in (tmp_path / "heavy_computation.md").read_text() and heavy.size(cif(atoms(ZIF)))["atoms"] == len(atoms(ZIF)) and heavy.size(cif(atoms(MIL)))["atoms"] > len(atoms(MIL))
    cube = lambda e: heavy.grid_points(np.eye(3) * e); measured = {(3, cube(8.0)): 0.99, (3, cube(11.0)): 2.34, (3, cube(14.0)): 4.69, (81, cube(11.0)): 2.68, (255, cube(16.938)): 11.04, (177, 300 ** 3): 18.5}
    assert all(abs(heavy.memory(*k) / g - 1) < 0.05 for k, g in measured.items()) and heavy.too_big(268, cube(16.938)) is None and "19 GiB" in heavy.too_big(177, 300 ** 3) and "321 atoms" in heavy.too_big(321, 1000)
    slanted = cellpar_to_cell([21.973343] * 3 + [60] * 3); printed = {300 ** 3: slanted, 200 ** 3: cellpar_to_cell([14.7165] * 3 + [109.4712] * 3), 216 * 324 * 192: np.diag([15.437, 24.06, 14.2606]), 240 ** 3: np.eye(3) * 16.938, 192 * 180 * 192: cellpar_to_cell([13.6838, 12.0877, 13.413, 90, 116.8, 90])}
    assert all(heavy.grid_points(c) == n for n, c in printed.items()) and f"CUTOFF {heavy.CUTOFF_RY}\n" in dft.cp2k("x", ["H", "H"], np.zeros((2, 3)), [8, 8, 8, 90, 90, 90], run="ENERGY")          # the grids that CP2K printed; a slanted cell takes as many points as a cube with its edges
    big = dict(symbols=["C"] * 290 + ["O", "H", "H"], n_host=290, cell=[24.3, 24.3, 24.3, 90, 90, 90], xyz=np.random.default_rng(0).random((293, 3)).tolist())
    with pytest.raises(heavy.NotPossible, match="GiB of memory for"): heavy.single_points("x", big, tmp_path / "never", 1)
    assert not (tmp_path / "never").exists()


def test_hydrogens_go_to_neutron_bond_lengths():
    """Only hydrogens on carbon, nitrogen and oxygen move, along their bonds, also across the edge of the cell."""
    from ase import Atoms
    u = np.array([1.0, 2.0, 2.0]) / 3; X = np.array([[0.2, 5, 5], [9.4, 5, 5], [5, 5, 5], 5 + 0.86 * u, [5, 2, 2], [5, 2, 2.82], [2, 8, 8], [2, 8, 9.2], [8, 8, 8], [8, 8, 9.6]]); a = Atoms("CHNHOHBHZrH", positions=X, cell=[10, 10, 10], pbc=True); b = heavy.normal(a)
    d = [b.get_distance(i, i + 1, mic=True) for i in range(0, 10, 2)]; assert np.allclose(d, [1.089, 1.015, 0.993, 1.2, 1.6], atol=1e-9) and np.array_equal(a.positions, X) and np.allclose(b.positions[::2], X[::2]) and np.allclose((b.positions[3] - 5) / 1.015, u)
    assert np.allclose(heavy.normal(b).positions, b.positions)          # a second time nothing moves


def test_uma_is_held_against_dft_wherever_both_were_run(tmp_path):
    s = Heavy(tmp_path, 3); off = {("HMF", 0): 9.0, ("levulinic_acid", 0): 6.0, ("HMF", 1): -3.0}; s.work = lambda s_, i, task, g: dict(energy_kJ_mol=-50.0, uma_minus_dft_kJ_mol=off[g, k]) if task == "dft" and (g, k := [r["id"] for r in s.ranking].index(i)) in off else dict(not_assessed="too large", kind="not applicable") if task == "dft" else dict(energy_kJ_mol=-50.0)
    heavy.run(s, 0, tmp_path, work=s.work); assert heavy.agreement(s) is None and "No ranked framework has both yet" in (tmp_path / "heavy_computation.md").read_text()
    heavy.run(s, 1, tmp_path, work=s.work); a = heavy.agreement(s); assert (a["energies"], a["frameworks"], a["leads"], a["largest_kJ_mol"], a["lead_rms_kJ_mol"], a["limit_kJ_mol"]) == (3, 2, 1, 9.0, 3.0, 5.7) and abs(a["rms_kJ_mol"] - 42 ** 0.5) < 1e-9
    assert "In 3 energies of 2 ranked frameworks UMA is off by 6.5 kJ/mol (root mean square), 9.0 at most" in (t := (tmp_path / "heavy_computation.md").read_text()) and "does not hold in general" in t
    assert "keeps to it here as well" in heavy.agreed(dict(a, rms_kJ_mol=5.0))


def test_what_is_said_about_uma_follows_its_tests():
    """Two sentences of the queue's report are written by hand; the records of the two tests that they tell of must say the same."""
    d = json.loads((prov.ROOT / "dev/hydrogen_test.json").read_text())["isotherms"]; assert d["NU-1000"]["within_tolerance"] and not d["ZIF-8"]["within_tolerance"] and "within the limit for NU-1000 but misses ZIF-8's by far" in heavy.TESTED
    d = json.loads((prov.ROOT / "dev/start_test.json").read_text()); p, e = d["437-MOF levulinic_acid where HMF sits"], d["ERARUM HMF where levulinic_acid sits"]; lead = [x["sitting_kJ_mol"] - x[k] for x in (p, e) for k in ("queue", "lowest")]
    assert f"gained {p['lower_by']:.0f} and {e['lower_by']:.0f} kJ/mol" in heavy.STARTS and f"HMF's lead fell from {-lead[0]:.0f} to {-lead[1]:.0f} kJ/mol" in heavy.STARTS and f"levulinic acid's lead of {-lead[2]:.0f} vanished" in heavy.STARTS and abs(lead[3]) < 1


def test_estimates_from_incomplete_files_are_named(tmp_path):
    s = Heavy(tmp_path, 3); s.go(1); assert heavy.incomplete(s) == []; s.warned = {s.ranking[1]["id"]: dict(charge="the file lacks hydrogens on its metal node"), s.ranking[2]["id"]: dict(toxic="Ni")}
    heavy.listing(s, tmp_path); assert f"1 of the 3 frameworks with an estimate carry the warning `charge` (rank {s.ranking[1]['rank']})" in (tmp_path / "heavy_computation.md").read_text()


def test_finished_dft_runs_are_read_whatever_the_memory_estimate_says(tmp_path, monkeypatch):
    b = dict(symbols=["C"] * 290 + ["O", "H", "H"], n_host=290, cell=[24.3, 24.3, 24.3, 90, 90, 90], xyz=np.random.default_rng(0).random((293, 3)).tolist(), energy_kJ_mol=-40.0); E = dict(complex=-10.02, host_full_basis=-7.0, guest_full_basis=-3.0)
    J = {t: x for t, x in ml.cp2k_jobs({"x": b}).items() if t.endswith(("complex", "full_basis"))}; assert len(J) == 3
    for t, x in J.items(): (tmp_path / f"{t}.inp").write_text(x); (tmp_path / f"{t}.out").write_text(next(k for k in E if t.endswith(k)))
    monkeypatch.setattr(dft, "parse", lambda t: dict(converged=t in E, energy_Eh=E.get(t), dispersion_Eh=0.0, version="stand-in", gap_eV=1.0)); monkeypatch.setattr(heavy.subprocess, "run", lambda *a, **k: pytest.fail("CP2K was started"))
    r = heavy.single_points("x", b, tmp_path, 1); assert abs(r["energy_kJ_mol"] + 0.02 * dft.EH) < 1e-6 and abs(r["uma_minus_dft_kJ_mol"] - (-40 + 0.02 * dft.EH)) < 1e-6
    next(tmp_path.glob("*complex.out")).unlink()
    with pytest.raises(heavy.NotPossible, match="GiB of memory for"): heavy.single_points("x", b, tmp_path, 1)


def test_a_run_without_time_keeps_the_note_of_the_last_one_with_time(tmp_path):
    s = Heavy(tmp_path, 4); note = lambda: (tmp_path / "heavy_computation.md").read_text(); s.go(1); s.go(0); assert "every job was done" in note() and len(s.log) == 4 * len(heavy.tasks())
    heavy.run(s, 0, tmp_path, work=s.work, pilot=True); assert "the pilot only tries" in note() and s.st.get("heavy_note", "last")["stopped_because"] == "every job was done"          # nor does the pilot's note take its place


def test_39_the_queue_resumes_and_reports_what_is_left(tmp_path):
    s = Heavy(tmp_path, 4); s.go(0); assert s.log == [] and heavy.progress(s)["next"]["rank"] == 1 and "no time was given" in (tmp_path / "heavy_computation.md").read_text()
    stop = SimpleNamespace(n=0); real = s.work
    def seven(*a):
        stop.n += 1
        if stop.n > 7: raise KeyboardInterrupt
        return real(*a)
    with pytest.raises(KeyboardInterrupt): heavy.run(s, 1, tmp_path, work=seven)
    p = heavy.progress(s); assert p["jobs_done"] == 7 and p["highest_rank_complete"] == 1 and p["next"] == dict(rank=2, mof_id=s.ranking[1]["id"], task="bind levulinic_acid"); s.go(1); assert len(s.log) == 24 == len(set(s.log)) and heavy.progress(s)["next"] is None


def test_covalent_frameworks_are_named():
    a = chains(9.0); a += Atoms("Cu", positions=[a.positions[0] + (1.9, 0, 0)]); r = warn.without_metal(cif(a)); assert r == dict(rank=1) and warn.without_metal(cif(atoms(HKUST))) == dict(rank=0)          # a polymer chain that carries copper, and a framework that copper holds together
    c = dict(cleaned(HKUST), rank=1); assert "covalent organic framework" in warn.warnings(c, dict(without_metal=r))["covalent"] and "covalent" not in warn.warnings(c, dict(without_metal=dict(rank=0))) and "covalent" not in warn.warnings(c, {})


def test_warnings_are_built_from_the_corrected_facts():
    """The first cleaning's own guesses about charge, bare metals and bound solvent must not reach the tables once a later stage has corrected them."""
    raw = cleaned(HKUST); late = dict({k: v for k, v in raw.items() if k != "audit"}, open_metals={}, coordinated={"dimethylformamide": 2}, charge=dict(verdict="undetermined")); assert raw["open_metals"] and raw["charge"]["verdict"] == "balanced"
    s = SimpleNamespace(ranking=[dict(id="S1", props=dict(contacts=None))], unranked=[], st=SimpleNamespace(get=lambda stage, key: raw), sha_of={"S1": "h"}, fact=lambda i: late, second=lambda i: "b/x.cif", made=lambda i: ("made", "", None), part=lambda i: None, sibling=lambda i: None, wet=lambda i: (2.8, "b/y.cif"), shut=lambda i: (2.1, "b/z.cif", ["pyridine"]))
    outputs.warn_all(s); w = s.warned["S1"]; assert "b/y.cif" in w["closed_by_water"] and "b/z.cif" in w["closed_as_made"] and "bare_metal" not in w and "could not be determined" in w["charge"] and "dimethylformamide" in w["bound_solvent"] and s.surface["S1"][0] == "indeterminate"


def test_frameworks_that_stay_near_the_top_whatever_is_chosen():
    row = lambda k, worst, percent=0: dict(id=k, tier=1, equal_weight_score=1 / k, equal_weight_rank=k, rank_without_hydrophobicity=k, other_charges=dict(rank_eqeq=k), weights=dict(percent_in_top_10=percent, worst_rank=worst)); R = [row(k, worst=20 * k, percent=95 if k == 1 else 50) for k in range(1, 61)]
    assert order.robust(R, 10) == [1] and order.robust(R, 100) == [1, 2, 3, 4, 5] and order.robust(R, 1000) == list(range(1, 51)) and order.robust([dict(R[0], other_charges=None)], 1000) == [] and order.LEVELS[0] == order.TOP


def test_warnings_have_a_source():
    c = cleaned(HKUST); w = warn.warnings(c, {}, "all solvent removed"); assert {"bare_metal", "stripped_water"} <= set(w) and "toxic" not in w and "Q3D" in warn.warnings(dict(c, metals={"Cd": 1}), {})["toxic"] and "radioactive" in warn.warnings(dict(c, metals={"U": 1}), {}) and "computer-made" in warn.warnings(c, {}, made="hypothetical")["hypothetical"]
    c = dict(c, audit=[dict(action="kept", what=e, count=1) for e in ("Cu", "Cl")]); assert warn.warnings(c, {})["lone_metal"].startswith("Cu atoms in the pores") and "lone_metal" not in w


def test_gas_and_hydrides_on_metals_are_named():
    """HAYZEP was measured with carbon monoxide on its iron, TUDPUH carries hydrogen atoms on zinc, HKUST-1 neither."""
    read = lambda n: clean.process((prov.ROOT / f"dataset/CSD_MOF_Collection-2/{n}_P1.cif").read_bytes()); on = lambda d: warn.on_metals(d["calc"] or d["cif"])
    a, b = read("hayzep"), read("tudpuh"); x, y = on(a), on(b); assert list(x["gas"]) == ["carbon monoxide"] and set(x["gas"]["carbon monoxide"]) == {"Fe"} and not x["hydride"] and set(y["hydride"]) == {"Zn"} and not y["gas"]
    assert "carbon monoxide sits on its Fe atoms" in warn.warnings(a, dict(on_metals=x))["gas_loaded"] and "only Zn holds" in warn.warnings(b, dict(on_metals=y))["hydride"] and on(cleaned(HKUST)) == dict(gas={}, hydride={}, energetic={})


def test_groups_known_from_explosives_are_named_with_a_source():
    """TEYKUG belongs to the M-BTT series, WAHDIT holds perchlorate, RITGUY silver acetylide."""
    for n, group, doi in (("TEYKUG", "benzenetristetrazolate", "10.1039/c8sc00971f"), ("WAHDIT", "perchlorate", "10.1021/ed062p1001"), ("RITGUY", "silver acetylide", "10.3390/molecules29235588")):
        c = clean.process(next((prov.ROOT / "dataset/litmof_db_ccdc/FSR").glob(f"*/{n}.cif")).read_bytes()); on = warn.on_metals(c["calc"] or c["cif"])
        assert list(on["energetic"]) == [group] and doi in warn.warnings(c, dict(on_metals=on))["energetic"], n
    assert set(prov.cfg("risks")["energetic"]["groups"]) == {*warn.ENERGETIC.values(), "silver acetylide"}


def test_a_lattice_is_recognised_in_any_setting():
    from ase.geometry import cell_to_cellpar, cellpar_to_cell
    same = lambda a, b: np.abs(a - b).max() < 1e-9; I = [12.3, 12.3, 12.3, 90, 90, 90]; small = lambda c, m: list(cell_to_cellpar(np.array(m) @ cellpar_to_cell(c)))
    P = small(I, [[-.5, .5, .5], [.5, -.5, .5], [.5, .5, -.5]]); assert same(lattice.lengths(I, "I"), lattice.lengths(P)) and not same(lattice.lengths(I), lattice.lengths(P)) and lattice.numbers(P) == lattice.numbers(I) == 1
    M = [20.1, 7.3, 11.9, 90, 103.7, 90]; Q = small(M, [[.5, .5, 0], [.5, -.5, 0], [1, 0, 1]]); assert same(lattice.lengths(M, "C"), lattice.lengths(Q)) and [lattice.numbers(x) for x in (Q, [9, 9, 14, 90, 90, 120], [8, 9, 10, 90, 90, 90], [8, 9, 10, 81, 95, 104])] == [4, 2, 3, 6]
    f = lambda formula, metal="Zn", core=None: dict(metals={metal: 1}, formula=formula, core=core, nets=1); hit = lambda c, f1, d, f2: lattice.match([("S", c, f1)], [(d, f2, "file")]).get("S", (None, None))
    assert hit(P, f("C8H10N4Zn"), I, f("C8N4Zn")) == ("the same metals, and as much carbon and nitrogen per metal", "file") and hit(P, f("C8N4Zn", core="x"), I, f("C20N9Zn", core="x"))[1] == "file"
    assert hit(P, f("C8H10N4Zn"), I, f("C8H4O4Zn")) == (None, None) == hit(P, f("C8N4Co", "Co"), I, f("C8N4Zn"))          # one number agrees too easily; other metals are another compound
    assert "rarely agrees by chance" in hit(Q, f("C8H10N4Zn"), M, f("C30H4O9Zn"))[0] and hit([x * 1.00003 for x in Q[:3]] + Q[3:], f("C8N4Zn"), M, f("C8N4Zn")) == (None, None)


def test_a_structure_gets_the_paper_of_another_file_of_the_same_crystal(tmp_path):
    """LACZAU carries no paper; the supporting file of 10.1039/d0ra09305j holds the same crystal with more in its pores."""
    r = tmp_path / "given"; r.mkdir(); (r / "LACZAU.cif").write_bytes((prov.ROOT / "dataset/litmof_db_ccdc/FSR/neutral/LACZAU.cif").read_bytes()); (r / "d0ra09305j2_FSR_pacman.cif").write_bytes((prov.ROOT / "data/coremof2024/SI/NCR/both/d0ra09305j2_FSR_pacman.cif").read_bytes()); (r / "zif.cif").write_text(cif(atoms(ZIF)))
    s = main.Screen(r, tmp_path / "out", 2); s.inventory(); s.read(s.files); row = lambda: next(x for x in s.files if x["name"] == "LACZAU.cif"); old = {k: row()[k] for k in ("doi", "made", "evidence")}; assert old["doi"] is None and old["made"] == "unknown"
    s.group(s.files); x = row(); assert x["doi"] == "10.1039/d0ra09305j" and x["made"] == "made" and "d0ra09305j2_FSR_pacman.cif" in x["evidence"] and list(s.shared) == [s.rep[x["sha"]]] and next(x for x in s.files if x["name"] == "zif.cif")["doi"] is None
    s.group([x]); assert {k: x[k] for k in old} == old and not s.shared          # without the other file there is nothing to go by, and what an earlier set of files had shown is gone
    x["label"] = "metal replaced by a computer"; s.group(s.files); assert x["doi"] is None


def test_a_run_starts_from_what_the_store_says(tmp_path, monkeypatch):
    """The pilot works out a better framework for some files. The full run must not begin with that, or its tables would depend on whether the pilot ran in the same process."""
    r = tmp_path / "given"; r.mkdir(); (r / "zif.cif").write_text(cif(atoms(ZIF))); s = main.Screen(r, tmp_path / "out", 2); s.inventory(); s.read(s.files); x = s.files[0]["sha"]; core = s.facts[x]["core"]; s.facts[x]["core"] = "another"; s.free["S0"] = dict(core="another", nets=1)
    def stop(self): raise KeyboardInterrupt
    monkeypatch.setattr(main.Screen, "evidence", stop); monkeypatch.setattr(outputs, "manifest", lambda *a, **k: None)
    with pytest.raises(KeyboardInterrupt): s.run(s.files, "full")
    assert s.facts[x]["core"] == core and not s.free


# ---- further checks on what the numbers rest on
def test_molecules_are_the_ones_named():
    V = feed.verify(); assert all(v["verified"] and v["inchikey_pubchem"] == v["inchikey_rdkit_from_3d_record"] == v["inchikey_rdkit_from_smiles"] for v in V.values()) and V["HMF"]["inchikey_pubchem"] == "NOEGNKMFWQHSLB-UHFFFAOYSA-N"
    m, e = feed.shapes("HMF"); assert m.GetNumConformers() > 2 and np.abs(m.GetConformer(0).GetPositions() - feed.pubchem(237332).GetConformer().GetPositions()).max() < 1e-9
    s, x = "OCHOH", [(0, 0, 0), (1.2, 0, 0), (1.8, 0.95, 0), (1.9, -1.15, 0), (1.3, -1.9, 0)]; assert feed.perceived(list(s), x) == V["formic_acid"]["inchikey_pubchem"] != V["HMF"]["inchikey_pubchem"]


def test_acids_are_ions_at_ph_7_and_not_at_ph_2():
    a, b = feed.case("A"), feed.case("B"); assert a["concentrations_g_per_L"] == b["concentrations_g_per_L"] and abs(a["pH"] - 2.21) < 0.01 and b["pH"] == 7.02 and a["fraction_ionised"]["levulinic_acid"] < 0.01 and b["fraction_ionised"]["levulinic_acid"] > 0.99 and b["fraction_ionised"]["formic_acid"] > 0.99
    assert abs(sum(b["species_mol_per_L"][k] for k in ("levulinate", "formate")) - b["strong_base_needed_mol_per_L"]) < 1e-3 and feed.ionised(5.0, 5.0) == 0.5


def test_smaller_cell_is_the_same_crystal():
    a = atoms(MIL); b = a.repeat((2, 1, 1)); c, m = clean.primitive(b); assert m >= 2 and len(b) == m * len(c) and abs(b.get_volume() / c.get_volume() - m) < 1e-6
    f, g = Graph(b), Graph(c); deg = lambda f: Counter((str(f.sym[k]), len(f.nb[k])) for k in range(f.n)); assert {k: v for k, v in deg(f).items()} == {k: m * v for k, v in deg(g).items()}; x = b.copy(); x.positions[0] += 0.1; assert clean.primitive(x)[1] < m


def test_force_field_covers_every_element_and_changes_none():
    old, new = raspa.framework_lj(), props.lj(); assert all(new[k] == v for k, v in old.items()) and {"Na", "Tb", "Ba", "I", "W", "Y"} <= set(new) - set(old); uff = {}
    for l in props.UFF.read_text().splitlines():
        w = l.split("\t")
        if len(w) == 12 and w[0][0] != "#": uff[w[0][:2].rstrip("_")] = (float(w[4]) / raspa.KB, float(w[3]) * 2 ** (-1 / 6))
    for m in ("Zn", "Cu", "Co", "Ni", "Zr", "Cd", "Mn", "Fe", "Cr", "Mg", "Ti", "V"): assert np.allclose(old[m], uff[m], rtol=2e-3), m
    with props.every_element(): assert raspa.framework_lj() == new
    assert raspa.framework_lj() == old


@pytest.mark.parametrize("name,split", [(ZIF, None), (UIO, None), (UIO, 0.0), (MIL, None)])
def test_fast_insertions_repeat_the_original_ones(name, split, monkeypatch):
    """The screen's insertion program against the original pipeline's: the same energy at the same places, for water and for a guest with fifteen atoms, and the same Henry coefficient from the same random numbers. A split at 0 A^3 tries the settings for very large cells."""
    if split is not None: monkeypatch.setattr(insert, "SPLIT", (split, *insert.SPLIT[1:]))
    f = Framework(prov.ROOT / db.cif(name)); a, b = widom.Host(f), insert.Host(f); rng = np.random.default_rng(4); p, r = rng.random((4000, 3)) @ a.h, widom.rotations(rng, 4000); assert b.alpha == (0.5 if split is None else widom.ALPHA)
    for g in (raspa.spce(), guests.model("HMF")): x, y = a.energy(g, p, r), b.energy(g, p, r); k = np.isfinite(x) & (x < 5000); assert np.isfinite(y[k]).all() and np.allclose(x[k], y[k], atol=0.3) and (y[~np.isfinite(x)] > 5000).all()
    probe = dict(xyz=[[0, 0, 0]], charges=[1.0], lj=[(0.0, 1.0)]); x, y = a.energy(probe, p, r), b.energy(probe, p, r); k = cKDTree(a.atoms[:, :3]).query(p)[0] > 1.5; assert k.sum() > 1000 and np.allclose(x[k], y[k], atol=1.0)          # the electrostatic potential: a charge without a core, wherever an atom of a molecule can be. Closer to a nucleus both are up to 3 K off an exact sum
    x, y = (widom.widom(h, raspa.spce(), 298.0, 50000, 1) for h in (a, b)); assert y["henry_mol_kg_Pa"] == pytest.approx(x["henry_mol_kg_Pa"], rel=1e-3) and y["henry_err"] == pytest.approx(x["henry_err"], rel=5e-3)


def test_placements_around_the_strong_sites_give_the_uniform_average(monkeypatch):
    """Where uniform insertion settles water's affinity, both agree. In the database's NU-1000, whose nodes hold water strongly, it does not at this length. The second way then gives the same value from two seeds, 10^5.36. Eight times as many uniform placements reach 10^5.14 in the original pipeline, with an error of 30%."""
    monkeypatch.setattr(settle, "SEARCH", 100_000); monkeypatch.setattr(settle, "ROUND", 25_000); monkeypatch.setattr(settle, "EACH", 25_000); w = raspa.spce(); K = "henry_mol_kg_Pa"
    h = insert.Host(Framework(prov.ROOT / db.cif(MIL))); a, b = widom.widom(h, w, 298.0, 400_000, 1), settle.affinity(h, w, 298.0, 500); assert a["henry_err"] < 0.1 * a[K] and abs(a[K] - b[K]) < 4 * np.hypot(a["henry_err"], b["henry_err"])
    h = insert.Host(Framework(prov.ROOT / db.cif("2019[Zr][csq]3[ASR]1"))); a, b, c = widom.widom(h, w, 298.0, 200_000, 1), *(settle.affinity(h, w, 298.0, 1500, k) for k in (1, 2))
    assert a["henry_err"] > 0.3 * a[K] and max(b["henry_err"] / b[K], c["henry_err"] / c[K]) < 0.15 and abs(b[K] - c[K]) < 4 * np.hypot(b["henry_err"], c["henry_err"]) and abs(np.log10(b[K]) - 5.36) < 0.1


def test_the_order_takes_the_settled_water_value(screen, monkeypatch):
    s = screen; stand_in(s, monkeypatch); s.run(s.files, "full"); a, b = sorted(r["id"] for r in s.ranking)[:2]; rough = dict(henry_mol_kg_Pa=1e3, henry_err=900.0, converged=False, dry=-3.0, dry_error=0.4, potential_V=dict(mean=1.0))
    s.st.put("water", [(a, "test", rough), (b, "test", rough)]); s.st.put("water_sites", [(a, "test", dict(henry_mol_kg_Pa=4e3, henry_err=40.0, converged=True, dry=-3.6, dry_error=0.004))]); R = {r["id"]: r for r in s.rows(s.chosen)}
    assert R[a]["dry"] == -3.6 and R[a]["props"]["water"]["potential_V"] == dict(mean=1.0) and "strong sites" in R[a]["props"]["water"]["found_by"] and R[b]["dry"] is None and "did not settle" in outputs.explain(s, R[b], {})


def net(i): return nets.framework(cif(atoms(i)))
def test_zinc_oxide_clusters_fail_in_water_unless_their_own_paper_says_otherwise():
    """MOF-5 by its own evidence, the interpenetrated sister of MOF-177 by its class, CPM-300 not at all: its paper shows it in boiling water."""
    read = lambda p: clean.process((prov.ROOT / p).read_bytes()); L = "dataset/litmof_db_ccdc/FSR/neutral/"; mof5, btb, cpm = read(L + "EDUSIF.cif"), read(L + "VOLQOD.cif"), read(db.cif("2018[Zn][acs]3[ASR]1"))
    assert {evidence.metal_class(f) for f in (mof5, btb, cpm)} == {"zinc_oxide_cluster_carboxylate"}
    for a in "AB":
        x, y = evidence.stable(mof5, a, ["MOF-5"], None), evidence.stable(btb, a, [], None); assert x["call"] == y["call"] == "degrades" and (x["evidence"], y["evidence"]) == ("this_framework", "metal_linker_class") and judge.stability(y)[1] == judge.FAIL
    z = evidence.stable(cpm, "B", [], None, "10.1021/jacs.8b08316"); assert z["call"] == "supported" and z["evidence"] == "this_framework"


def test_the_zinc_cluster_is_found_in_any_cell_and_beside_linkers_of_unknown_charge(tmp_path):
    """The balance counts in the smallest cell, the metals are those of the file's cell, four times as large for MOF-5. The charge of WAKHUO's iodinated linker cannot be told, but its node is the same."""
    r = tmp_path / "given"; r.mkdir()
    for n in ("EDUSIF", "WAKHUO"): (r / f"{n}.cif").write_bytes((prov.ROOT / f"dataset/litmof_db_ccdc/FSR/neutral/{n}.cif").read_bytes())
    s = main.Screen(r, tmp_path / "out", 1); s.inventory(); s.read(s.files); s.group(s.files); s.balances(); c = {s.of[i][0]["name"]: s.fact(i) for i in s.of}
    a, b = c["EDUSIF.cif"], c["WAKHUO.cif"]; assert a["cells"] == 4 and a["metals"]["Zn"] == 4 * a["charge"]["bare_oxygens"] and a["charge"]["verdict"] == "balanced"
    assert b["charge"]["verdict"] == "undetermined" and b["metals"]["Zn"] == 4 * b["charge"]["bare_oxygens"] and {evidence.metal_class(x) for x in (a, b)} == {"zinc_oxide_cluster_carboxylate"}


def test_the_second_charges_follow_the_package_and_belong_to_the_crystal():
    t = cleaned(ZIF)["cif"]; a = pores.load(t).atoms; C = np.array(a.cell); sym = [*map(str, a.symbols)]; x = a.get_scaled_positions(); q = np.array(props.charge("eqeq", [t])[0]["q"]); own = eqeq.solve(x @ C, C, sym, split=50.0, cells=2)
    assert abs(own - q).max() < 0.0016          # with the package's sums its charges, which it rounds to 0.001 and then makes neutral by changing the first atoms by 0.001
    c = eqeq.charges(t); z = np.array(c["q"]); assert "10.1021/jz3008485" in c["tool"] and abs(z.sum()) < 1e-3 and z[[s == "Zn" for s in sym]].min() > 0.5 and z[[s == "N" for s in sym]].max() < 0
    for y, k in ((eqeq.solve(((x + (0.31, 0.17, 0.44)) % 1) @ C, C, sym, split=5.5), 1), (eqeq.solve(np.r_[x @ C, (x + (0, 0, 1)) @ C], C * np.array([[1], [1], [2]]), sym * 2), 2)): assert abs(y - np.tile(z, k)).max() < 1e-5          # neither the origin, nor the splitting, nor the choice of cell
    away = eqeq.solve(((x + (0.31, 0.17, 0.44)) % 1) @ C, C, sym, split=50.0, cells=2); assert abs(away - own).max() > 0.01          # the package's sums do depend on the origin
    u = a.copy(); u.symbols[sym.index("Zn")] = "U"; assert "U" in eqeq.charges(proc(u)["cif"])["not_assessed"]
    b = a.copy(); n = sym.index("C"); b += Atoms("C", positions=[b.positions[n] + (0.45, 0, 0)]); r = eqeq.charges(db.cif_text(b, name="t")); assert "q" not in r and ("no stable solution" in r["not_assessed"] or "more than it can carry" in r["not_assessed"])


def test_faster_charges_are_the_packages_own(tmp_path):
    import subprocess
    new = prov.ROOT / "bin/pacman_run.py"; line = "pmcharge.CIF2json, Spacegroup.equivalent_sites = graph, sites\n"; t = new.read_text(); assert t.count(line) == 1; (tmp_path / "as_is.py").write_text(t.replace(line, "")); got = []; text = cleaned(MIL)["cif"]
    for k, script in enumerate((new, tmp_path / "as_is.py")):
        p = tmp_path / f"m{k}.cif"; p.write_text(text); r = subprocess.run([str(props.PACMAN), str(script), "0", str(p)], capture_output=True, text=True); got.append(json.loads(r.stdout.splitlines()[-1])["q"])
    assert got[0] == got[1] and len(got[0]) == cleaned(MIL)["n_calc"] and abs(sum(got[0])) < 1e-3


def test_the_report_lists_frameworks_that_are_made_and_known_to_survive(screen, monkeypatch):
    stand_in(screen, monkeypatch); screen.run(screen.files, "full"); s = screen; R = s.ranking; row = {r["mof_id"]: r for r in report.outputs_rows(s)}; L = report.known(s, R, row)
    assert "surviving in acid" in L[0] and "(1 here)" in L[0] and any("| UiO-66, already tested with HMF | Zr |" in x and "10.1038/srep16613) | this framework | 2 | PASS |" in x for x in L) and not any("near pH 7 (" in x for x in L)          # UiO-66 was made for an HMF test; nothing says so of the others
    made = {i: dict(r, synthesis_status="made", structure_doi="10.1/x") for i, r in row.items()}; L = report.known(s, R, made); mil = next(r for r in R if row[r["id"]]["stability_pH_7"] == "supported")
    assert len(R) > 1 and sum("(1 here)" in x for x in L) == 2 and any(f"| {mil['rank']} | MIL-53(Al) |" in x and "10.1/x" in x and s.stability(mil["id"])["B"]["doi"] in x for x in L) and sum("only less known" in x for x in L) == 1


def test_the_open_database_names_the_paper_behind_a_refcode(monkeypatch):
    e = dict(entry="1", doi="10.1/x", cell_differs_by=0.00002, share=1.0); monkeypatch.setattr(evidence, "compared", lambda: dict(QQQQQQ01=e, WWWWWW=dict(e, cell_differs_by=0.0007), EEEEEE=dict(e, doi=None), cm0c1_si_001=e)); discover.entries.cache_clear()
    try: assert discover.looked_up("qqqqqq01_clean", "QQQQQQ01")[0] == "10.1/x" and "entry 1 has the same cell" in discover.looked_up("qqqqqq01", "QQQQQQ01")[1] and all(discover.looked_up(x.lower(), x) == (None, None) for x in ("QQQQQQ", "QQQQQQ02", "WWWWWW", "EEEEEE", "RRRRRR"))
    finally: discover.entries.cache_clear()


def test_who_reported_a_crystal(tmp_path):
    d = tmp_path / "in/papers"; d.mkdir(parents=True); text = cif(atoms(MIL)); names = ["ja202154j_si_002_ASR.cif", "ic048812+si20040826_035032.cif", "ja0660047si20060818_060256.cif", "c6ce00407e5_ASR_pacman.cif", "s42256-020-00271-1_6_FSR.cif", "41557_2017_BFnchem2718_MOESM486_ESM.cif", "s10876-021-02049-w_ASR.cif", "alf100K_ASR.cif", "DUHNIH_x.cif", "ABCDEF_x.cif"]
    for n in names: (d / n).write_text(text)
    (d / "ASR_data_SI_1.csv").write_text("coreid,refcode,DOI,name\nx1,DUHNIH_x,unknown,-\n"); r = {x["name"]: x for x in discover.find(tmp_path / "in")["files"]}; get = lambda n: (r[n]["doi"], r[n]["made"])
    assert get(names[0]) == ("10.1021/ja202154j", "made") and get(names[1])[0] == "10.1021/ic048812+" and get(names[2])[0] == "10.1021/ja0660047"
    assert get(names[3]) == ("10.1039/c6ce00407e", "hypothetical") and get(names[4]) == ("10.1038/s42256-020-00271-1", "hypothetical") and "no proof" in r[names[3]]["evidence"]
    assert get(names[5]) == ("10.1038/nchem.2718", "made") and get(names[6]) == ("10.1007/s10876-021-02049-w", "made") and all(get(n) == (None, "unknown") for n in names[7:])
    c = settings.cfg(); assert all(re.compile(a) and b.startswith("10.") for a, b in c["article_names"]) and all(x["made"] in ("hypothetical", "unknown") and x["what"] for x in c["no_proof_of_synthesis"].values())


def test_versions_of_one_crystal_are_one_framework():
    full, bare, twin = ("a", 1, "n"), ("b", 1, "n"), ("c", 2, "n"); C = dict(x=full, y=bare, z=twin, w=("d", 1, "n"), v=None); f = lambda s: dict(formula=s)
    files = [("x", "XAHPUT", f("C30H23CuO6")), ("y", "XAHPUT01", f("C30H16CuO5")), ("z", "XAHPUT", f("C30H23CuO6")), ("w", "XAHPUT", f("C30H21CuNO5")), ("v", "XAHPUT", f("C30H21CuO5")), ("x", "my_file", f("C30H23CuO6"))]
    a = evidence.one_crystal(files, C.get); same = lambda k: a.get(C[k], C[k]); assert same("x") == same("y") and len({same(k) for k in "xyzw"}) == 3          # another number of nets or another element is another framework
    assert evidence.one_crystal([("x", "ABCDEF", f("C2Zn")), ("y", "ABCDEG", f("C2Zn"))], C.get) == {} and evidence.proportions("C60H30O13Zn4") == evidence.proportions("C15Zn") == (("C", 15.0), ("Zn", 1.0))


def test_one_crystal_under_two_names_is_one_framework():
    """The supplement of a paper and the CSD entry made from it have the same cell, number for number. One of them may lack hydrogens, or show both places of a disordered oxygen."""
    f = lambda s: dict(formula=s); box = lambda a: [a, 11.0, 12.0, 90.0, 90.0, 90.0]; C = dict(x=("a", 1, "n"), y=("b", 1, "n"), z=("b", 1, "n"), w=("c", 1, "m"), v=("b", 1, "n")); cells = dict(x=box(10.0), y=box(10.0), z=box(10.01), w=box(10.0), v=box(10.0))
    x, y, z, w, v = ("x", "HEMBOT", f("C24H12BiN3O6")), ("y", "c7dt01744h2_ASR_pacman", f("C24BiN3O6")), ("z", "c7dt01744h3", f("C24BiN3O6")), ("w", "c7dt01744h4", f("C24H12BiN3O7")), ("v", "c7dt01744h5", f("C24BiBrN3O6"))
    one = lambda *F: (lambda same, sets: len({evidence.one_crystal(F, C.get, same, sets).get(C[i], C[i]) for i, *_ in F}) == 1)(*evidence.twins(F, C.get, cells.get))
    assert one(x, y) and not one(x, z) and one(x, w) and not one(y, w) and not one(x, v)          # another cell, another net in two articles, and another element: two frameworks
    same, sets = evidence.twins([x, y, w], C.get, cells.get); s = SimpleNamespace(same=same); assert main.Screen.compound(s, "c7dt01744h2_FSR_pacman") == main.Screen.compound(s, "HEMBOT01") == "HEMBOT" and main.Screen.compound(s, "c7dt01744h4") == "c7dt01744h4" and len(sets) == 1
    assert evidence.family("ja7b05702_si_003_ASR_pacman") == "ja7b05702_si_003" != evidence.family("ja7b05858_si_001_FSR_pacman")          # not the first six letters, which two papers can share


def test_one_badly_drawn_file_does_not_join_two_frameworks():
    """SABVUN01 gives the benzene rings of MIL-53(Al) the hydrogens of the cyclohexane rings of CAU-13(Al)."""
    C = dict(zip("abcdef", [("K", 1, "n"), ("L", 1, "n")] * 3)); f = lambda **x: dict(formula="C8H5AlO5", flags=(), defects=[]) | x; linked = [("a", "SABVUN", f()), ("b", "SABVUN01", f())]; one = lambda *F: bool(evidence.one_crystal(F, C.get))
    c, d = ("c", "AAAAAA", f()), ("d", "BBBBBB", f()); assert one(*linked) and one(*linked, c) and not one(*linked, c, d) and not one(c, d)
    assert one(*linked, c, ("d", "BBBBBB", f(defects=["x"]))) and one(*linked, c, ("d", "BBBBBB", f(flags=["hydrogens_missing_on_oxygen_or_nitrogen"])))          # nothing sound and complete shows the second one alone
    assert one(*linked, c, d, ("e", "CCCCCC", f()), ("f", "CCCCCC01", f()))          # two families show both


def test_a_crystal_without_a_bond_graph_is_one_framework_by_its_name(tmp_path):
    """BINYIJ is held together by long bonds. The collection has it with and without the water on its metals."""
    (tmp_path / "in/a").mkdir(parents=True); (tmp_path / "in/b").mkdir()
    for a, b in (("a", "FSR"), ("b", "BSR")): shutil.copy(prov.ROOT / f"dataset/litmof_db_ccdc/{b}/neutral/BINYIJ.cif", tmp_path / f"in/{a}/BINYIJ.cif")
    s = main.Screen(tmp_path / "in", tmp_path / "out", 2); s.inventory(); s.read(s.files); s.group(s.files); s.evidence(); s.check(); assert len(s.of) == 2 and {s.core(i) for i in s.of} == {("BINYIJ C21Mn3N4O14", 0, "")} and outputs.framework_id(s, next(iter(s.of))) == "BINYIJ"
    assert evidence.unnamed(None, dict(formula="C2Zn")) is None and evidence.unnamed("EKUDIX01", dict(formula="C20H20CuN2O4")) == evidence.unnamed("EKUDIX", dict(formula="C20H18CuN2O4"))


def test_names_from_papers_are_unambiguous():
    f = lambda formula, nets=1, **m: dict(formula=formula, nets=nets, metals=m); get = evidence.named_in_paper; L = settings.cfg()["names_in_papers"]
    assert get("10.1021/JACS.0c05074", f("C20H12N6Ni", 2, Ni=1)) == "BUT-32" and get("10.1021/jacs.0c05074", f("C20H12N6Ni", Ni=1)) == "BUT-33" and get("10.1021/ic201376t", f("C30H18CuO4", Cu=1)) == "MOF-399" and get("10.1021/ic201376t", f("C28H16CuN2O4", 2, Cu=1)) == "MOF-388"
    assert get("10.1021/ja507269n", f("C144H72Co3Fe6N12O26", Co=3, Fe=6)) == "PCN-600(Co)" and get("10.1021/ja507269n", f("C144H72Fe6N12O26Zn3", Zn=3, Fe=6)) is None and get("10.1021/none", f("C2Zn", Zn=1)) is None and get(None, f("C2Zn", Zn=1)) is None
    assert all(x["doi"] == x["doi"].lower() and x["doi"].startswith("10.") and x["name"] and set(x) <= {"doi", "name", "metals", "has", "lacks", "carbon_per_metal", "nets"} for x in L) and len({(x["doi"], str({k: v for k, v in x.items() if k not in ("doi", "name")})) for x in L}) == len(L)


def test_a_formula_that_needs_mixed_charges_is_named():
    q = lambda n, **m: dict(metals=m, charge=dict(verdict="balanced", metal_charge_required=n)); assert "3 Fe need +8 together" in warn.mixed(q(8, Fe=3)) and warn.mixed(q(9, Fe=3)) is None and warn.mixed(q(6, Cu=3)) is None and warn.mixed(q(5, Cu=3)) and warn.mixed(dict(q(8, Fe=3), charge=dict(verdict="undetermined"))) is None
    c = cleaned(HKUST); assert "charge" not in warn.warnings(c, {}) and "mixed charges" in warn.warnings(dict(c, charge=dict(c["charge"], metal_charge_required=c["charge"]["metal_charge_required"] - 1)), {})["charge"]


def test_a_class_that_usually_survives_does_not_prove_a_framework():
    """UiO-67 in acid: the entry rests on its class, so it is no proof for the framework. A class that breaks down still counts."""
    c = cleaned(UIO); a, b = (evidence.stable(c, k, ["UiO-67"], None) for k in "AB"); x = prov.cfg("stability"); e = next(f for f in x["frameworks"] if f["name"] == "UiO-67"); assert (e["A_as_received"]["call"], e["A_as_received"]["evidence_class"]) == ("supported", "metal_linker_class") and a["call"] == "unknown" and b["call"] == "supported" and b["evidence"] == "this_framework"


def test_only_metals_that_hold_a_framework_give_it_its_class():
    """Potassium in the pores of a gadolinium oxalate touches a carboxylate, and so do copper complexes beside a chain. Losing them does not take the framework apart. In TUWWIT nothing but potassium ties the chromium oxalate units together, and the cobalt complex between them is loose."""
    d = prov.ROOT / "dataset/litmof_db_ccdc"; look = lambda n: (lambda c: (c, grip.look(c["calc"] or c["cif"])))(clean.process((d / n).read_bytes())); has = lambda x, e: "carboxylate" in (x["linkages"].get(e) or {})
    c, x = look("FSR/neutral/JEDJUY.cif"); assert evidence.grip_matters(c) and x["left_out"] == ["K"] and has(x, "Gd") and evidence.metal_class(c) == "low_valent_carboxylate" and evidence.metal_class(dict(c, framework_linkages=x["linkages"])) == "other"
    c, x = look("ION/TUWWIT.cif"); assert evidence.grip_matters(c) and x["left_out"] == ["Co"] and has(x, "K") and evidence.metal_class(dict(c, framework_linkages=x["linkages"])) == "low_valent_carboxylate"
    c, x = look("ION/KALQOG.cif"); assert "metal_complex_kept" in c["flags"] and x["left_out"] == ["Cu"] and has(dict(linkages=c["linkages"]), "Cu") and not has(x, "Cu") and evidence.metal_class(dict(c, framework_linkages=x["linkages"])) == "pyridyl_or_neutral_donor"
    c, x = look("FSR/neutral/DEMFOU.cif"); y = dict(c, framework_linkages=x["linkages"]); assert x["left_out"] == ["Pd"] and evidence.metal_class(c) == "other" and evidence.rings_matter(y) and evidence.metal_class(y) == "low_valent_azolate"          # palladium cyanide between copper imidazolate chains hides their class
    assert not evidence.grip_matters(cleaned(HKUST)) and not evidence.grip_matters(cleaned(MIL)) and grip.look(cif(atoms(HKUST)))["left_out"] == []


def test_the_files_of_a_framework_decide_together_on_its_class(tmp_path):
    """One file of Co-MOF-74 draws hydrogens on the carboxylates. Alone it would escape the rule for acid that all other files of the framework fail by."""
    f = evidence.common_class; low = "low_valent_carboxylate"; assert f([(low, False)] * 23 + [("other", False)]) == low and f([("other", True), (low, False), (low, False)]) == "other" and f([(low, False), ("other", False)]) == low and f([("pyridyl_or_neutral_donor", False), ("other", False)]) == "pyridyl_or_neutral_donor" and f([]) is None
    d = prov.ROOT / "dataset"; (tmp_path / "in/a").mkdir(parents=True); (tmp_path / "in/b").mkdir(); shutil.copy(d / "CSD_MOF_Collection/satnor04_P1_H.cif", tmp_path / "in/a/satnor04_P1_H.cif"); shutil.copy(d / "litmof_db_ccdc/FSR/neutral/SATNOR04.cif", tmp_path / "in/b/SATNOR04.cif")
    s = main.Screen(tmp_path / "in", tmp_path / "out", 2); s.inventory(); s.read(s.files); s.group(s.files); s.evidence(); s.check(); own = {evidence.metal_class(s.fact(i)) for i in s.of}; assert len(s.of) == 2 and own == {"other", low} and len({s.core(i) for i in s.of}) == 1
    assert {(v["cases"]["A"]["status"], v["cases"]["A"]["check"], v["cases"]["B"]["status"]) for v in s.verdicts.values()} == {(judge.FAIL, "G", judge.PASS)} and any("alone would count as other" in s.stability(i)["A"]["note"] for i in s.of)


def test_a_node_of_mixed_valence_belongs_to_no_class():
    """Fe(II)Fe(III)2 is neither a node of divalent nor one of trivalent iron."""
    x = lambda need, n=3, **m: dict(metals=m or {"Fe": n}, linkages={e: {"carboxylate": 12} for e in m or {"Fe": n}}, flags=[], charge=dict(verdict="balanced", metal_charge_required=need, bare_oxygens=0)); k = evidence.metal_class
    assert (k(x(6)), k(x(8)), k(x(9))) == ("low_valent_carboxylate", evidence.MIXED, "high_valent_carboxylate") and k(x(8, Cr=2, Al=1)) == evidence.MIXED and k(x(7, Cr=2, Al=1)) == "low_valent_carboxylate"
    assert [evidence.stable(x(n), "A", [], None)["call"] for n in (6, 8, 9)] == ["degrades", "unknown", "unknown"] and "partly divalent" in evidence.stable(x(8), "A", [], None)["note"]


def test_a_pore_that_opens_only_without_its_ligand_is_named():
    """A cyanide net with pyridine on its metals opens 1.5 A. One collection takes the pyridine off, and then HMF fits."""
    w = pores.width(); on = dict(a={}, b={"pyridine": 6}, c={"water": 6}, d={"dimethylformamide": 3}); opening = dict(a=dict(limiting_A=5.3), b=dict(limiting_A=1.47), c=dict(limiting_A=w + 1), d=dict(limiting_A=3.0)); fits = dict(a=dict(fits=9), c=dict(fits=4))
    s = lambda *kin, wet=None: SimpleNamespace(fact=lambda i: dict(coordinated=on[i]), kin={"K": kin}, core=lambda i: "K", opening=opening, fits=fits, place=lambda r: r, of={i: [f"x/{i}.cif"] for i in on}, wet=lambda i: wet); go = lambda s, i="a": main.Screen.shut(s, i)
    assert go(s("a", "b")) == (1.47, "x/b.cif", ["pyridine"]) and go(s("a", "b", "d")) == (3.0, "x/d.cif", ["dimethylformamide"]) and go(s("a", "b", "c")) is None and go(s("a", "b"), "b") is None and go(s("a", "b", wet=(2.8, "x/e.cif"))) is None and go(s("a")) is None          # with water on its metals, c lets HMF in
    assert "holds pyridine on its metals and opens 1.47 A, less than the 4.14 A that HMF needs (x/b.cif)" in warn.warnings(cleaned(HKUST), {}, shut=(1.47, "x/b.cif", ["pyridine"]))["closed_as_made"] and "closed_as_made" not in warn.warnings(cleaned(HKUST), {})


def test_iron_trimesate_is_one_framework_and_collapses_at_pH_7():
    """MIL-100(Fe): two crystals, one of them without hydrogens. Stable for weeks at the pH it makes itself, 3.2, and collapsing at pH 7. A test at pH 3.2 decides nothing for a feed of pH 2.2."""
    x = settings.cfg()["same_framework"][0]; a, b = (clean.process((prov.ROOT / f"dataset/{p}").read_bytes()) for p in ("CSD-modified/cifs/NCR/CIGXIA_ASR_pacman.cif", "SI/NCR/d4ce00735b2_1_ASR_pacman.cif")); m, n = (nets.framework(c["calc"] or c["cif"]) for c in (a, b))
    assert (x["crystal"], x["same_as"]) == ("CIGXIA", "d4ce00735b2_1") and m["core"] != n["core"] and m["net"] == n["net"] and evidence.proportions(a["formula"]) == evidence.proportions(b["formula"])
    key = {"p": (m["core"], 1, m["net"]), "q": (n["core"], 1, n["net"])}; files = [("p", "CIGXIA", a), ("q", "d4ce00735b2_1_ASR_pacman", b)]; assert not evidence.one_crystal(files, key.get) and evidence.one_crystal(files, key.get, {x["crystal"]: x["same_as"]})
    A, B = (evidence.stable(b, k, ["MIL-100(Fe)"], None) for k in "AB"); assert (A["call"], A["evidence"], A["pH_tested"]) == ("unknown", "this_framework", 3.2) and judge.stability(A) == ("G", judge.PASS, "stability = unknown") and B["call"] == "degrades" and judge.stability(B)[1] == judge.FAIL
    assert "pH 2.2: unknown; the exact MOF was tested only under other conditions (test: pH 3.2; read: abstract)." in evidence.told(dict(A=A, B=B))
    fe = cleaned("2021[Fe][bpq]3[ASR]1"); assert [evidence.stable(fe, k, ["MIL-53(Fe)"], None)["call"] for k in "AB"] == ["unknown", "degrades"]


def test_a_test_beside_the_feed_is_named():
    """A paper that tested its framework from pH 3 to 11 says nothing about pH 2.2. The sentence for that feed names the test and does not claim that there is none."""
    c = cleaned(UIO); p = dict(doi="10.1/a", scope="same", pH=[3, 11], A=None, B="supported", note="n."); a = evidence.stable(c, "A", [], [p]); assert a["call"] == "unknown" and a["note"].startswith("No test of this framework that covers pH 2.2 was found; its paper reports one at pH 3 to 11 (10.1/a). Its class,")
    assert "its paper reports one in water (10.1/a)" in evidence.stable(c, "A", [], [p | dict(pH="water")])["note"] and evidence.stable(c, "B", [], [p])["call"] == "supported" and evidence.stable(c, "B", [], None)["note"].startswith("No test of this framework that covers pH 7 was found. Its class,")


def test_the_evidence_sentence_names_the_test():
    """What a framework was tested in stands beside the call, so that a reader sees whether the test resembles the feed."""
    q = lambda call, level, pH, access, note="n.": dict(call=call, evidence=level, pH_tested=pH, access=access, note=note); u = q("unknown", "none", None, None)
    assert evidence.told(dict(A=q("supported", "this_framework", [1, 14], "abstract"), B=q("supported", "same_series", "4 M NaOH", "full_text"))) == "pH 2.2: published evidence that it survives, for the exact MOF (test: pH 1 to 14; read: abstract). pH 7: published evidence that it survives, for the same framework family (test: 4 M NaOH; read: full text). n."
    assert evidence.told(dict(A=q("degrades", "this_framework", 4.5, None, "a."), B=u)) == "pH 2.2: published breakdown, for the exact MOF (test: pH 4.5). a. pH 7: unknown. n."


def test_the_order_with_dried_files_shows_what_a_missing_water_does():
    """Framework A stands with its water and passes dried too, where it has more room and looks drier. C's other file also holds water, and D's dried file passes at another pH, so neither gives a fair pair."""
    row = lambda i, room, dry, *others: dict(id=i, core=i[0], names=[], others=list(others), props={}, measured=None, room=room, pi=1.0, hbond=1.0, dry=dry, dry_eqeq=None); full = [row("A wet", 100.0, -3.0, "A dry"), row("B", 200.0, 1.0), row("C wet", 150.0, 0.0, "C wetter"), row("D wet", 120.0, 0.5, "D dry")]
    asked = []; at = lambda i: dict(cases=dict(A=dict(status="PASS" if i == "D dry" else "FAIL"), B=dict(status="PASS"))); names = [r["id"] for r in full] + ["A dry", "C wetter", "D dry"]
    s = SimpleNamespace(verdicts={i: at(i) for i in names}, held=lambda i, what=None: float("wet" in i), sibling=lambda i: ("x.cif", True), ranking=order.put([dict(r) for r in full]), properties=lambda ids, more: asked.append((ids, more)), rows=lambda pair: [row("A dry", 300.0, 5.0)] if pair == {"A": ["A dry"]} else None)
    (a, b), = main.Screen.without_water(s, full); assert asked == [(["A dry"], False)] and (a["id"], a["rank"], b["id"], b["rank"]) == ("A wet", 4, "A dry", 1) and full[0].get("rank") is None and [r["rank"] for r in s.ranking] == [1, 2, 3, 4]
    s.dried = [(a, b)]; s.warned = {"B": {"stripped_water": "x"}}; x = report.bound_water(s); assert "ranks from 4 to 4, 4 at the median. 1 of them have less room than when dried, and 1 attract water more strongly" in x and "1 of the first 100 frameworks" in x
    take = lambda name, low, room: dict(names=[name], ranked_by="measured HMF uptake", room=room, measured=dict(low_mg_g=low, high_mg_g=low + 3.0)); M = [take("X", 122.0, 37.4), take("Y", 46.0, 103.0), dict(ranked_by="unweighted tier")]; assert "1 of the 2 frameworks" in (t := report.lower_limit(SimpleNamespace(ranking=M))[0]) and "X (122 to 125 mg/g against 37)" in t and report.lower_limit(SimpleNamespace(ranking=M[1:])) == []
    s.dried = []; assert "No framework passes both" in report.bound_water(s); assert main.Screen.without_water(SimpleNamespace(verdicts=s.verdicts, held=lambda i, what=None: 0.0), full) == []


def test_the_crystal_with_its_water_stands_for_a_framework():
    """Coordinated water belongs to the crystal. One collection gives XOVPUU with the water on its copper and without it. The dry file comes first in the order of the files, and nothing else tells the two apart."""
    d = prov.ROOT / "dataset/litmof_db_ccdc"; f = dict(dry=clean.process((d / "BSR/neutral/XOVPUU.cif").read_bytes()), wet=clean.process((d / "FSR/neutral/XOVPUU.cif").read_bytes())); f["bald"] = dict(f["wet"], coordinated={"oxygen without hydrogens": 8}); f["oily"] = dict(f["wet"], coordinated={"dimethylformamide": 16})
    def go(*ids, more=None):
        s = SimpleNamespace(verdicts={i: dict(status="PASS", differs=None) for i in ids}, of={i: [dict(ref="XOVPUU", path=f"{'abcd'[k]}/{i}.cif")] for k, i in enumerate(ids)}, fact=lambda i: f[i], core=lambda i: "K", compound=lambda r: r, second=lambda i: None, made=lambda i: ("made", "", None), part=lambda i: None, order_of=lambda r: r["path"], fuller=lambda i: more)
        s.held = lambda i, what=None: main.Screen.held(s, i, what); s.sibling = lambda i: main.Screen.sibling(s, i); return s, main.Screen.best(s)["K"]
    assert f["wet"]["coordinated"] == {"water": 8} and not f["dry"]["coordinated"]; s, b = go("dry", "wet"); assert b == ["wet", "dry"] and s.sibling("dry") == ("b/wet.cif", True, None) and s.sibling("wet") is None
    s, b = go("dry", "wet", more="c/more.cif"); assert b == ["wet", "dry"] and s.sibling("wet") == ("c/more.cif", False, None)          # both have one doubt now, and the water decides
    assert go("dry", "bald", more="c/more.cif")[1] == ["dry", "bald"] and go("dry", "oily")[1] == ["dry", "oily"]          # oxygen without its hydrogens is no complete water, and an organic solvent counts as two doubts
    w = lambda i, sibling, label=None: warn.stripped(f[i], label, sibling); assert "has more ligands on its metals" in w("dry", ("x.cif", True)) and "holds more atoms" in w("dry", ("x.cif", False)) and "removed bound solvent" in w("dry", None, "bound solvent removed") and w("wet", ("x.cif", False)) is None and w("wet", None, "bound solvent removed") is None and w("dry", None) is None
    s.fuller = lambda i: None; s.verdicts["wet"] = dict(status="REVIEW", check="B"); assert s.sibling("dry") == ("b/wet.cif", True, "REVIEW at check B") and w("dry", s.sibling("dry")).endswith("b/wet.cif has more ligands on its metals (REVIEW at check B)")
    assert warn.stripped(dict(f["dry"], open_metals={}), None, ("x.cif", True)) == "x.cif has more ligands on its metals"          # the geometry alone does not show every bare metal


def test_a_pore_that_water_on_the_metals_closes_is_named():
    """MOF-14 opens 5.4 A with bare copper and 2.8 A with water on it."""
    w = pores.width(); on = dict(a={}, b={"water": 24}, c={"water": 6, "pyridine": 6}, d={"water": 3}); opening = dict(a=dict(limiting_A=5.41), b=dict(limiting_A=2.80), c=dict(limiting_A=1.9), d=dict(limiting_A=w + 0.3)); fits = dict(a=dict(fits=9), d=dict(fits=4))
    s = lambda *kin, **k: SimpleNamespace(fact=lambda i: dict(coordinated=on[i]), kin={"K": kin}, core=lambda i: "K", opening=opening, fits=k.get("fits", fits), place=lambda r: r, of={i: [f"x/{i}.cif"] for i in on}); go = lambda s, i="a": main.Screen.wet(s, i)
    assert go(s("a", "b", "c")) == (2.80, "x/b.cif") and go(s("a", "b", "d")) is None and go(s("a", "c")) is None and go(s("a", "b"), "b") is None and go(s("a", "b", "d", fits=dict(d=dict(fits=0)))) == (w + 0.3, "x/d.cif")          # c also holds pyridine; d lets HMF in, unless no placement fits
    assert "opens 2.80 A, less than the 4.14 A that HMF needs (x/b.cif)" in warn.warnings(cleaned(HKUST), {}, wet=(2.80, "x/b.cif"))["closed_by_water"] and "no room for HMF (x/d.cif)" in warn.warnings(cleaned(HKUST), {}, wet=(w + 0.3, "x/d.cif"))["closed_by_water"]
    assert "closed_by_water" not in warn.warnings(cleaned(HKUST), {})


def test_a_ligand_that_a_collection_took_off_does_not_make_another_framework():
    row = lambda ref, name, label="": dict(ref=ref, name=name, label=label, path=name); C = dict(bare="K", whole="D", parent="P", amine="A", other="E"); f = lambda s: dict(formula=s); go = lambda *F: evidence.versions([(i, r, f(s)) for i, r, s in F], C.get)
    cut, kept = ("bare", row("ABCDEF", "x_ASR_pacman.cif"), "C24H13Ni3O13"), ("whole", row("ABCDEF", "x_FSR_pacman.cif"), "C42H25N6Ni3O13")
    up, more = go(cut, kept); assert up == {"K": "D"} and more == {("ABCDEF", "K"): kept[1]}
    series = [("parent", row("GHIJKL", "b.cif", "neutral;bound solvent removed"), "C8H2O6Zn2"), ("amine", row("GHIJKL", "c.cif", "neutral;free solvent removed"), "C18H26N4O6Zn2")]
    up, more = go(*series, ("parent", row("MNOPQR", "d.cif", "neutral;free solvent removed"), "C8H2O6Zn2")); assert up == {} and set(more) == {("GHIJKL", "P")}          # the parent was made without an amine as well
    assert go(*series, ("parent", row("MNOPQR", "d.cif", "neutral;bound solvent removed"), "C8H2O6Zn2"))[0] == {"P": "A"}          # that crystal may have lost its ligand, too
    up, _ = go(cut, kept, ("bare", row("STUVWX", "y_ASR_pacman.cif"), "C24H13Ni3O13"), ("other", row("STUVWX", "y_FSR_pacman.cif"), "C39H28N3Ni3O13")); assert up == {"K": "D"}          # two ligands on one core stay two frameworks
    assert go(cut, ("whole", row("ABCDEF", "z.cif", "metal replaced by computer"), "C42H25N6Ni3O13")) == ({}, {}) and evidence.size(f("C24H13Ni3O13")) == 40 / 3
    assert [evidence.strips(row("", n, l)) for n, l in (("2019[Cu][nan]3[ASR]1.cif", ""), ("x_ASR_pacman.cif", None), ("x_FSR_pacman.cif", None), ("x.cif", "neutral;bound solvent removed"), ("x.cif", "neutral;free solvent removed"), ("BASRIT.cif", ""))] == [True, True, False, True, False, False]


def test_layers_stacked_in_another_way_are_the_same_framework():
    """A crystal whose smallest cell holds two layers, and the same one after its water was taken out, when one layer is enough."""
    a, b = (clean.process((prov.ROOT / f"dataset/litmof_db_ccdc/{d}/neutral/FAKKIO.cif").read_bytes()) for d in ("FSR", "BSR")); x, y = (nets.framework(c["calc"] or c["cif"]) for c in (a, b)); assert a["rank"] == b["rank"] == 2 and (x["nets"], y["nets"]) == (2, 1)
    assert evidence.loose(a) == evidence.loose(b) and (x["core"], x["net"]) == (y["core"], y["net"]) and [evidence.count(dict(rank=r), 2) for r in (0, 1, 2, 3)] == [1, 1, 1, 2]


def test_carbon_dioxide_in_the_pores_is_no_anion():
    """The first cleaning counts it as a carboxylate. A formate that lacks its hydrogen is bent and stays."""
    flat, bent = [("C", (0, 0, 0)), ("O", (1.16, 0, 0)), ("O", (-1.16, 0, 0))], [("C", (0, 0, 0)), ("O", (1.05, 0.65, 0)), ("O", (-1.05, 0.65, 0))]
    first = proc(plus(MIL, flat)); assert "counterions" in first["flags"] and ions.doubtful(first) and not ions.doubtful(cleaned(MIL))
    a, b = (ions.process(cif(plus(MIL, m)).encode()) for m in (flat, bent)); assert a["n"] == len(atoms(MIL)) and a["charge"]["verdict"] == "balanced" and "counterions" not in a["flags"] and b["n"] == a["n"] + 3 and "counterions" in b["flags"]
    f = pores.load(cif(atoms(UIO))); assert not any(ions.straight(f, c) for c in f.fragments)


def test_bound_solvent_and_gas_do_not_make_another_framework(screen):
    """A crystal as it was measured, and the same one from which the collection took the bound molecules."""
    at = lambda folder, ref: clean.process((prov.ROOT / f"dataset/litmof_db_ccdc/{folder}/neutral/{ref}.cif").read_bytes()); text = lambda c: c["calc"] or c["cif"]; who = lambda r: (r["core"], r["nets"], r["net"])
    for ref, what in (("MORTUJ", "dimethylformamide"), ("SUHHAH", "nitrogen")):
        a, b = at("FSR", ref), at("BSR", ref); r, bare = ends.look(text(a)), nets.framework(text(b)); assert set(r["on_metals"]) == {what} and who(r["net"]) == who(bare) != who(nets.framework(text(a)))
        assert a["charge"]["verdict"] == "undetermined" and r["charge"]["verdict"] == b["charge"]["verdict"] == "balanced" and ends.look(text(b)) == {}
    assert ends.look(cif(atoms(HKUST))) == {} and balance.linker is ends.LINKER and clean.terminal is ends.TERMINAL          # the old rules are back
    z = lambda s: sum(atomic_numbers[e] * int(n or 1) for e, n in re.findall(r"([A-Z][a-z]?)(\d*)", s)); assert all(z(s) % 2 == 0 for s in ends.NEUTRAL)          # neutral molecules pair their electrons
    turn = lambda p, d, t: tuple(np.add(p, around(t, d))); c, o, n = (0.0, 0.0, 0.0), around(0, 1.24), around(120, 1.33); ring = [around(60 * k, 1.39) for k in range(6)]
    f = Graph(Atoms("COZnNCC", positions=[c, o, turn(o, 2.0, 40), n, turn(n, 1.46, 60), turn(n, 1.46, 180)], cell=[15] * 3, pbc=True)); g = Graph(Atoms("NC5OZn", positions=[*ring, around(0, 2.72), turn(around(0, 2.72), 2.0, 60)], cell=[15] * 3, pbc=True))
    assert [ends.named(f, x) for x in f.fragments] == ["dimethylformamide"] and [ends.linker(f, x) for x in f.fragments] == [None] and [ends.named(g, x) for x in g.fragments] == [None]          # without its hydrogens it still has a name but no sure charge; pyridine N-oxide is a ligand
    s = screen; s.read(s.files); s.group(s.files); i = next(i for i in s.of if i[0] == "S"); old, h = s.facts[s.sha_of[i]], main.do_ends
    try:
        s.facts[s.sha_of[i]] = old | dict(charge=dict(verdict="undetermined", undetermined_fragments=2), coordinated={"water": 1}, cells=4, core="old"); s.st.put("ends", [(i, s.key["ends"], dict(on_metals={"dimethylformamide": 1}, charge=dict(verdict="balanced", metal_charge_required=2, reachable=[1, 3], bare_oxygens=0), net=dict(core="new", nets=2, net="n")))])
        s.ends(); c = s.fact(i); assert c["coordinated"] == {"water": 1, "dimethylformamide": 4} and c["charge"] == dict(verdict="balanced", metal_charge_required=8, reachable=[4, 12], bare_oxygens=0) and evidence.loose(c) == ("new", 2) and s.free[i]["net"] == "n"
        s.ends(); assert s.free[i]["net"] == "n" and s.fact(i) == c          # a second round, as after the pilot, changes nothing
    finally: s.facts[s.sha_of[i]] = old; s.free.clear()


def test_metal_charges_that_are_hardly_ever_met_are_named():
    say = lambda lacks, verdict="balanced", **m: warn.states(dict(metals=m, charge=dict(verdict=verdict, metal_charge_required=1, lacks=lacks)))
    assert say(None, Ni=6) is None and "Ni above +2" in say("cations", Ni=6) and "a loose cation is probably missing" in say("cations", Cu=1) and "hydrogens on the oxygens" in say("hydrogens", Co=3) and say("loose cations", verdict="protons_missing", Zr=1) is None
    assert "V below +3" in say("anions", V=18) and "-0.255 V for V, 10.1063/1.555839" in say("hydroxide", V=18) and "Cr below +3" in say("anions", Cr=1, Cu=1) and "Cu" not in say("anions", Cr=1, Cu=1)
    assert "Zr below +4" in say("hydroxide", Zr=6) and "hydroxide on its metals" in say("hydroxide", Zr=6) and "a loose anion such as nitrate" in say("anions", In=3)
    c = cleaned(HKUST); assert "charge" not in warn.warnings(c, {}) and "Cu above +2" in warn.warnings(dict(c, charge=dict(c["charge"], lacks="cations")), {})["charge"]


def test_another_crystal_of_the_framework_can_prove_that_it_was_made(screen):
    s = screen; s.read(s.files); s.group(s.files); s.evidence(); i, j = [k for k in s.of if k[0] == "S"][:2]; old = dict(s.of), s.net, s.refs
    try:
        s.net = {k: dict(core="a", nets=1, net="b") for k in (i, j)}; s.refs = {}; s.of[i] = [dict(s.of[i][0], made="unknown", evidence="no paper", doi=None)]; s.of[j] = [dict(s.of[j][0], made="made", evidence="The crystal structure was reported in 10.1/y.", doi="10.1/y")]
        s.merge(); m = s.made(i); assert m[0] == "made" and "10.1/y" in m[1] and "no paper" in m[1] and m[2] is None
        s.of[j][0]["made"] = "hypothetical"; s.merge(); assert s.made(i)[0] == "unknown"
    finally: s.of.clear(); s.of.update(old[0]); s.net, s.refs = old[1], old[2]; s.alias, s.reported = {}, {}; s.evidence()


def test_polymorphs_are_different_frameworks():
    """Each pair has the same bonds around every atom and another topology: NU-1000's net and NU-901's, UiO-66's and a hexagonal one, diamond and quartz."""
    for a, b in (("2019[Zr][csq]3[ASR]1", "2020[Zr][scu]3[ASR]1"), (UIO, "2020[Zr][hex]3[ASR]1"), ("2020[Zn][dia]3[ASR]1", "2020[Zn][qtz]3[ASR]1")): x, y = net(a), net(b); assert (x["core"], x["nets"]) == (y["core"], y["nets"]) and x["net"] != y["net"]


def test_the_net_has_its_known_coordination_sequence_in_any_cell():
    z = net(ZIF); assert z["sequence"][1:12:2] == [4, 10, 20, 34, 52, 74] and net("2020[Zn][dia]3[ASR]1")["sequence"][1:10:2] == [4, 12, 24, 42, 64]          # sodalite 2n^2 + 2; diamond, 10.1107/S0108767396007519
    a = atoms(ZIF); b = a.repeat((2, 1, 1)); b.positions += (0.7, 1.9, 0.3); b.wrap(); b = b[np.random.default_rng(1).permutation(len(b))]; assert {k: v for k, v in nets.framework(cif(b)).items()} == z
    assert nets.framework(cif(plus(UIO, METHANOL))) == net(UIO)                                       # a guest changes nothing


def test_nets_with_the_same_sequence_are_told_apart():
    """The zeolites LTA and RHO share every number of their coordination sequence; the shortest paths differ."""
    from ase.neighborlist import neighbor_list
    from ase.spacegroup import crystal
    def points(xyz, group, a):
        c = crystal(["Si"], [xyz], spacegroup=group, cellpar=[a, a, a, 90, 90, 90]); L = [{} for _ in range(len(c))]
        for p, q, s in zip(*neighbor_list("ijS", c, 3.6)): L[p][int(q), tuple(map(int, s))] = 1
        assert all(len(x) == 4 for x in L); return nets.shells(["Si"] * len(c), L, 1, 10)[0]
    a, b = points((0, 0.1823, 0.3684), 221, 11.919), points((0.25, 0.1014, 0.3986), 229, 14.919); assert a[0] == b[0] == (4, 9, 17, 28, 42, 60, 81, 105, 132, 162) and a[1] != b[1]


def test_every_measured_framework_has_a_checked_reference_or_a_reason():
    refs = named(); tested = order.measured(); why = settings.cfg()["no_reference"]; assert set(tested) == {n for n in tested if n in refs} | set(why) and not set(why) & set(refs) and all(len(w) > 40 for w in why.values())
    assert len({r["core"] for r in refs.values()}) == len(refs) and all(None not in r["core"] for r in refs.values())          # no two names for one framework
    assert refs["MAF-5"]["loose"] == refs["MAF-6"]["loose"] and refs["MAF-5"]["elements"] == refs["MAF-6"]["elements"] == {"C", "N", "Zn"}          # the same bonds, told apart by the net alone
    f, N = evidence.flexible(refs), {"ZIF-8", "UiO-66", "ZIF-90", "MIL-53(Al)", "CAU-13(Al)", "ZIF-67", "Zn2(chdc)2(dabco)", "Zn(bpy) with 2,5-bis(2-nitrobenzyloxy)terephthalate"}; assert {f[refs[n]["core"]]["name"] for n in N} == N == {x["name"] for x in f.values()} and all(x["doi"].startswith("10.") and len(x["evidence"]) > 60 for x in f.values())


def test_class_that_usually_survives_is_no_evidence():
    f = dict(cleaned(UIO)); s = evidence.stable(f, "A", [], None); assert s["call"] == "unknown" and s["evidence"] == "none" and "pointer" in s["note"] and "stability = unknown" == judge.stability(s)[2]


def test_hydrogen_free_crystals_go_through_zeo():
    a = atoms(MIL); a = a[[k for k, s in enumerate(a.get_chemical_symbols()) if s != "H"]]; a.info.clear(); t = db.cif_text(a); assert " H " in pores.hide(t) and pores.diameters(t, "S4")["limiting_A"] > 0


def test_frameworks_without_room_come_last():
    R = some(20); R[4]["room"], R[4]["pi"], R[4]["dry"] = 0.0, 1e3, 1e3; o = order.put(R); assert o[-1]["id"] == "S004" and o[-1]["ranked_by"].startswith("last") and o[-1]["tier"] == 1 + max(r["tier"] for r in o[:-1])


def test_uma_is_capped_and_running_out_of_memory_is_no_failure(monkeypatch):
    import os
    seen = {}
    def fake(*a, **k): seen.update({q: os.environ.get(q) for q in ("PYTORCH_MPS_HIGH_WATERMARK_RATIO", "PYTORCH_MPS_LOW_WATERMARK_RATIO")}); raise RuntimeError("MPS backend out of memory (MPS allocated: 10 GiB)")
    monkeypatch.setattr(heavy.ml, "uma", fake)
    with pytest.raises(heavy.NotPossible, match="graphics memory"): heavy.uma(["C"] * 9, None, None)
    assert seen == {"PYTORCH_MPS_HIGH_WATERMARK_RATIO": "0.6", "PYTORCH_MPS_LOW_WATERMARK_RATIO": "0.3"}
    monkeypatch.setattr(heavy.ml, "uma", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("something else")))
    with pytest.raises(RuntimeError, match="something else"): heavy.uma([], None, None)


def test_a_framework_whose_uptake_was_measured_was_made(screen):
    s = screen; s.read(s.files); s.group(s.files); s.evidence(); i = next(k for k in s.of if k[0] == "S"); core = ("a", 1, "b"); s.net[i] = dict(core="a", nets=1, net="b"); names, tested = s.names, s.tested
    try:
        s.names, s.tested = {core: ["X"]}, {"X": dict(doi="10.1/x", not_ranked_because=None)}; m = s.made(i); assert m[0] == "made" and (all(r["made"] != "made" for r in s.of[i]) <= ("10.1/x" in m[1]))
        s.tested = {"X": dict(doi="10.1/x", not_ranked_because=order.MODIFIED)}; assert s.made(i)[0] == next((r["made"] for w in ("made", "hypothetical") for r in s.of[i] if r["made"] == w), "unknown")
    finally: s.names, s.tested = names, tested


def test_keys_are_the_same_in_every_process():
    import subprocess, sys
    code = "import sys, json; sys.path.insert(0, 'src'); from types import SimpleNamespace as N; from hmfscreen.screen import main, heavy, gate, baseline; k = main.keys(); print(json.dumps([k, {'_'.join(a): b for a, b in heavy.keys(N(key=k)).items()}, gate.state(N(key=k, files=[])), baseline.diameters_key()], sort_keys=True))"
    a, b = (subprocess.run([sys.executable, "-c", code], cwd=prov.ROOT, capture_output=True, text=True) for _ in range(2)); assert a.returncode == 0, a.stderr[-500:]
    assert a.stdout == b.stdout
    with pytest.raises(TypeError): settings.key(object())


def test_the_statement_on_simulation_follows_the_record(monkeypatch):
    f = lambda ok, d: dict(within_tolerance=ok, converged=True, log10_simulated_over_measured=d); r = lambda a, b: dict(validated=a[0] and b[0], frameworks={"ZIF-8": f(*a), "NU-1000": f(*b)}); had = {}
    def load(p):
        if "r" not in had: raise FileNotFoundError(p)
        return had["r"]
    monkeypatch.setattr(heavy.prov, "load", load); assert "has not been run" in heavy.simulation()
    had["r"] = r((True, 0.2), (False, -1.0)); assert "passes on ZIF-8 and fails on NU-1000, where HMF binds 10 times too strongly" in heavy.no_gcmc()
    had["r"] = r((True, 0.2), (True, -0.3)); assert "right concentration range in both frameworks, for HMF alone" in heavy.simulation()


def test_openings_are_measured_again_with_normal_hydrogens(monkeypatch):
    import random; from types import SimpleNamespace as N; w = pores.width(); got = {"a": dict(limiting_A=w - 0.1), "b": dict(limiting_A=w + 0.1), "c": dict(not_assessed="x")}; at = dict(a=w, b=w + 0.29, c=w + 0.1, d=w + 0.31, e=w - 0.01)
    s = N(ranking=[dict(id=i) for i in at], opening={i: dict(limiting_A=v) for i, v in at.items()}, st=N(all=lambda stage, only: [(k, v) for k, v in got.items() if k in only]), db="", workers=1, limits=dict(zeo_s=1)); monkeypatch.setattr(gate.store, "compute", lambda *a, **k: None)
    a, n, L = gate.hydrogens(s, 10, random.Random(0)); assert (a, n, L) == (3, 2, ["a"])
    t = report.short_bonds(dict(passing_by_less_than_0_3_A=2355, measured_with_normal_hydrogens=300, narrower_than_HMF_then=["x"] * 83)); assert "2,355 ranked frameworks pass by less than 0.3 A. Of 300 random ones, 83 would be narrower" in t and "about 650 of all ranked frameworks" in t


def test_duplicates_near_a_limit_are_measured_on_their_own(monkeypatch):
    import random; from types import SimpleNamespace as N; w = pores.width(); own = {"b": dict(limiting_A=w - 0.01), "c": dict(limiting_A=w + 0.2), "d": dict(not_assessed="x")}; seen = []
    s = N(rep=dict(h1="a", h2="a", h3="a", h4="a", h5="Ux"), facts=dict(h1=dict(cid="a"), h2=dict(cid="b"), h3=dict(cid="c"), h4=dict(cid="d"), h5={}), opening=dict(a=dict(accuracy="full", verdict="pass")), st=N(all=lambda stage, only: [(k, v) for k, v in own.items() if k in only]), db="", workers=1, limits=dict(zeo_s=1))
    monkeypatch.setattr(gate.store, "compute", lambda st, stage, jobs, *a, **k: seen.extend(i for i, _ in jobs)); n, L = gate.twins(s, 10, random.Random(0)); assert sorted(seen) == ["b", "c", "d"] and n == 2 and L == [("b", "a", "pass", "review")]
    say = report.shared(dict(duplicates_measured_alone=n, duplicates_with_another_verdict_alone=L)); assert "Of 2 random ones" in say and "1 would have got another verdict on their own (1 review instead of pass)" in say; s.opening["a"]["accuracy"] = "quick"; assert gate.twins(s, 10, random.Random(0)) == (0, [])


def test_chemistry_is_told_from_adsorption():
    b = lambda s, x: dict(symbols=["Zr", "O", *s], n_host=2, xyz=[[0, 0, 0], [2.1, 0, 0], *x], cell=[30, 30, 30, 90, 90, 90])
    assert heavy.touching(b(["O", "C"], [[0, 2.3, 0], [0, 3.5, 0.4]])).startswith("O bound to Zr, 2.30 A") and "proton shared" in heavy.touching(b(["H", "O"], [[3.4, 0, 0], [4.5, 0, 0]])) and heavy.touching(b(["H", "O"], [[3.9, 0, 0], [4.9, 0, 0]])) is None
    assert heavy.touching(dict(not_assessed="x")) is None and "bound to Zr" in heavy.touching(b(["O"], [[0, 27.8, 0]]))          # through the cell's edge


@pytest.mark.parametrize("text, found, absent", [
    ("The framework is stable in water and in aqueous solutions with pH values ranging from 2 to 12.", ["stable in water", "pH 2 to 12"], ["unstable", "acid"]),
    ("It decomposes within an hour in water.", ["unstable in water"], ["stable in boiling"]),
    ("Methyl groups shield the clusters from degradation by water, even in boiling water.", ["stable in boiling water"], ["unstable"]),
    ("Highly stable in water, HCl aqueous solution (pH = 1), and NaOH aqueous solution (pH = 10).", ["stable in water", "acid mentioned", "pH 1", "pH 10"], ["pH 1 to"]),
    ("Both demonstrate excellent tolerance toward water, acid and base.", ["stable in water", "acid mentioned"], ["unstable"]),
    ("It takes up 20 wt% of CO2 at 273 K.", [], ["stable", "pH"]),
    ("Engineering micromechanics of soft porous crystals for negative gas adsorption.", ["changes of its shape mentioned"], ["stable"]),
    ("A copper framework built from a flexible ligand.", [], ["shape"])])
def test_what_an_abstract_mentions(text, found, absent):
    h = papers.hints(text) or ""; assert all(f in h.split("; ") for f in found) and not any(a in x and x not in found for x in h.split("; ") for a in absent), h


def test_abstracts_come_from_the_cache_and_a_silent_service_stops_nothing(tmp_path, monkeypatch):
    """Only DOIs are sent, a service that fails leaves the pointer empty, and nothing here can become evidence."""
    monkeypatch.setattr(papers, "CACHE", tmp_path / "a.json"); monkeypatch.setattr(papers.abstracts, "OUT", tmp_path / "none.json"); sent = []
    def post(tool, **kw): sent.append(kw); raise OSError("no network")
    monkeypatch.setattr(papers.abstracts, "post", post); assert papers.fetch(["10.1/A"]) == {} and [k["term"] for k in sent] == ['"10.1/a"[AID]']
    prov.write_json(tmp_path / "a.json", {"10.1/a": dict(title="A framework", abstract="It is stable in water.", source="PubMed"), "10.1/b": dict(abstract=None, source=None, asked_openalex=True)}); sent.clear(); papers.fetch(["10.1/A", "10.1/b"]); assert not sent
    p = papers.pointers(["10.1/A", "10.1/b", None]); assert list(p) == ["10.1/A"] and "stable in water" in p["10.1/A"] and "not read" in p["10.1/A"]
    import inspect; assert "papers" not in inspect.getsource(judge) and "pointers" not in inspect.getsource(evidence)
