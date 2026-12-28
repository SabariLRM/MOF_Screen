"""The feed at its two pH values and the four molecules in it.

The molecules are PubChem's 3D records, kept as downloaded in data/pubchem/3d. Each is accepted only if the InChIKey that RDKit
works out from the record's atoms and bonds equals the one from the brief's SMILES and the one PubChem states. The shapes
the calculations use are checked the same way, from their coordinates alone. The original config/operating.yaml is only read.
"""
from __future__ import annotations
import json, os, urllib.request
from pathlib import Path
import numpy as np, yaml
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem, Descriptors, rdDetermineBonds, rdMolAlign
from .. import guests, prov, target
from ..framework import RVDW
from .settings import CASES

MOLECULES = dict(HMF=(237332, "O=Cc1ccc(CO)o1"), levulinic_acid=(11579, "CC(=O)CCC(=O)O"), formic_acid=(284, "OC=O"), water=(962, "O"))
ION = dict(levulinic_acid="levulinate", formic_acid="formate")
RAW = prov.ROOT / "data/pubchem/3d"; URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/"
SEED, EMBED, ALIKE = 20261228, 60, 0.3          # conformers: ETKDGv3 seed, embeddings, heavy-atom RMSD in A below which two count as one


def fetched(name, url) -> dict:
    """A PubChem answer, downloaded once and read from the kept copy afterwards."""
    p = RAW / name
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(url, timeout=40) as r: p.write_bytes(r.read())
    return json.loads(p.read_text())


def pubchem(cid) -> Chem.Mol:
    """PubChem's computed 3D structure, with its own atoms, bonds and coordinates."""
    c = fetched(f"CID_{cid}.json", f"{URL}{cid}/record/JSON?record_type=3d")["PC_Compounds"][0]; m = Chem.RWMol(); q = c["coords"][0]["conformers"][0]
    for z in c["atoms"]["element"]: m.AddAtom(Chem.Atom(z))
    for a, b, o in zip(c["bonds"]["aid1"], c["bonds"]["aid2"], c["bonds"]["order"]): m.AddBond(a - 1, b - 1, {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}[o])
    k = Chem.Conformer(m.GetNumAtoms())
    for i, p in enumerate(zip(q["x"], q["y"], q["z"])): k.SetAtomPosition(i, [float(v) for v in p])
    m = m.GetMol(); m.AddConformer(k); Chem.SanitizeMol(m); return m


def perceived(symbols, xyz) -> str:
    """InChIKey of a set of coordinates, with the bonds worked out from the distances."""
    m = Chem.MolFromXYZBlock(f"{len(symbols)}\n\n" + "\n".join(f"{s} {x:.6f} {y:.6f} {z:.6f}" for s, (x, y, z) in zip(symbols, xyz))); rdDetermineBonds.DetermineBonds(m, charge=0); return Chem.MolToInchiKey(Chem.RemoveHs(m) if len(symbols) > 3 else m)


def used(name) -> list:
    """The shapes of a molecule that the calculations place: (where they come from, symbols, coordinates)."""
    out = [(f"results/guests.json, shape {k + 1}", (g := guests.model(name, k))["symbols"], np.array(g["xyz"], float)) for k in range(3)] if name in ("HMF", "levulinic_acid") else []
    if name == "HMF": t = prov.load("results/target.json"); out += [(f"results/target.json, conformer {k + 1}", t["geometry"]["symbols"], np.array(c["xyz"], float)) for k, c in enumerate(t["conformers"])]
    return out


def verify() -> dict:
    """What was checked about each molecule, and whether it may be used."""
    said = {p["CID"]: p for p in fetched("identity.json", f"{URL}{','.join(str(c) for c, _ in MOLECULES.values())}/property/InChIKey,InChI,SMILES,MolecularFormula,IUPACName/JSON")["PropertyTable"]["Properties"]}; out = {}
    for n, (cid, smiles) in MOLECULES.items():
        try:
            m = pubchem(cid); a, b, c = said[cid]["InChIKey"], Chem.MolToInchiKey(m), Chem.MolToInchiKey(Chem.MolFromSmiles(smiles)); wrong = [w for w, s, x in used(n) if perceived(s, x) != c]
            out[n] = dict(pubchem_cid=cid, smiles_of_the_brief=smiles, iupac_name=said[cid]["IUPACName"], formula=said[cid]["MolecularFormula"], inchikey_pubchem=a, inchikey_rdkit_from_3d_record=b, inchikey_rdkit_from_smiles=c, verified=a == b == c and not wrong, shapes_used=[w for w, _, _ in used(n)], shapes_that_are_another_molecule=wrong, source=f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}", record=f"data/pubchem/3d/CID_{cid}.json", record_sha256=prov.sha256(RAW / f"CID_{cid}.json"))
        except Exception as e: out[n] = dict(pubchem_cid=cid, smiles_of_the_brief=smiles, verified=False, reason=f"{type(e).__name__}: {str(e)[:200]}")
    return out


def shapes(name) -> tuple:
    """PubChem's structure first, then others that differ from it and from each other: (molecule with all conformers, energies in kcal/mol by MMFF94 relative to the lowest)."""
    m = pubchem(MOLECULES[name][0]); q = Chem.Mol(m)
    if name in ("water", "formic_acid"): return m, [0.0]          # kept as PubChem has them
    p = AllChem.ETKDGv3(); p.randomSeed = SEED; AllChem.EmbedMultipleConfs(q, EMBED, p); E = [e for _, e in AllChem.MMFFOptimizeMoleculeConfs(q, maxIters=5000)]; heavy = Chem.RemoveHs(q); first = Chem.RemoveHs(m); keep = []
    for k in np.argsort(E):
        k = int(k); x = Chem.Mol(heavy, confId=k)
        if rdMolAlign.GetBestRMS(Chem.Mol(first), x) > ALIKE and all(rdMolAlign.GetBestRMS(Chem.Mol(heavy, confId=j), x) > ALIKE for j in keep): keep.append(k)
    for k in keep: c = Chem.Conformer(q.GetConformer(k)); m.AddConformer(c, assignId=True)
    P = AllChem.MMFFGetMoleculeProperties(m); e = [AllChem.MMFFGetMoleculeForceField(m, P, confId=c.GetId()).CalcEnergy() for c in m.GetConformers()]; return m, [float(v - min(e)) for v in e]


# ---- the two operating cases
def ionised(pKa, pH) -> float: return 1 / (1 + 10 ** (pKa - pH))


def case(k) -> dict:
    """One operating case with everything worked out. Only what neutralisation needs differs between the two."""
    o = prov.cfg("operating"); g = o["feed"]["concentrations_g_per_L"]; acid = {n: v["value"] for n, v in o["pKa"].items()}; mw = {n: Descriptors.MolWt(Chem.MolFromSmiles(s)) for n, (_, s) in MOLECULES.items()} | dict(glucose=180.156); M = {n: v / mw[n] for n, v in g.items()}
    s = o["scenarios"][CASES[k]]; computed = s["pH"] == "computed"; pH = target.feed_pH({n: M[n] for n in acid}, acid) if computed else s["pH"]; a = {n: ionised(p, pH) for n, p in acid.items()}
    sp = {n: M[n] * (1 - a.get(n, 0.0)) for n in M} | {ION[n]: M[n] * a[n] for n in acid}; base = sum(M[n] * a[n] for n in acid) + 1e-14 / 10 ** -pH - 10 ** -pH
    return dict(case=CASES[k], description=s["description"], pH=round(float(pH), 3), pH_from="charge balance of the feed's two acids in water" if computed else f"the published neutralised feed, {s['pH_source_doi']}", temperature_K=o["feed"]["temperature_K"], feed_source_doi=o["feed"]["source_doi"], concentrations_g_per_L=dict(g), concentrations_mol_per_L={n: round(v, 5) for n, v in M.items()},
                pKa={n: dict(v) for n, v in o["pKa"].items()}, fraction_ionised={n: round(v, 5) for n, v in a.items()}, species_mol_per_L={n: round(v, 6) for n, v in sp.items()}, strong_base_needed_mol_per_L=0.0 if computed else round(base, 4),
                speciation_model="each acid gives up one proton; Henderson-Hasselbalch with activity coefficients of 1. HMF, an alcohol and aldehyde on a furan ring, and glucose are taken as neutral at both pH values", not_given_by_the_source=["ionic strength", "salts", "which base neutralises the feed"])


def write(out) -> dict:
    """Molecules and resolved cases of a run. Returns the verification of each molecule."""
    RDLogger.DisableLog("rdApp.*"); out = Path(out); d = out / "molecules"; d.mkdir(parents=True, exist_ok=True); V = verify(); r = np.array([RVDW[s] for s in prov.load("results/target.json")["geometry"]["symbols"]])
    for n, v in V.items():
        if not v["verified"]: continue
        m, e = shapes(n); w = Chem.SDWriter(str(d / f"{n}_conformers.sdf"))
        for k, c in enumerate(m.GetConformers()): m.SetProp("_Name", f"{n} {'PubChem 3D structure, as downloaded' if k == 0 else f'conformer {k}'}"); m.SetProp("MMFF94_kcal_mol", f"{e[k]:.2f}"); w.write(m, confId=c.GetId())
        w.close(); (d / f"{n}_pubchem.sdf").write_text(Chem.MolToMolBlock(m, confId=0)); v["conformers"] = dict(count=m.GetNumConformers(), first="PubChem's 3D structure, unchanged", method=f"RDKit {rdBase.rdkitVersion}: ETKDGv3, {EMBED} embeddings, seed {SEED}, MMFF94; one kept of any two closer than {ALIKE} A (heavy atoms)" if m.GetNumConformers() > 1 else "one shape", mmff94_kcal_mol=[round(x, 2) for x in e])
        if n == "HMF":
            w0 = target.envelope(m.GetConformer(0).GetPositions(), np.array([RVDW[a.GetSymbol()] for a in m.GetAtoms()])); ref = Chem.RemoveHs(m); near = []
            for _, s, x in used("HMF")[3:]: q = Chem.MolFromXYZBlock(f"{len(s)}\n\n" + "\n".join(f"{a} {b[0]:.6f} {b[1]:.6f} {b[2]:.6f}" for a, b in zip(s, x))); rdDetermineBonds.DetermineBonds(q, charge=0); near.append(round(rdMolAlign.GetBestRMS(Chem.Mol(ref, confId=0), Chem.RemoveHs(q)), 3))
            v["narrowest_width_of_pubchem_structure_A"] = round(w0["min_vdw_width_A"], 4); v["rmsd_of_used_shapes_to_pubchem_A"] = near
    C = {k: case(k) for k in CASES}; prov.write_json(d / "molecules.json", V)
    for k, c in C.items(): p = out / f"operating_{'pH_2.2' if k == 'A' else 'pH_7'}.yaml"; t = p.with_suffix(".part"); t.write_text(f"# {c['case']}, resolved from config/operating.yaml for this run. The original file is not changed.\n" + yaml.safe_dump(c, sort_keys=False, allow_unicode=True, width=150)); os.replace(t, p)
    return V
