"""Guest models: MMFF94 geometry, HF/6-31G* electrostatic-potential charges, GAFF Lennard-Jones."""
from __future__ import annotations
import json
import numpy as np
from rdkit import Chem
from . import prov, raspa, target
from .channels import fib

NAMES = {"HMF": (237332, "hmf.json"), "levulinic_acid": (11579, "levulinic.json"), "formic_acid": (284, "formic.json")}


def gaff_types(mol) -> list[str]:
    """GAFF atom types for C/H/O molecules without rings other than furan."""
    ew = lambda c: sum(n.GetSymbol() in "ON" for n in c.GetNeighbors())
    out = []
    for a in mol.GetAtoms():
        s, nb = a.GetSymbol(), a.GetNeighbors()
        if s == "C":
            dO = any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(a).GetSymbol() == "O" for b in a.GetBonds())
            out.append("cc" if a.GetIsAromatic() else "c" if dO else "c3")
        elif s == "O":
            out.append("oh" if any(n.GetSymbol() == "H" for n in nb) else "os" if len(nb) == 2 else "o")
        elif s == "H":
            p = nb[0]; e = ew(p)
            out.append("ho" if p.GetSymbol() == "O" else "ha" if p.GetIsAromatic() else
                       ("h4" if e == 1 else "h5") if p.GetHybridization() == Chem.HybridizationType.SP2 else
                       "h1" if e else "hc")
        else: raise ValueError(s)
    return out


def esp_charges(sym, xyz, groups):
    """Least-squares fit to the HF/6-31G* potential on Merz-Kollman shells, total charge 0."""
    from pyscf import gto, scf, df
    from .framework import RVDW
    m = gto.M(atom=[(s, tuple(x)) for s, x in zip(sym, xyz)], basis="6-31g*", verbose=0)
    mf = scf.RHF(m); mf.kernel()
    if not mf.converged: raise RuntimeError("SCF not converged")
    r = np.array([RVDW[s] for s in sym]); pts = []
    for k in (1.4, 1.6, 1.8, 2.0):
        for i in range(len(sym)):
            p = xyz[i] + k * r[i] * fib(200)
            pts.append(p[(np.linalg.norm(p[:, None] - xyz[None], axis=2) >= k * r[None] - 1e-9).all(1)])
    P = np.vstack(pts) / 0.529177210903; R = m.atom_coords(); Z = m.atom_charges()
    V = sum(z / np.linalg.norm(P - c, axis=1) for z, c in zip(Z, R))
    D = mf.make_rdm1()
    V -= np.einsum("pij,ij->p", df.incore.aux_e2(m, gto.fakemol_for_charges(P), "int3c2e").transpose(2, 0, 1), D)
    A = 1 / np.linalg.norm(P[:, None] - R[None], axis=2)
    G = np.zeros((len(sym), len(groups)));
    for g, ids in enumerate(groups): G[ids, g] = 1
    B = A @ G; n = B.shape[1]; w = G.sum(0)
    K = np.block([[B.T @ B, w[:, None]], [w[None], np.zeros((1, 1))]])
    q = np.linalg.solve(K, np.r_[B.T @ V, 0.0])[:n]
    fit = float(np.sqrt(((B @ q - V) ** 2).sum() / (V ** 2).sum()))
    mu = float(np.linalg.norm(mf.dip_moment(verbose=0)))
    return G @ q, dict(energy_Eh=float(mf.e_tot), relative_rms=fit, dipole_D=mu, dipole_from_charges_D=float(np.linalg.norm((G @ q) @ xyz) * 4.80320471))


def main(args):
    import pyscf
    lj = raspa.gaff_lj(); out = {}
    base = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{}/property/MolecularFormula,MolecularWeight,SMILES,InChIKey,IUPACName,TPSA,XLogP/JSON"
    for n, (cid, file) in NAMES.items():
        p = target.fetch(base.format(cid), file)["PropertyTable"]["Properties"][0]
        mol, ids, E = target.conformer(p["SMILES"], 20260101, 50)
        uniq = [i for _, i in sorted({round(float(e), 2): i for i, e in zip(ids, E)}.items())]
        t = gaff_types(mol); sym = [a.GetSymbol() for a in mol.GetAtoms()]
        rank = list(Chem.CanonicalRankAtoms(mol, breakTies=False)); groups = [[i for i, r in enumerate(rank) if r == q] for q in sorted(set(rank))]
        confs = []
        for i in uniq[:3]:
            X = mol.GetConformer(i).GetPositions(); q, info = esp_charges(sym, X, groups)
            confs.append(dict(kcal=float(E[ids.index(i)] - E.min()), xyz=X.tolist(), charges=q.tolist(), **info))
        out[n] = dict(cid=cid, mw=float(p["MolecularWeight"]), symbols=sym, gaff=t, lj=[lj[k] for k in t],
                      bonds=[[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in mol.GetBonds()], conformers=confs)
        print(n, t, [round(c["dipole_D"], 2) for c in confs], [round(c["relative_rms"], 3) for c in confs])
    prov.write_record(prov.ROOT / "results/guests.json", stage="s6_force_field", command="bin/run.py guests", tool="PySCF RHF/6-31G* ESP fit; GAFF 1.81",
        tool_version=pyscf.__version__, inputs=["data/forcefield/gaff.dat", "src/hmfscreen/guests.py"] + [f"data/pubchem/{f}" for _, f in NAMES.values()], output=out)
run = main


def model(name: str, conformer: int = 0) -> dict:
    g = json.loads((prov.ROOT / "results/guests.json").read_text())["output"][name]; c = g["conformers"][conformer]
    # Critical constants only set RASPA's fugacity coefficient, which Widom insertion does not use.
    return dict(symbols=g["symbols"], charges=c["charges"], lj=g["lj"], bonds=g["bonds"], xyz=c["xyz"], critical=(1000.0, 5e6, 0.5))
