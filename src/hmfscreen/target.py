"""Stage 0: resolve HMF, build its 3D structure and measure its envelope."""
from __future__ import annotations
import json, math, os, subprocess, tempfile, urllib.request
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.io import read, write
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, Descriptors, Lipinski, rdMolDescriptors
from scipy import constants as C
from scipy.optimize import minimize
from scipy.spatial import ConvexHull
from . import prov

PT = Chem.GetPeriodicTable()
RAW = prov.ROOT / "data" / "pubchem"


def fetch(url: str, name: str) -> dict:
    """Fetch once, keep the raw bytes, and read the retained copy afterwards."""
    p = RAW / name
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(url, timeout=40) as r:
            p.write_bytes(r.read())
    return json.loads(p.read_text())


def conformer(smiles: str, seed: int, n: int):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    ps = AllChem.ETKDGv3(); ps.randomSeed = seed
    ids = list(AllChem.EmbedMultipleConfs(mol, n, ps))
    res = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=5000)
    if any(c != 0 for c, _ in res):
        raise RuntimeError("MMFF94 did not converge for every conformer")
    return mol, ids, np.array([e for _, e in res])


def _rot(v):
    v = v / np.linalg.norm(v)
    a = np.array([1.0, 0, 0]) if abs(v[0]) < 0.9 else np.array([0, 1.0, 0])
    x = np.cross(v, a); x /= np.linalg.norm(x)
    return np.stack([x, np.cross(v, x)])


def envelope(xyz: np.ndarray, radii: np.ndarray, n_dir: int = 4000) -> dict:
    """Minimum vdW width, and the minimum-area projection with its enclosing circle."""
    i = np.arange(n_dir) + 0.5
    ph = np.arccos(1 - i / n_dir); th = math.pi * (1 + 5 ** 0.5) * i
    D = np.c_[np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)]  # half sphere
    s = xyz @ D.T
    width = (s + radii[:, None]).max(0) - (s - radii[:, None]).min(0)
    f = lambda v: np.ptp(np.r_[(xyz @ (v / np.linalg.norm(v))) + radii,
                               (xyz @ (v / np.linalg.norm(v))) - radii])
    wmin = min(minimize(f, D[k], method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-8)).fun
               for k in np.argsort(width)[:5])
    t = np.linspace(0, 2 * math.pi, 72, endpoint=False)
    ring = np.c_[np.cos(t), np.sin(t)]
    def project(v):
        p = xyz @ _rot(v).T
        pts = (p[:, None] + radii[:, None, None] * ring[None]).reshape(-1, 2)
        return p, ConvexHull(pts).volume
    areas = np.array([project(d)[1] for d in D[:: 4]])
    v = D[::4][areas.argmin()]
    p, area = project(v)
    circ = minimize(lambda c: (np.linalg.norm(p - c, axis=1) + radii).max(), p.mean(0),
                    method="Nelder-Mead", options=dict(xatol=1e-7, fatol=1e-9, maxiter=4000))
    return dict(min_vdw_width_A=float(wmin), min_projection_area_A2=float(area),
                min_projection_circle_diameter_A=float(2 * circ.fun),
                max_vdw_length_A=float(width.max()))


def ring_planarity(xyz: np.ndarray, ring) -> float:
    q = xyz[list(ring)] - xyz[list(ring)].mean(0)
    return float(np.abs(q @ np.linalg.svd(q)[2][2]).max())


def ring_amplitude(sym, xyz, ring, T=298.15) -> dict:
    """Largest root-mean-square out-of-plane displacement of a ring atom at T, from the molecule's own GFN2-xTB
    vibrations (harmonic, quantum statistics). The ring's rigid tilt is removed: it is motion, not puckering."""
    from .node import XTB
    with tempfile.TemporaryDirectory() as d:
        write(f"{d}/m.xyz", Atoms(sym, np.array(xyz)))
        r = subprocess.run([str(XTB / "bin/xtb"), "m.xyz", "--ohess", "tight", "--gfn", "2"], cwd=d, capture_output=True, text=True, env=dict(os.environ, XTBPATH=str(XTB / "share/xtb"), OMP_NUM_THREADS="1", OMP_STACKSIZE="1G"))
        if "GEOMETRY OPTIMIZATION CONVERGED" not in r.stdout: raise RuntimeError("xTB did not converge")
        n = 3 * len(sym); H = np.array(" ".join(Path(d, "hessian").read_text().splitlines()[1:]).split(), float).reshape(n, n); a = read(f"{d}/xtbopt.xyz")
    au, A0 = C.atomic_mass / C.electron_mass, C.physical_constants["Bohr radius"][0] * 1e10; m = np.repeat(a.get_masses(), 3) * au; w2, L = np.linalg.eigh((H + H.T) / 2 / np.sqrt(np.outer(m, m)))
    w = np.sqrt(w2[6:]); q2 = 1 / (2 * w) / np.tanh(w / (2 * C.k * T / C.physical_constants["Hartree energy"][0])); Q = L[:, 6:] / np.sqrt(m)[:, None] * A0; cov = (Q * q2) @ Q.T
    x = a.positions[list(ring)]; x = x - x.mean(0); u = np.linalg.svd(x)[2]; k = len(ring); Z = np.zeros((k, n))
    for j, i in enumerate(ring): Z[j, 3 * i:3 * i + 3] = u[2]
    B = np.c_[np.ones(k), x @ u[:2].T]; P = np.eye(k) - B @ np.linalg.solve(B.T @ B, B.T)
    return dict(amplitude_A=float(np.sqrt(np.diag(P @ Z @ cov @ Z.T @ P.T)).max()), T_K=T, lowest_wavenumber_cm=float(w[0] * 219474.6313632), tool="GFN2-xTB 6.8.0")


def feed_pH(conc_M: dict, pKa: dict) -> float:
    """Charge balance of the feed's weak acids in water (activity coefficients taken as 1)."""
    f = lambda pH: 10 ** -pH - 1e-14 / 10 ** -pH - sum(
        c * 10 ** -pKa[k] / (10 ** -pKa[k] + 10 ** -pH) for k, c in conc_M.items())
    lo, hi = 0.0, 14.0
    for _ in range(200):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if f(m) > 0 else (lo, m)
    return lo


def run() -> dict:
    c = prov.cfg("target"); op = prov.cfg("operating")
    base = "https://pubchem.ncbi.nlm.nih.gov/rest/"
    url = (f"{base}pug/compound/cid/{c['pubchem_cid']}/property/MolecularFormula,MolecularWeight,"
           "SMILES,InChIKey,IUPACName,TPSA,XLogP/JSON")
    p = fetch(url, "hmf.json")["PropertyTable"]["Properties"][0]
    fa = json.dumps(fetch(f"{base}pug_view/data/compound/284/JSON?heading=Dissociation+Constants", "formic_pka.json"))
    mol, ids, E = conformer(p["SMILES"], c["conformer"]["seed"], c["conformer"]["n"])
    best = ids[int(E.argmin())]
    xyz = mol.GetConformer(best).GetPositions()
    r = np.array([PT.GetRvdw(a.GetAtomicNum()) for a in mol.GetAtoms()])
    m = {k: [list(t) for t in mol.GetSubstructMatches(Chem.MolFromSmarts(s))] for k, s in c["smarts"].items()}
    noH = Chem.RemoveHs(mol); prov.threshold("furan_planarity")
    ring = ring_amplitude([a.GetSymbol() for a in mol.GetAtoms()], xyz, m["furan_ring"][0]); flat = ring_planarity(xyz, m["furan_ring"][0])
    envs = [envelope(mol.GetConformer(i).GetPositions(), r) for i in
            {round(float(e), 2): i for i, e in zip(ids, E)}.values()]
    out = dict(
        identity=dict(cid=p["CID"], formula=p["MolecularFormula"], mw=float(p["MolecularWeight"]),
                      iupac=p["IUPACName"], smiles=p["SMILES"], inchikey=p["InChIKey"]),
        round_trip=dict(inchikey_rdkit=Chem.MolToInchiKey(noH),
                        matches=Chem.MolToInchiKey(noH) == p["InChIKey"], n_atoms=mol.GetNumAtoms()),
        database_computed=dict(xlogp3=p["XLogP"], tpsa=p["TPSA"], note="predictions computed by PubChem, not measurements"),
        rdkit=dict(hbd=Lipinski.NumHDonors(noH), hba_lipinski=Lipinski.NOCount(noH),
                   hba_strict=rdMolDescriptors.CalcNumHBA(noH),
                   aromatic_rings=rdMolDescriptors.CalcNumAromaticRings(noH),
                   tpsa=Descriptors.TPSA(noH), crippen_logp=Descriptors.MolLogP(noH)),
        smarts_matches=m,
        furan_max_out_of_plane_A=flat, furan_thermal_amplitude=ring, furan_planar=flat <= ring["amplitude_A"],
        lowest_energy_conformer=envelope(xyz, r),
        conformer_energies_kcal=sorted({round(float(e - E.min()), 2) for e in E}),
        envelope_over_conformers={k: [min(e[k] for e in envs), max(e[k] for e in envs)] for k in envs[0]},
        conformers=[dict(kcal=round(float(E[ids.index(i)] - E.min()), 2), xyz=mol.GetConformer(i).GetPositions().tolist())
                    for _, i in sorted({round(float(e), 2): i for i, e in zip(ids, E)}.items())],
        geometry=dict(symbols=[a.GetSymbol() for a in mol.GetAtoms()], xyz=xyz.tolist(),
                      bonds=[[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in mol.GetBonds()]),
        measured_logp=None, measured_solubility=None,
        missing="Measured log P and water solubility: no primary measurement retrieved. Would need a shake-flask value from a primary paper or the IUPAC/NIST solubility series.",
        formic_acid_pka_raw=[s for s in __import__("re").findall(r'"String": ?"([^"]+)"', fa)][:6],
    )
    return prov.write_record(prov.ROOT / "results/target.json", stage="s0_target",
        command="bin/run.py target", tool="RDKit", tool_version=rdBase.rdkitVersion,
        inputs=["data/pubchem/hmf.json", "data/pubchem/formic_pka.json", "config/target.yaml", "config/operating.yaml", "src/hmfscreen/target.py"], output=out)
