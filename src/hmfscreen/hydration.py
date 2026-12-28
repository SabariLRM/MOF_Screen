"""Hydration free energy of each guest conformer with SMD, the single place desolvation enters.

M05-2X/6-31G* is one of the methods SMD was parametrised with. The same calculation is run
on small oxygenated molecules with measured hydration free energies (FreeSolv), so the error
of this implementation on this chemistry is measured rather than taken on trust.
"""
from __future__ import annotations
import json, urllib.request
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from rdkit import Chem
from . import prov

FREESOLV = "https://raw.githubusercontent.com/MobleyLab/FreeSolv/master/database.txt"
CHECK = {"formic acid": "OC=O", "acetic acid": "CC(=O)O", "propionic acid": "CCC(=O)O", "furan": "c1ccoc1", "2-methylfuran": "Cc1ccco1", "furfural": "O=Cc1ccco1", "benzaldehyde": "O=Cc1ccccc1",
         "propanal": "CCC=O", "benzyl alcohol": "OCc1ccccc1", "methanol": "CO"}          # small acids, furans, aldehydes and alcohols like the guests; those FreeSolv lacks are listed as missing


def hydration(job) -> dict:
    """1 M gas to 1 M water, in kcal/mol."""
    from pyscf import gto, dft, lib
    lib.num_threads(1); sym, xyz = job; m = gto.M(atom=[(s, tuple(x)) for s, x in zip(sym, xyz)], basis="6-31g*", verbose=0)
    gas = dft.RKS(m, xc="m052x"); gas.kernel(); wet = dft.RKS(m, xc="m052x").SMD(); wet.with_solvent.solvent = "water"; wet.kernel(); ok = bool(gas.converged and wet.converged)
    return dict(converged=ok, gas_Eh=float(gas.e_tot) if ok else None, dG_hyd_kcal=float((wet.e_tot - gas.e_tot) * 627.509474) if ok else None)


def freesolv() -> tuple[dict, str]:
    p = prov.ROOT / "data/freesolv/database.txt"
    if not p.exists(): p.parent.mkdir(parents=True, exist_ok=True); p.write_bytes(urllib.request.urlopen(FREESOLV, timeout=60).read())
    rows = [[c.strip() for c in l.split(";")] for l in p.read_text().splitlines() if l and not l.startswith("#")]
    can = lambda x: Chem.MolToSmiles(Chem.MolFromSmiles(x)); have = {can(r[1]): dict(smiles=r[1], dG=float(r[3]), err=float(r[4]), ref=r[7]) for r in rows}
    return {n: have[can(x)] for n, x in CHECK.items() if can(x) in have}, str(p.relative_to(prov.ROOT))


def main(args):
    import pyscf
    from .target import conformer
    db, path = freesolv(); h = prov.hashes(["results/guests.json", path, "src/hmfscreen/hydration.py"]); G = prov.load("results/guests.json"); jobs, keys = [], []
    for n, g in G.items():
        for k, c in enumerate(g["conformers"]): jobs.append((g["symbols"], c["xyz"])); keys.append((n, k))
    for n in CHECK:
        if n in db:
            mol, ids, E = conformer(db[n]["smiles"], 20260101, 20); i = ids[int(np.argmin(E))]
            jobs.append(([a.GetSymbol() for a in mol.GetAtoms()], mol.GetConformer(i).GetPositions().tolist())); keys.append((n, "check"))
    with prov.exclusive("hydration"), ProcessPoolExecutor(7) as ex: res = dict(zip(keys, ex.map(hydration, jobs)))
    out = {n: [res[n, k] for k in range(len(g["conformers"]))] for n, g in G.items()}
    chk = {n: dict(smd=res[n, "check"]["dG_hyd_kcal"], measured=db[n]["dG"], measured_err=db[n]["err"], reference=db[n]["ref"]) for n in CHECK if n in db}
    d = np.array([c["smd"] - c["measured"] for c in chk.values()]); s = dict(n=len(d), mean_signed_error=float(d.mean()), mean_unsigned_error=float(abs(d).mean()), largest=float(abs(d).max()), missing=[n for n in CHECK if n not in db])
    prov.write_record(prov.ROOT / "results/hydration.json", stage="s6_force_field", command="bin/run.py hydration", tool="PySCF SMD, M05-2X/6-31G*", tool_version=pyscf.__version__, inputs=h, output=dict(guests=out, check=chk, check_summary=s))
    print(json.dumps(dict(guests={n: [round(c["dG_hyd_kcal"], 2) for c in v] for n, v in out.items()}, check=chk, summary=s), indent=1))
