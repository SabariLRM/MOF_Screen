"""Stage 1: structural sanity on every admitted framework. Nothing is repaired."""
from __future__ import annotations
import re
from concurrent.futures import ProcessPoolExecutor
import ase
from . import db, prov
from .framework import Framework


def one(cid):
    try:
        path = prov.ROOT / db.cif(cid)
        f = Framework(path); txt = path.read_text()
        occ = [float(x) for x in re.findall(r"^\s*[A-Z][a-z]?\s+\S+\s+\S+\s+\S+\s+\S+\s+\S+\s+(\d\.\d+)", txt, re.M)]
        free = [c for c in f.fragments if not any(f.metal[j] for k in c for j, _ in f.nb[k])]
        ion = [c for c in free if f.fragment_charge(c) and len(c) > 1 and not any(set(o) & c for _, o in f.carboxylates)]
        lone = [sorted(f.sym[list(c)]) for c in free if c not in ion]
        return cid, dict(n_atoms=f.n, has_metal=bool(f.metal.any()), has_carbon=bool((f.sym == "C").any()),
            has_hydrogen=bool((f.sym == "H").any()), min_distance_A=f.min_distance,
            partial_occupancy=any(abs(o - 1) > 1e-6 for o in occ), n_occupancies=len(occ),
            unbound_fragments=["".join(x) for x in lone][:8], n_unbound=len(lone),
            counterions=["".join(sorted(f.sym[list(c)])) for c in ion][:8], n_counterions=len(ion),
            charge=f.charge_balance(), linkages=f.linkages, rings=len(f.rings))
    except Exception as e:
        return cid, dict(error=repr(e)[:200])


def verdict(r) -> tuple[str, list]:
    if "error" in r: return "not_processed", [r["error"]]
    why = []
    if not r["has_metal"] or not r["has_carbon"]: why.append("not a metal-organic composition")
    if r["partial_occupancy"]: why.append("partial occupancy")
    if r["n_unbound"]: why.append("unbound guest or fragment remains")
    if r["charge"]["verdict"] == "unbalanced": why.append("formula does not balance")
    return ("fail" if why else "pass"), why


def main(args):
    h = prov.hashes([f"{db.BASE}/ASR_data_SI_20250204.csv", f"{db.BASE}/ION_data_SI_20250204.csv", "src/hmfscreen/framework.py", "src/hmfscreen/sanity.py"])
    ids = list(db.table().index)
    with ProcessPoolExecutor(7) as ex: res = dict(ex.map(one, ids, chunksize=8))
    for r in res.values(): r["verdict"], r["reasons"] = verdict(r)
    c = lambda f: {k: sum(f(r) == k for r in res.values()) for k in sorted({f(r) for r in res.values()}, key=str)}
    s = dict(verdict=c(lambda r: r["verdict"]), charge=c(lambda r: r.get("charge", {}).get("verdict")))
    prov.write_record(prov.ROOT / "results/sanity.json", stage="s1_sanity", command="bin/run.py ingest",
        tool="hmfscreen.framework on ASE", tool_version=ase.__version__,
        inputs=h,
        output=dict(summary=s, frameworks=res))
    print(s)
run = main
