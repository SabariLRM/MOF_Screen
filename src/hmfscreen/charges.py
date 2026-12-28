"""Stage 5: how much does the hydrophobicity channel depend on the charge scheme?

The same water insertions with EQeq charges instead of PACMAN-DDEC6. The spread is
carried into the ranking as an uncertainty; neither scheme is preferred.
"""
from __future__ import annotations
import json, math, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from scipy.stats import kendalltau
from . import db, gates, henry, prov
from .framework import read_p1

PY = prov.ROOT / "opt/venv-mofchecker/bin/python"


def eqeq(cid) -> dict:
    a = read_p1(prov.ROOT / db.cif(cid))
    with tempfile.TemporaryDirectory() as t:
        p = Path(t, "x.cif"); p.write_text(db.cif_text(a))
        r = subprocess.run([str(PY), str(prov.ROOT / "bin/eqeq_run.py"), str(p)], capture_output=True, text=True)
    out = next((json.loads(l) for l in r.stdout.splitlines() if l.startswith("{")), dict(error=r.stderr[-200:]))
    q = out.get("q"); pac = a.info.get("q")
    if not q or len(q) != len(a) or not np.isfinite(q).all(): return dict(error=out.get("error") or "EQeq gave no finite charge for every atom")
    return dict(q=q, tool=out["tool"], correlation_with_pacman=float(np.corrcoef(q, pac)[0, 1]) if pac else None, max_abs=float(np.abs(q).max()))


def main(args):
    h = prov.hashes(["results/henry.json", "src/hmfscreen/charges.py", "bin/eqeq_run.py"]); base = prov.load("results/henry.json")["frameworks"]; ids = [i for i in gates.survivors("A_as_received") if "error" not in base[i]]
    with prov.exclusive("charges"):
        with ThreadPoolExecutor(7) as ex: q = dict(zip(ids, ex.map(eqeq, ids)))
        res = henry.run_all([i for i in ids if "q" in q[i]], {i: q[i]["q"] for i in ids if "q" in q[i]})
    rows = {}
    for i in ids:
        a, b = base[i], res.get(i, dict(error=q[i].get("error"), converged=False)); ka, kb = a["henry_mol_kg_Pa"], b.get("henry_mol_kg_Pa")
        rows[i] = dict(pacman=ka, eqeq=kb, eqeq_err=b.get("henry_err"), log10_ratio=math.log10(kb / ka) if ka and kb else None, converged=bool(a["converged"] and b["converged"]), charge_correlation=q[i].get("correlation_with_pacman"), largest_eqeq_charge=q[i].get("max_abs"),
                       u_ads_difference_kJ_mol=(b["u_ads_K"] - a["u_ads_K"]) * 8.314462618e-3 if a["u_ads_K"] and b.get("u_ads_K") else None, error=b.get("error"))
    ok = [r for r in rows.values() if r["log10_ratio"] is not None and r["converged"]]; d = np.array([r["log10_ratio"] for r in ok]); u = np.array([abs(r["u_ads_difference_kJ_mol"]) for r in ok])
    s = dict(compared=len(ok), of=len(rows), median_log10_ratio=float(np.median(d)), median_abs_log10_ratio=float(np.median(abs(d))), p90_abs_log10_ratio=float(np.percentile(abs(d), 90)), median_abs_energy_difference_kJ_mol=float(np.median(u)), p90_abs_energy_difference_kJ_mol=float(np.percentile(u, 90)),
             kendall_tau=float(kendalltau([r["pacman"] for r in ok], [r["eqeq"] for r in ok]).statistic), median_charge_correlation=float(np.median([r["charge_correlation"] for r in ok])))
    prov.write_record(prov.ROOT / "results/charges.json", stage="s5_charges", command="bin/run.py charges", tool="pyeqeq EQeq; hmfscreen Widom kernel", tool_version=next(x["tool"] for x in q.values() if "tool" in x), inputs=h, output=dict(summary=s, frameworks=rows))
    print(json.dumps(s, indent=1))
