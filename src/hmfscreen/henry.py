"""Stage 4b: framework hydrophobicity, measured as water's Henry coefficient in the dry framework.

A capacity descriptor, not a mechanism test: HMF does not enter it. Lower means more
hydrophobic. It is computed on the database structure, which has lost any water bound to
its metals, so a framework with exposed metals looks more hydrophilic here than it is in use.
The published parameter table gives every hydrogen one shell, which keeps water too far from O-H and N-H groups.
A second pass gives those hydrogens DREIDING's own softer type; the ranking counts the difference as an error.
"""
from __future__ import annotations
import json, math, statistics, sys
from concurrent.futures import ProcessPoolExecutor
from . import db, gates, prov, raspa, widom
from .framework import Framework

T = 298.0
SHORT, LONG = 200_000, 1_600_000          # insertions: every framework, then those whose standard error is still above 30%


def targets() -> list:
    st = prov.load("results/stability.json")["frameworks"]; b = [x.get("coreid") or x.get("parent_coreid") for x in prov.cfg("benchmark")["frameworks"]]
    return sorted(set(gates.survivors("A_as_received")) | {i for i in gates.survivors("B_neutralised") if st[i]["B_neutralised"]["call"] == "supported"} | {i for i in b if i})


def settled(r) -> bool: return "error" not in r and r["henry_mol_kg_Pa"] > 0 and r["henry_err"] <= 0.3 * r["henry_mol_kg_Pa"]


def soften(f) -> bool:
    """Gives hydrogen on oxygen or nitrogen DREIDING's own type. Returns whether the framework has any."""
    d = {i for i, s in enumerate(f.sym) if s == "H" and any(f.sym[j] in ("O", "N") for j, _ in f.nb[i])}; f.sym = ["Hb" if i in d else s for i, s in enumerate(f.sym)]; return bool(d)


def one(job) -> dict | None:
    cid, q, n, soft = job
    try: f = Framework(prov.ROOT / db.cif(cid)); return widom.widom(widom.Host(f, q), raspa.spce(), T, n, 1) if not soft or soften(f) else None
    except ValueError as e: return dict(error=str(e))


def run_all(ids, charges=None, soft=False) -> dict:
    """Every framework once, then the noisy ones with more insertions. soft: only frameworks with hydrogen on oxygen or nitrogen, with the softer type."""
    ids = sorted(ids, key=lambda i: -db.table().loc[i, "natoms"]); q = charges or {}
    with ProcessPoolExecutor(7) as ex:
        res = {i: r for i, r in zip(ids, ex.map(one, [(i, q.get(i), SHORT, soft) for i in ids])) if r}; again = [i for i in res if "error" not in res[i] and not settled(res[i])]
        print("first pass done;", len(again), "of", len(res), "need more insertions", file=sys.stderr, flush=True)
        res.update(zip(again, ex.map(one, [(i, q.get(i), LONG, soft) for i in again])))
    for r in res.values(): r["converged"] = settled(r)
    return res


def summary(res) -> dict:
    return dict(frameworks=len(res), converged=sum(r["converged"] for r in res.values()), noisy=sum("error" not in r and not r["converged"] for r in res.values()), no_parameters=sum("error" in r for r in res.values()))


def shift(res, soft) -> dict:
    """What the softer hydrogen does to water's Henry coefficient, as log10 of the ratio, wherever both values are converged."""
    d = {i: math.log10(r["henry_mol_kg_Pa"] / res[i]["henry_mol_kg_Pa"]) for i, r in soft.items() if r["converged"] and res[i]["converged"]}; top = max(d, key=d.get)
    return dict(compared=len(d), of=len(soft), median_log10_ratio=statistics.median(d.values()), smallest_log10_ratio=min(d.values()), largest_log10_ratio=d[top], largest_in=top)


def main(args):
    h = prov.hashes([*gates.FILES, *(f"config/benchmark.yaml#frameworks/{b['name']}/{k}" for b in prov.cfg("benchmark")["frameworks"] for k in ("coreid", "parent_coreid") if k in b), "data/forcefield/spce.xml", *(f"src/hmfscreen/{m}" for m in ("widom.c", "widom.py", "raspa.py", "henry.py", "framework.py"))])
    with prov.exclusive("henry"): ids = targets(); res = run_all(ids); soft = run_all(ids, soft=True)
    prov.write_record(prov.ROOT / "results/henry.json", stage="s4b_hydrophobicity", command="bin/run.py henry", tool="hmfscreen Widom kernel; SPC/E water, DREIDING/UFF, PACMAN-DDEC6 charges", tool_version=prov.sha256(widom.SRC)[:12], inputs=h, output=dict(T_K=T, summary=summary(res), frameworks=res, soft_hydrogen=dict(summary=dict(summary(soft), **shift(res, soft)), frameworks=soft)))
    print(json.dumps(dict(summary(res), soft_hydrogen=dict(summary(soft), **shift(res, soft))), default=float))
