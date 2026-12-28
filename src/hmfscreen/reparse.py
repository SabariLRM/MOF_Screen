"""Re-read every retained raw output with the current parsers and compare. Runs no tool.

The water and HMF insertions behind the ranking come from this project's own kernel, which
writes no file of its own; they are checked by re-running their stage.

Always recomputes. With `--write`, a record whose parsed values changed is corrected in
place and says so: the old value, the new one and the date go into its `corrections`.
"""
from __future__ import annotations
import datetime as dt, functools, json, math
import numpy as np
from . import dft, geometry, mofcheck, ml, node, prov, raspa, sampling

KEPT = 1e-3          # UMA's energies are stored to 0.0001 kJ/mol, so what follows from them is repeated to about this share
FIELDS = ("henry_mol_kg_Pa", "henry_err", "u_ads_K", "u_ads_err_K", "finished")


@functools.lru_cache
def energies(path, sha256) -> dict: return json.loads(prov.read_raw(dict(path=path, sha256=sha256)))


def isotherm(raw, x, n, k) -> dict:
    """UMA's Henry coefficient of one conformer, from its kept energies and weights."""
    r = energies(raw["path"], raw["sha256"])[n][k]; T = x["T_K"]; b = np.array(r["weight"]) * np.exp(-np.array(r["uma_kJ_mol"]) / (ml.R * T / 1000)); K, e = sampling.block_mean(b.reshape(ml.BLOCKS, -1).mean(1)); c = sampling.unit(sampling.host(x["path"]), T); return dict(henry_mol_kg_Pa=K * c, henry_err=e * c)


def rows(name, out):
    """(where, stored values, function that recomputes them) for each raw file behind a record."""
    if name == "validation": return [(f"RASPA {g}", r["raspa"], lambda r=r: {k: v for k, v in raspa.parse(prov.read_raw(r["raspa"]["raw"])).items() if k in FIELDS}) for g, r in out["raspa_cross_check"].items()]
    if name == "geometry_reexecution": return [(r["coreid"], r, lambda r=r: geometry.parse_res(r["raw"])) for r in out["rows"] if r.get("raw")]
    if name == "node": return [("best arrangement", out, lambda: dict(best_energy_Eh=node.energy(prov.read_raw(out["raw"]))))]
    if name == "ml_dft": return [(t, r, lambda r=r: dft.parse(prov.read_raw(r["raw"]))) for t, r in out["runs"].items() if r.get("raw")]
    if name == "ml_isotherms": return [(f"{n} conformer {k}", c, lambda x=x, n=n, k=k: isotherm(out["raw"], x, n, k)) for n, x in out["frameworks"].items() for k, c in enumerate(x["conformers"])]
    if name == "dft": return [(f"{c} {n}", r, lambda r=r: dft.parse(prov.read_raw(r["raw"]))) for c, x in out["frameworks"].items() for n, r in x["runs"].items() if r.get("raw")]
    return []


def main(args):
    write, total = "--write" in args, 0
    for name in ("geometry_reexecution", "mofchecker", "node", "validation", "ml_isotherms", "ml_dft", "dft"):
        p = prov.ROOT / f"results/{name}.json"
        if not p.exists(): print(f"{name}: no record"); continue
        rec = json.loads(p.read_text()); out = rec["output"]; diff = []
        if name == "mofchecker":
            new = mofcheck.collect(rec["raw"]); n = len(new)
            for i, r in new.items():
                if out["frameworks"][i] != r: diff.append(dict(where=i, was=out["frameworks"][i], now=r)); out["frameworks"][i] = r
        else:
            R = rows(name, out); n = len(R)
            for i, stored, again in R:
                now = again()
                if any(stored.get(k) != v and not (name == "ml_isotherms" and math.isclose(stored[k], v, rel_tol=KEPT)) for k, v in now.items()): diff.append(dict(where=i, was={k: stored.get(k) for k in now}, now=now)); stored.update(now)
        print(f"{name}: {n} raw outputs re-read, {len(diff)} differ", *[f"  {d}" for d in diff[:3]], sep="\n"); total += len(diff)
        if diff and write:
            rec.setdefault("corrections", []).append(dict(at=dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), changes=diff)); prov.write_json(p, rec)
    print("total differences:", total, "(written)" if write and total else "")
