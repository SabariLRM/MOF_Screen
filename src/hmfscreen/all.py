"""The whole pipeline in dependency order: bin/run.py all [--force] [STAGE ...]

A stage runs if its record is missing or out of date; --force runs it regardless. The record that
was there before is compared with the new one, number by number, and the comparison is kept in
results/reexecution.json. Five stages are run by hand. abstracts downloads from PubMed and OpenAlex, whose
answers can change. digitise FOLDER and sources FOLDER read the supplied papers, which are not part of the
project. ml geometries and then ml cp2k make the DFT comparison: the second takes about two hours, and new
geometries would make every one of its energies obsolete.
"""
from __future__ import annotations
import datetime as dt, json, subprocess, sys, time
from . import prov

ORDER = {"target": "target", "identity": "identity", "ingest": "sanity", "geometry": "geometry", "geometry reexecute": "geometry_reexecution", "mofcheck": "mofchecker", "stability": "stability", "channels": "channels",
         "channels sensitivity": "channels_sensitivity", "packing": "packing", "henry": "henry", "charges": "charges", "zifs": "zifs", "guests": "guests", "torsions": "torsions", "hydration": "hydration", "node": "node", "validate zif8": "validation_zif8",
         "validate": "validation", "filled": "filled_pores", "ml isotherms": "ml_isotherms", "ml dft": "ml_dft", "literature": "literature", "compete": "competition", "dft": "dft", "benchmark": "benchmark", "report": "report"}
OUT = prov.ROOT / "results/reexecution.json"


def leaves(x, at="") -> dict:
    if isinstance(x, dict): return {k: v for a, b in x.items() for k, v in leaves(b, f"{at}/{a}").items()}
    if isinstance(x, list):
        seen, out = {}, {}
        for i, b in enumerate(x):          # a list item is known by its name, so a row added in the middle does not shift the rest
            n = next((str(b[k]) for k in ("coreid", "name", "adsorbent", "label") if isinstance(b, dict) and b.get(k)), None)
            if n: seen[n] = seen.get(n, 0) + 1
            out.update(leaves(b, f"{at}/{n}.{seen[n]}" if n else f"{at}/{i}"))
        return out
    return {at: x}


def compare(old, new) -> dict:
    """Every value of two outputs, matched by its place. Numbers are compared exactly."""
    a, b = leaves(old), leaves(new); num = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool); d = [k for k in a.keys() | b.keys() if k not in a or k not in b or a[k] != b[k]]
    rel = {k: abs(a[k] - b[k]) / max(abs(a[k]), abs(b[k])) for k in d if num(a.get(k)) and num(b.get(k))}
    return dict(values=len(b), different=len(d), only_in_one=sum(k not in a or k not in b for k in d), largest_relative_change=max(rel.values(), default=0.0), examples={k: [a.get(k), b.get(k)] for k in sorted(d, key=lambda k: -rel.get(k, 2))[:5]})


def main(args):
    force = "--force" in args; pick = [a for a in args if not a.startswith("--")]
    if bad := [a for a in pick if a not in ORDER]: sys.exit(f"unknown stage {bad}; choose from {list(ORDER)}")
    for cmd, name in ORDER.items():
        if pick and cmd not in pick: continue
        p = prov.ROOT / f"results/{name}.json"; old = json.loads(p.read_text())["output"] if p.exists() else None; moved = prov.stale(p) if p.exists() else []
        if not (force or old is None or moved): print(f"{cmd}: current", flush=True); continue
        t = time.time(); r = subprocess.run([sys.executable, str(prov.ROOT / "bin/run.py"), *cmd.split()], cwd=prov.ROOT, capture_output=True, text=True); s = round(time.time() - t, 1)
        if r.returncode: sys.exit(f"{cmd} failed after {s} s\n{r.stdout[-1500:]}\n{r.stderr[-3000:]}")
        row = dict(at=dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), seconds=s, inputs_changed=moved, compared=None if old is None else compare(old, json.loads(p.read_text())["output"]))
        rec = json.loads(OUT.read_text())["output"] if OUT.exists() else {}; rec.setdefault(cmd, []).append(row)
        prov.write_record(OUT, stage="s11_reexecution", command="bin/run.py all --force", tool="hmfscreen.all", tool_version=prov.sha256(__file__)[:12], inputs=["src/hmfscreen/all.py"], output=rec)
        c = row["compared"]; print(f"{cmd}: {s} s;", "first record" if c is None else f"{c['different']} of {c['values']} values differ" + (f" (inputs changed: {', '.join(moved)})" if moved else ""), flush=True)
