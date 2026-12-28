"""Stage 1b: MOFChecker on every framework that passed sanity and geometry. Nothing is repaired.

Two of its checks are left out here because they take minutes on a large cell and gate
nothing: loose molecules, which sanity already gates on, and high charge, which misreads
Zr6 clusters. `bin/mofchecker_run.py --slow` runs them.
"""
from __future__ import annotations
import json, subprocess
from concurrent.futures import ThreadPoolExecutor
from . import db, prov

PY = prov.ROOT / "opt/venv-mofchecker/bin/python"
GATING = ("has_atomic_overlaps", "has_overcoordinated_c", "has_overcoordinated_n", "has_overcoordinated_h", "has_undercoordinated_c", "has_undercoordinated_n")


def verdict(r) -> dict:
    if "error" in r: return dict(verdict="not_processed", reasons=[r["error"]])
    bad = [k for k in GATING if r.get(k)]
    return dict(verdict="fail" if bad else "pass", reasons=bad, missing=[k for k in GATING if r.get(k) is None], annotations=[k for k in ("has_suspicicious_terminal_oxo", "has_undercoordinated_rare_earth", "has_oms") if r.get(k)])


def shard(job):
    k, ids = job
    r = subprocess.run([str(PY), "bin/mofchecker_run.py", *(db.cif(i) for i in ids)], cwd=prov.ROOT, capture_output=True, text=True)
    return prov.keep_raw(prov.ROOT / f"results/raw/mofchecker/{k:03d}.jsonl.gz", r.stdout), r.stderr[-300:]


def collect(raws) -> dict:
    rows = [json.loads(l) for w in raws for l in prov.read_raw(w).splitlines()]
    return {r["coreid"]: verdict(r) for r in rows}


def main(args):
    h = prov.hashes(["results/sanity.json", "results/geometry.json", "bin/mofchecker_run.py", "src/hmfscreen/mofcheck.py", "config/thresholds.yaml#mofchecker_flags"]); prov.threshold("mofchecker_flags")
    san, geo = (prov.load(f"results/{k}.json")["frameworks"] for k in ("sanity", "geometry"))
    ids = sorted((i for i in san if san[i]["verdict"] == "pass" and geo[i]["verdict"] != "rejected"), key=lambda i: -db.table().loc[i, "natoms"])
    n = 7 * 6; jobs = [(k, ids[k::n]) for k in range(n)]
    with prov.exclusive("mofcheck"), ThreadPoolExecutor(7) as ex: got = list(ex.map(shard, jobs))
    raws = [w for w, _ in got]; res = collect(raws)
    for i in ids: res.setdefault(i, dict(verdict="not_processed", reasons=["no output"]))
    ver = subprocess.run([str(PY), "-c", "from importlib.metadata import version; print(version('mofchecker'))"], capture_output=True, text=True).stdout.strip()
    s = {v: sum(r["verdict"] == v for r in res.values()) for v in ("pass", "fail", "not_processed")}
    why = {k: sum(k in r["reasons"] for r in res.values()) for k in GATING}
    prov.write_record(prov.ROOT / "results/mofchecker.json", stage="s1b_mofchecker", command="bin/run.py mofcheck", tool="MOFChecker", tool_version=ver, inputs=h,
                      output=dict(summary=s, reasons=why, frameworks=res), raw=raws)
    print(s, why, [e for _, e in got if "Error" in e][:2])
