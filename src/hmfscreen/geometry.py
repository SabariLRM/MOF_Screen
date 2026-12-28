"""Stage 2: pore admission.

Diameters come from the CoRE MOF 2024 table (Zeo++). Their origin is checked by
re-executing Zeo++ on the benchmark frameworks and on a seeded random sample.
"""
from __future__ import annotations
import shutil, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from . import db, identity, prov

ZEO = prov.ROOT / "opt/zeo++-0.3/network"


def zeo_res(coreid: str) -> dict:
    """LCD, PLD, LFPD from `network -ha -res`, exactly as the database computed them."""
    with tempfile.TemporaryDirectory() as t:
        shutil.copy(prov.ROOT / db.cif(coreid), f"{t}/s.cif")
        r = subprocess.run([str(ZEO), "-ha", "-res", "s.res", "s.cif"], cwd=t, capture_output=True, text=True)
        p = Path(t, "s.res")
        if not p.exists():
            return dict(coreid=coreid, lcd=None, pld=None, error=(r.stdout + r.stderr)[-200:])
        return dict(coreid=coreid, raw=p.read_text().strip(), **parse_res(p.read_text()))


def parse_res(txt: str) -> dict:
    """Zeo++ .res line: name, largest cavity, pore-limiting diameter, largest sphere on the free path."""
    lcd, pld, lfpd = map(float, txt.split()[1:4])
    return dict(lcd=lcd, pld=pld, lfpd=lfpd)


def admit(pld: float, lo: float, hi: float, flexible: dict | None) -> str:
    if pld >= hi: return "admits"
    if pld >= lo: return "band"
    return "admits_flexible" if flexible else "rejected"


def reexecute(n: int, workers: int) -> dict:
    t = db.table(); rng = np.random.default_rng(20261228)
    bench = [b["coreid"] for b in prov.cfg("benchmark")["frameworks"] if b.get("coreid")]
    ids = list(dict.fromkeys(bench + list(rng.choice(t.index, n, replace=False))))
    with ThreadPoolExecutor(workers) as ex:
        out = list(ex.map(zeo_res, ids))
    for o in out:
        o["db_pld"], o["db_lcd"] = float(t.loc[o["coreid"], "pld"]), float(t.loc[o["coreid"], "lcd"])
        o["agrees"] = o["pld"] is not None and round(o["pld"], 5) == round(o["db_pld"], 5)
    return dict(n=len(out), agree=sum(o["agrees"] for o in out), rows=out)


def main(args):
    if args[:1] == ["reexecute"]:
        n = int(args[1]) if len(args) > 1 else 60
        with prov.exclusive("geometry reexecute"): o = reexecute(n, workers=7)
        prov.write_record(prov.ROOT / "results/geometry_reexecution.json", stage="s2_geometry",
            command=f"bin/run.py geometry reexecute {n}", tool="Zeo++", tool_version="0.3",
            inputs=["opt/zeo++-0.3/network", "src/hmfscreen/geometry.py", f"{db.BASE}/ASR_data_SI_20250204.csv", *(f"config/benchmark.yaml#frameworks/{b['name']}/coreid" for b in prov.cfg("benchmark")["frameworks"] if b.get("coreid"))], output=o)
        print(o["agree"], "of", o["n"], "reproduce;", [r for r in o["rows"] if not r["agrees"]][:5]); return
    env = prov.load("results/target.json")["envelope_over_conformers"]
    lo, hi = env["min_vdw_width_A"][0], env["min_projection_circle_diameter_A"][0]
    prov.threshold("hmf_thickness"); prov.threshold("hmf_min_projection_circle")
    c = prov.cfg("flexible"); flex, seen = (identity.spread({f["coreid"]: f for f in c[k]}) for k in ("frameworks", "larger_guest_reported")); t = db.table()
    rows = {i: dict(pld=float(p), lcd=float(l), verdict=admit(p, lo, hi, flex.get(i)),
                    flexible_evidence=(flex[i]["doi"] if i in flex else None))
            for i, p, l in zip(t.index, t.pld, t.lcd)}
    for i, r in rows.items():                     # a framework crystallised both open and closed is judged on its open form
        if r["verdict"] == "rejected" and (up := [j for j in identity.groups()[i] if rows[j]["pld"] >= lo]): r.update(verdict="closed_form", open_copy=max(up, key=lambda j: rows[j]["pld"]))
    for i, r in rows.items():                     # rejected, with a published reason to doubt it
        if r["verdict"] == "rejected" and i in seen: r["doubt"] = dict(doi=seen[i]["doi"], text=f"its paper reports uptake of {seen[i]['guest']} ({seen[i]['why_not']})")
    counts = {v: sum(r["verdict"] == v for r in rows.values()) for v in ("admits", "band", "admits_flexible", "closed_form", "rejected")}
    prov.write_record(prov.ROOT / "results/geometry.json", stage="s2_geometry", command="bin/run.py geometry",
        tool="Zeo++ (values tabulated by CoRE MOF 2024)", tool_version="0.3",
        inputs=["results/target.json", "results/identity.json", "config/flexible.yaml", "src/hmfscreen/geometry.py", f"{db.BASE}/ASR_data_SI_20250204.csv", f"{db.BASE}/ION_data_SI_20250204.csv"],
        output=dict(lower_A=lo, upper_A=hi, counts=counts, frameworks=rows))
    print(f"band {lo:.2f}-{hi:.2f} A", counts)
