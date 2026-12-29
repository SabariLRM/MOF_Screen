#!/usr/bin/env python3
"""Do the files of the frameworks that rank high hold the whole published crystal? Compared with the Crystallography Open Database, one entry at a time.

    bin/cod_check.py --first 400            those of the first 400 frameworks in results/screen/all/ranking.csv that no second source confirms
    bin/cod_check.py --list ids.json        the structures named in a JSON list instead

For each crystal the database is asked for entries with its metal and cell volume. An entry counts as the same crystal if all three cell lengths agree within
1.5 %, its metals are the same, and carbon and nitrogen per metal agree within 3 %. The number of metal atoms per volume is then compared. Everything
is kept in data/cod/compared.json, and a crystal that was looked up once is not asked for again. The screen reads that file: see Screen.incomplete()
and Screen.second(). Only single entries are read; the database itself is not downloaded.
"""
import argparse, csv, datetime as dt, io, json, re, sys, time, urllib.parse, urllib.request
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import gemmi, numpy as np, spglib
from hmfscreen import prov
from hmfscreen.framework import NONMETAL
from hmfscreen.screen import evidence, store

SITE = "https://www.crystallography.net/cod/result?"; CELL, PROPORTION, PAUSE = 0.015, 0.03, 1.5


def standard(path) -> tuple:
    """Cell lengths of the conventional cell and its volume, from a supplied file with its full symmetry found again."""
    s = gemmi.make_small_structure_from_block(gemmi.cif.read(str(path)).sole_block()); c = s.cell; at = [(x.fract.x, x.fract.y, x.fract.z, x.element.atomic_number) for x in s.get_all_unit_cell_sites()]
    if len(at) < 6000 and (d := spglib.get_symmetry_dataset((np.array(c.orth.mat.tolist()).T, [a[:3] for a in at], [a[3] for a in at]), symprec=0.1)) is not None: L = np.array(d.std_lattice); return sorted(np.linalg.norm(L, axis=1).tolist()), abs(float(np.linalg.det(L)))
    return sorted((c.a, c.b, c.c)), c.volume


def ask(volume, metal) -> list | None:
    """All entries with this metal and about this volume. None if the site did not answer."""
    q = urllib.parse.urlencode(dict(format="csv", vmin=round(volume * 0.97, 1), vmax=round(volume * 1.03, 1), el1=metal))
    for k in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(SITE + q, headers={"User-Agent": "python-urllib"}), timeout=60) as r: t = r.read().decode("utf8", "replace")
            return list(csv.DictReader(io.StringIO("\n".join(l for l in t.splitlines() if l.strip() and not l.startswith("#")))))
        except Exception: time.sleep(6 * (k + 1))
    return None


def count(formula) -> dict: return {e: float(n or 1) for e, n in re.findall(r"([A-Z][a-z]?)([\d.]*)", (formula or "").replace("-", " "))}
def metals(f) -> dict: return {e: n for e, n in f.items() if e not in NONMETAL and e != "D"}


def same(mine, cell, r) -> float | None:
    """How far an entry's cell is from the file's, or None if it is another compound."""
    try: o = sorted(float(r[k]) for k in "abc"); vol = float(r["vol"])
    except (ValueError, TypeError): return None
    f = count(r["cellformula"]) or count(r["formula"]); far = max(abs(a / b - 1) for a, b in zip(cell, o)); a, b = metals(mine), metals(f); share = lambda d, m, e: d.get(e, 0) / sum(m.values())
    if far > CELL or set(a) != set(b) or not vol: return None
    return far if all(abs(share(mine, a, e) - share(f, b, e)) <= PROPORTION * max(share(mine, a, e), 1) for e in "CN") else None


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0]); p.add_argument("--first", type=int, default=400); p.add_argument("--list"); p.add_argument("--store", default=str(prov.ROOT / "results/screen/all/store.sqlite")); a = p.parse_args(); st = store.reader(a.store)
    ids = json.loads(Path(a.list).read_text()) if a.list else [r["mof_id"] for r in list(csv.DictReader(open(prov.ROOT / "results/screen/all/ranking.csv")))[:a.first] if not r["whole_crystal_confirmed_by"]]; clean = {}; want = set(ids); files = {}
    for s, c in st.all("clean"):
        if c.get("cid") in want and c.get("metals"): clean[s] = c
    for r in st.files():
        if r["sha"] in clean: files.setdefault(clean[r["sha"]]["cid"], {}).setdefault(evidence.crystal(r["ref"]), r)
    out = json.loads(evidence.COD.read_text()) if evidence.COD.exists() else dict(source="Crystallography Open Database, https://www.crystallography.net/cod/", rule=f"cell lengths within {CELL:.1%}, the same metals, carbon and nitrogen per metal within {PROPORTION:.0%}; share = metal atoms per volume in the supplied file over those in the entry", crystals={}, no_entry={}); t0 = time.time()
    for n, i in enumerate(ids, 1):
        for k, r in list(files.get(i, {}).items())[:4]:
            if not k or k in out["crystals"] or k in out["no_entry"]: continue
            c = clean[r["sha"]]; mine = count(c["cell_formula"]) if c.get("cell_formula") else count(c["formula"]); m = sum(c["metals"].values()) / c["volume"]
            try: cell, vol = standard(prov.ROOT / r["path"])
            except Exception as e: print(f"{n} {k}: {type(e).__name__} {e}"); continue
            L = ask(vol, max(c["metals"], key=c["metals"].get)); time.sleep(PAUSE); today = dt.date.today().isoformat()
            if L is None: print(f"{n} {k}: no answer"); continue
            hit = min(((d, x) for x in L if (d := same(mine, cell, x)) is not None), key=lambda t: (t[1]["doi"].lower() != (r["doi"] or "").lower(), t[0]), default=None)
            if hit is None: out["no_entry"][k] = dict(file=r["path"], volume_A3=round(vol, 1), looked_up=today)
            else:
                x = hit[1]; f = count(x["cellformula"]) or {e: v * float(x["Z"] or 1) for e, v in count(x["formula"]).items()}; theirs = sum(metals(f).values()); v = float(x["vol"]); have = m * v
                out["crystals"][k] = dict(file=r["path"], entry=x["file"], doi=x["doi"].lower() or None, title=" ".join((x["title"] or "").split())[:200] or None, metals_in_file=round(have, 1) if abs(have - round(have)) > 0.05 else round(have), metals_in_entry=round(theirs, 1) if abs(theirs - round(theirs)) > 0.05 else round(theirs), share=round(have / theirs, 3), entry_volume_A3=v, cell_differs_by=round(hit[0], 4), looked_up=today)
                print(f"{n} {k}: entry {x['file']}, share {have / theirs:.2f}, {x['doi']}", flush=True)
            evidence.COD.parent.mkdir(parents=True, exist_ok=True); prov.write_json(evidence.COD, out)
    low = {k: v["share"] for k, v in out["crystals"].items() if v["share"] < 0.95}; print(f"{len(out['crystals'])} crystals with an entry, {len(out['no_entry'])} without; {time.time() - t0:.0f} s. Files that hold less than the entry: {low or 'none'}")


if __name__ == "__main__": main()
