#!/usr/bin/env python3
"""Fetch the validation sample of the second open database: 20 hypothetical MOFs of hMOF, drawn at random from MOFX-DB.

    bin/hmof_sample.py [N] [SEED]

Entries are read one by one; the database itself (138,000 structures) is not downloaded. The draw is over the numbers MOFX-DB gives
to hMOF entries; a number that is not an hMOF entry is recorded and passed over. The tabulated pore sizes are kept in the manifest to
compare with Zeo++ afterwards. They are never used as input.
"""
import hashlib, json, random, sys, time, urllib.request
from pathlib import Path
FIRST, LAST, URL = 15338, 149500, "https://mof.tech.northwestern.edu/mofs/{}.json"          # range in which every number probed was an hMOF entry
OUT = Path(__file__).resolve().parents[1] / "data/hmof_sample"


def main(n=20, seed=20261229):
    if (OUT / "manifest.json").exists(): sys.exit(f"{OUT} exists; the sample is fetched once")
    order, got, passed = random.Random(seed).sample(range(FIRST, LAST + 1), 10 * n), [], []; OUT.mkdir(parents=True, exist_ok=True)
    for i in order:
        if len(got) == n: break
        try: r = json.loads(urllib.request.urlopen(urllib.request.Request(URL.format(i), headers={"User-Agent": "python-client", "Accept": "application/json"}), timeout=60).read())
        except Exception as e: passed.append(dict(id=i, why=str(e)[:80])); continue
        if r.get("database") != "hMOF" or not r.get("cif"): passed.append(dict(id=i, why=f"database {r.get('database')}")); continue
        p = OUT / f"{r['name']}.cif"; p.write_text(r["cif"]); got.append(dict(file=p.name, mofx_db_id=i, name=r["name"], url=URL.format(i), sha256=hashlib.sha256(p.read_bytes()).hexdigest(), mofid=r.get("mofid"), mofdb_version=r.get("mofdb_version"), table={k: r.get(k) for k in ("lcd", "pld", "void_fraction", "surface_area_m2g")})); time.sleep(0.2)
    (OUT / "manifest.json").write_text(json.dumps(dict(database="hMOF, hypothetical MOFs assembled by computer (Wilmer 2012, DOI 10.1038/nchem.1192), served by MOFX-DB (Bobbitt 2023, DOI 10.1021/acs.jced.2c00583)", mofdb_version=sorted({g["mofdb_version"] for g in got}), fetched=time.strftime("%Y-%m-%d"), size_of_database="690 pages of 200 entries listed on that day", seed=seed, drawn_from=[FIRST, LAST], passed_over=passed, files=got), indent=1) + "\n")
    print(len(got), "structures in", OUT, "passed over:", passed)


if __name__ == "__main__": main(*map(int, sys.argv[1:3]))
