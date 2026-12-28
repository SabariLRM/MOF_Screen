"""How much more easily HMF fits than levulinic acid, in rigid crystals that pass the acidic-feed filters.

Same random-placement test for both molecules, three rigid shapes each. Writes fit.json. One process.
Reads the main pipeline's records as they stand and changes none of them.
"""
import csv, json, sys, time
from pathlib import Path
from types import SimpleNamespace as NS
import numpy as np
from scipy.spatial.transform import Rotation
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent / "src"))
from hmfscreen import prov
prov.load = lambda p: json.loads((prov.ROOT / p).read_text())["output"]
from hmfscreen import channels, db, guests
from hmfscreen.framework import RVDW, Framework

BATCH, ENOUGH, MOST = 1000, 300, 60_000           # placements per shape and round; fits wanted; most placements per molecule
CHECK = ["2015[Zr][fcu]3[ASR]1", "2020[Cu][tbo]3[ASR]1", "2015[Zn][sod]3[ASR]1", "2019[Zr][csq]3[ASR]1"]


def shapes(name):
    out = []
    for k in range(3):
        m = guests.model(name, k); x = np.array(m["xyz"], float); out.append(NS(xyz=x - x.mean(0), r=np.array([RVDW[s] for s in m["symbols"]])))
    return out


def fit(f, G, rng):
    pore = channels.Pore(f, max(G, key=lambda g: np.linalg.norm(g.xyz, axis=1).max())); good = tries = 0
    while tries < MOST and good < ENOUGH:
        for g in G:
            c = rng.random((BATCH, 3)) @ f.cell; tries += BATCH; c = c[pore.tree.query(c)[0] > 1.2]
            if len(c): good += int(pore.free(np.einsum("nij,kj->nki", Rotation.random(len(c), random_state=int(rng.integers(2**31))).as_matrix(), g.xyz) + c[:, None]).sum())
    return good, tries


if __name__ == "__main__":
    R = csv.DictReader(open(HERE / "snapshot_shortlist_A.csv")); ids = list(dict.fromkeys(CHECK + [r["database_id"] for r in R if r["list"] in ("supported", "contested") and r["database_id"] not in ("None", "")])); H, L = shapes("HMF"), shapes("levulinic_acid")
    p = HERE / "fit.json"; out = json.loads(p.read_text()) if p.exists() else {}; t = time.time(); print(len(ids), "frameworks", flush=True)
    for n, i in enumerate(ids, 1):
        if i in out: continue
        rng = np.random.default_rng(3); f = Framework(prov.ROOT / db.cif(i)); a, b = fit(f, H, rng), fit(f, L, rng); out[i] = dict(HMF=a, levulinic_acid=b); p.write_text(json.dumps(out, indent=0))
        if n < 6 or n % 20 == 0: print(n, i, a, b, round(time.time() - t), "s", flush=True)
