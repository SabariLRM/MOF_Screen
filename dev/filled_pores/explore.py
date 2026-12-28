import sys, time, pickle; sys.path.insert(0, "/Users/user45/Documents/mof-hmf/src")
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from hmfscreen import gcmc, sampling, guests, prov, db, validate
X = Path("/private/tmp/scratchpad/gcmc")
def sites(path, tag, T, ex):
    p = X / f"sites_{tag}.pkl"
    if not p.exists(): p.write_bytes(pickle.dumps([sampling.find_sites(ex, path, guests.model("HMF", k), T, 77 + 1000 * k, n=200_000, workers=4) for k in range(3)]))
    return pickle.loads(p.read_bytes())
if __name__ == "__main__":
    tag, workers, blocks, steps = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); CS = [float(x) for x in sys.argv[5].split(",")]; path = {"ZIF-8": db.cif(validate.ZIF8), "NU-1000": validate.STRUCTURES["as_measured"]()}[tag]; T = {"ZIF-8": 298.0, "NU-1000": 297.0}[tag]; hyd = prov.load("results/hydration.json")["guests"]["HMF"]; mw = gcmc.guests_mw(); f = lambda c: gcmc.fugacities(c, hyd, T, mw)
    with ProcessPoolExecutor(workers) as ex:
        t = time.time(); s = sites(path, tag, T, ex); print("sites", round(time.time() - t), "s", flush=True); t = time.time()
        full = ex.submit(gcmc.run, (path, s, f(1e6), T, None, 4, steps, 50_000, 5)).result(); print("filled pore:", full["blocks"][:, 0].round(1), "molecules =", round(full["blocks"][-1, 0] * full["mg_g"]), "mg/g;", round(time.time() - t), "s", flush=True)
        J = {(c, st): ex.submit(gcmc.run, (path, s, f(c), T, None if st == "empty" else full["state"], blocks, steps, 50_000, 100 + i)) for i, (c, st) in enumerate((c, st) for c in CS for st in ("empty", "filled"))}
        for (c, st), r in J.items(): r = r.result(); print(f"{c:8.3g} g/L  f {f(c).sum():.2e} Pa  {st:6s}", (r["blocks"][:, 0] * r["mg_g"]).round(0), "mg/g; last half", round(r["blocks"][blocks // 2:, 0].mean() * r["mg_g"], 1), " accepted", np.round(r["accepted"], 4), f"{time.time() - t:.0f} s", flush=True)
