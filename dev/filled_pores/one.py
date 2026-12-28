"""At most one molecule: the mean number is exactly x/(1+x), x = K f M."""
import sys, math, time, pickle; sys.path.insert(0, "/Users/user45/Documents/mof-hmf/src"); sys.path.insert(0, "/private/tmp/scratchpad/gcmc")
import numpy as np
from hmfscreen import gcmc, sampling, guests, prov, db, validate
from explore import sites
from concurrent.futures import ProcessPoolExecutor
def job(a):
    tag, path, T, K, seed, s = a; h = sampling.host(path); M = [guests.model("HMF", i) for i in range(3)]; S = gcmc.System(h, M); w = np.array([.595, .184, .221]); f = 1.0 / (sum(k * q for k, q in zip(K, w)) * S.mass / 1000); n, st = [], None
    for b in range(6): tr, st, c = S.run(gcmc.lnz(f * w, S.V, T), T, gcmc.draw(h, M, s, 50_000, seed + b), s, 400_000, 40, seed + b, state=st, nmax=1); n.append(tr[:, 0].mean())
    return f"{tag}: one molecule at most, mean {np.mean(n):.3f} +/- {np.std(n, ddof=1) / math.sqrt(6):.3f}, exact 0.500; accepted {(c[1::2] / c[::2]).round(4)}"
if __name__ == "__main__":
    J = []
    with ProcessPoolExecutor(2) as ex:
        for tag, path, T, rec in (("ZIF-8", db.cif(validate.ZIF8), 298.0, prov.load("results/validation_zif8.json")["models"]["this work's charges"]["conformers"]), ("NU-1000", validate.STRUCTURES["as_measured"](), 297.0, __import__("json").load(open("results/validation.json"))["output"]["structures"]["as_measured"]["conformers"])): J.append((tag, path, T, [c["henry_mol_kg_Pa"] for c in rec], 40, sites(path, tag, T, ex))); print(tag, "stored Henry coefficients", [(c["henry_mol_kg_Pa"], c["henry_err"]) for c in rec], flush=True)
        for r in ex.map(job, J): print(r, flush=True)
