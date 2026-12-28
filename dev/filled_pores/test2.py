"""Three known answers for the new kernel: non-interacting atoms, the empty-pore limit for HMF, and RASPA for CO2 and formic acid."""
import os, re, subprocess, sys, time, math; sys.path.insert(0, "/Users/user45/Documents/mof-hmf/src")
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path
import numpy as np
from hmfscreen import gcmc, sampling, guests, db, widom, prov, raspa
from hmfscreen.framework import Framework
T = 298.0; path = db.cif("2015[Zn][sod]3[ASR]1"); X = Path("/private/tmp/scratchpad/gcmc/x")
CO2 = dict(symbols=["O", "C", "O"], charges=[-0.3256, 0.6512, -0.3256], lj=[(85.671, 3.017), (29.933, 2.745), (85.671, 3.017)], xyz=[[0, 0, 1.149], [0, 0, 0], [0, 0, -1.149]], bonds=[[0, 1], [1, 2]], critical=(304.1282, 7377300.0, 0.22394))
def kernel(M, f, w, blocks, steps, seed, workers=1):
    h = sampling.host(path); S = gcmc.System(h, M); t = time.time()
    with ProcessPoolExecutor(2) as ex: sites = [sampling.find_sites(ex, path, m, T, seed + 1000 * k, n=100_000, workers=2) for k, m in enumerate(M)]
    n, st, a = [], None, 0
    for b in range(blocks + 1):
        pools = gcmc.draw(h, M, sites, 50_000, seed + 77 * b); tr, st, c = S.run(gcmc.lnz(f * np.asarray(w), S.V, T), T, pools, sites, steps, 50, seed + b, state=st)
        if b: n.append(tr[:, 0].mean()); a = a + c
    return np.mean(n), np.std(n, ddof=1) / math.sqrt(blocks), a, time.time() - t, S
def rasp(name, m, f, cycles):
    F = Framework(prov.ROOT / path); d = X / f"{name}_{f:g}"; d.mkdir(exist_ok=True); raspa.write_mixture(d, F, F.atoms.info["q"], {name: (m, f)}, cycles, T); t = time.time()
    subprocess.run([str(raspa.HOME / "bin/simulate"), "simulation.input"], cwd=d, env=dict(os.environ, RASPA_DIR=str(raspa.HOME), DYLD_LIBRARY_PATH=str(raspa.HOME / "lib")), capture_output=True, text=True)
    o = next((d / "Output/System_0").glob("*.data")).read_text(); m = re.search(r"Average loading absolute \[molecules/unit cell\]\s+([\d.eE+-]+)\s+\+/-\s+([\d.eE+-]+)", o); return float(m[1]) * 8, float(m[2]) * 8, time.time() - t
def job(j):
    k, *a = j
    if k == "atom":
        m = dict(symbols=["He"], charges=[0.0], lj=[(0.0, 3.0)], xyz=[[0, 0, 0]]); h = sampling.host(path); S = gcmc.System(h, [m]); f = 4 * widom.C.k * T / (S.V * 1e-30); rng = np.random.default_rng(3); free = np.isfinite(h.energy(m, rng.random((200_000, 3)) @ h.h, widom.rotations(rng, 200_000))).mean()
        n, e, c, t, S = kernel([m], f, [1.0], 8, 100_000, 11); return f"non-interacting atoms: {n:.3f} +/- {e:.3f}, expected {4 * free:.3f}; {t:.0f} s"
    if k == "limit":
        M = [guests.model("HMF", i) for i in range(3)]; z = prov.load("results/validation_zif8.json")["models"]["this work's charges"]["conformers"]; w = np.array([.595, .184, .221]); K = sum(c["henry_mol_kg_Pa"] * a for c, a in zip(z, w)); S = gcmc.System(sampling.host(path), M); f = 0.1 / (K * S.mass / 1000)
        n, e, c, t, S = kernel(M, f, w, 8, 200_000, 21); return f"HMF, empty-pore limit: {n:.4f} +/- {e:.4f}, Henry's law gives 0.1000; accepted {c[1::2]} of {c[::2]}; {t:.0f} s"
    name, f, steps, cycles = a; m = CO2 if name == "CO2" else guests.model("formic_acid"); 
    with ThreadPoolExecutor(1) as ex: r = ex.submit(rasp, name, m, f, cycles); n, e, c, t, S = kernel([m], f, [1.0], 8, steps, 31); r = r.result()
    return f"{name} at {f:g} Pa: kernel {n:.2f} +/- {e:.2f} ({t:.0f} s), RASPA {r[0]:.2f} +/- {r[1]:.2f} ({r[2]:.0f} s); accepted {c[1::2]} of {c[::2]}"
if __name__ == "__main__":
    with ThreadPoolExecutor(3) as ex:
        import multiprocessing as mp
        for r in ex.map(job, [("atom",), ("limit",), ("mol", "CO2", 1e6, 200_000, 2000), ("mol", "formic_acid", 1000.0, 200_000, 2000)]): print(r, flush=True)
