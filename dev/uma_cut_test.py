"""Does UMA give the same interaction energy if only the framework atoms within R of the molecule are kept? Geometries: the binding estimates stored by the screen.
Rule fixed before the first run: a radius may be used if every test geometry stays within 2 kJ/mol of the periodic cell (UMA's own limit against DFT is 5.7 kJ/mol)."""
import sys, json, time, os; from pathlib import Path; import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ase.geometry import cellpar_to_cell
from hmfscreen import ml, prov
from hmfscreen.screen import store, heavy

def cut(sym, X, H, n, R, vacuum=12.0):
    """Framework atoms within R of any atom of the molecule (nearest images and beyond), in a box of their own."""
    G = X[n:]; inv = np.linalg.inv(H); w = 1 / np.linalg.norm(inv, axis=0); m = np.ceil((R + np.ptp(G, axis=0).max()) / w).astype(int); T = np.array(np.meshgrid(*(np.arange(-k, k + 1) for k in m), indexing="ij")).reshape(3, -1).T @ H; c = G.mean(0)
    keep, who = [], []
    for t in T:
        P = X[:n] + t; d = np.linalg.norm(P[:, None] - G[None], axis=2).min(1); k = np.flatnonzero(d <= R); keep.append(P[k]); who += [sym[j] for j in k]
    P = np.vstack([*keep, G]); lo = P.min(0) - vacuum / 2; L = np.ptp(P, axis=0) + vacuum; return [*who, *sym[n:]], P - lo, np.diag(L), len(who)

def energy(sym, X, H, n):
    t = time.time(); r = heavy.uma(sym, H, [X], guest=ml.is_guest(n, len(sym) - n)); return float(r["energy"][0] - r["apart"][0]), time.time() - t

if __name__ == "__main__":
    st = store.reader(prov.ROOT / "results/screen/all/store.sqlite"); J = []
    for g in heavy.GUESTS:
        for i, b in st.all(f"bind_{g}"):
            if "xyz" in b: J.append((f"{ {'Sde1248e48e43794': 'NU-1000', 'S424309cc499cc68': 'hMOF-5053197'}.get(i, i)} {g}", b["symbols"], np.array(b["xyz"]), np.array(cellpar_to_cell(b["cell"])), b["n_host"], b["energy_kJ_mol"]))
    out = {}
    for name, sym, X, H, n, e0 in J:
        e, t = energy(sym, X, H, n); print(f"{name}: periodic {e:.2f} (stored {e0:.2f}), {n} atoms, {t:.0f} s", flush=True); out[name] = dict(periodic=e, atoms=n)
        for R in (8, 10, 12, 14):
            s, P, B, k = cut(sym, X, H, n, R)
            if k > 1000: print("   ", R, k, "atoms, too many"); continue
            c, t = energy(s, P, B, k); out[name][R] = c; print(f"    within {R} A: {k} atoms, {c:.2f}, off by {c - e:+.2f} kJ/mol, {t:.0f} s", flush=True)
    json.dump(out, open(prov.ROOT / "dev/uma_cut_test.json", "w"), indent=1)
