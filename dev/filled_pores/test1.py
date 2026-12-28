import sys, time, math; sys.path.insert(0, "/Users/user45/Documents/mof-hmf/src")
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from hmfscreen import gcmc, sampling, guests, db, widom, prov
from scipy.special import erfc
KE = widom.KE
def ewald(q, x, H, mol, a=0.35, rc=11.9, kmax=4.2):
    """Coulomb energy between different molecules and their images, K: full Ewald sum minus each molecule on its own."""
    V = abs(np.linalg.det(H)); G = 2 * np.pi * np.linalg.inv(H).T; n = np.ceil(kmax * np.linalg.norm(H, axis=1) / (2 * np.pi)).astype(int); m = np.stack(np.meshgrid(*[np.arange(-i, i + 1) for i in n], indexing="ij"), -1).reshape(-1, 3); k = m @ G; k2 = (k ** 2).sum(1); g = (k2 > 1e-9) & (k2 < kmax ** 2); k, k2 = k[g], k2[g]
    def total(q, x):
        S = np.exp(1j * (k @ x.T)) @ q; E = 2 * np.pi / V * (np.exp(-k2 / (4 * a * a)) / k2 * abs(S) ** 2).sum() - a / math.sqrt(np.pi) * (q ** 2).sum()
        d = x[:, None] - x[None]; f = d @ np.linalg.inv(H); f -= np.rint(f); r = np.linalg.norm(f @ H, axis=2); np.fill_diagonal(r, 1e9); w = np.where(r < rc, erfc(a * r) / r, 0); return KE * (E + 0.5 * (q[:, None] * q[None] * w).sum())
    return total(q, x) - sum(total(q[mol == i], x[mol == i]) for i in np.unique(mol))
if __name__ == "__main__":
    path = db.cif("2015[Zn][sod]3[ASR]1"); h = sampling.host(path); M = [guests.model("HMF", k) for k in range(3)]; S = gcmc.System(h, M); print("cells", S.cells, "V", round(S.V), "mass", round(S.mass)); T = 298.0
    with ProcessPoolExecutor(2) as ex: sites = [sampling.find_sites(ex, path, m, T, 77 + 1000 * k, n=100_000, workers=4) for k, m in enumerate(M)]
    t = time.time(); pools = gcmc.draw(h, M, sites, 200_000, 5); print("pool", [len(u) for u in pools[2]], round(time.time() - t, 1), "s")
    hyd = prov.load("results/hydration.json")["guests"]["HMF"]; e = np.array([g["gas_Eh"] for g in hyd]); w = np.exp(-(e - e.min()) * 627.509474 * 4184 / (8.314462618 * T)); w /= w.sum()
    # empty-pore limit: the loading at a tiny fugacity against the stored Henry coefficients
    z = prov.load("results/validation_zif8.json")["models"]["this work's charges"]["conformers"]; f = 2e-6; want = sum(c["henry_mol_kg_Pa"] * f * a for c, a in zip(z, w)) * S.mass / 1000
    t = time.time(); tr, st, c = S.run(gcmc.lnz(f * w, S.V, T), T, pools, sites, 1_000_000, 100, 3); print("empty-pore limit: molecules", tr[:, 0].mean(), "expected", want, "time", round(time.time() - t, 1), "accepted/tried", c[1::2], c[::2])
    # a filled pore: speed and electrostatics
    t = time.time(); tr, st, c = S.run(gcmc.lnz(2.0 * w, S.V, T), T, pools, sites, 400_000, 4000, 4); print("filled: molecules", tr[::10, 0], "time", round(time.time() - t, 1), "accepted/tried", c[1::2], c[::2]); P, R, K = st; print("energies per molecule, kJ/mol: host", tr[-1, 1] / tr[-1, 0] * 8.314e-3, "guests", tr[-1, 2] / tr[-1, 0] * 8.314e-3)
    g = S.keep["g"]; X = np.concatenate([p + x @ r.reshape(3, 3).T for p, r, x in ((P[i], R[i], g[K[i]]) for i in range(len(P)))]); q = np.concatenate([S.keep["q"][k] for k in K]); mol = np.repeat(np.arange(len(P)), 15); H = S.keep["H"]
    lj = np.array([t for m in M for t in m["lj"]]).reshape(3, 15, 2); L = np.concatenate([lj[k] for k in K]); d = X[:, None] - X[None]; f = d @ np.linalg.inv(H); f -= np.rint(f); r = np.linalg.norm(f @ H, axis=2); np.fill_diagonal(r, 1e9); r[mol[:, None] == mol[None]] = 1e9
    s6 = (((L[:, None, 1] + L[None, :, 1]) / 2) / r) ** 6; lje = 0.5 * np.where(r < 12, 4 * np.sqrt(L[:, None, 0] * L[None, :, 0]) * s6 * (s6 - 1), 0).sum(); ew = ewald(q, X, H, mol); u, gg = S.energies(P, R, K); print("guests, kJ/mol per molecule: kernel", gg / len(P) * 8.314e-3, "Lennard-Jones", lje / len(P) * 8.314e-3, "+ full Ewald", ew / len(P) * 8.314e-3, "=", (lje + ew) / len(P) * 8.314e-3); print("trace end agrees", abs(gg - tr[-1, 2]) < 1e-6, abs(u.sum() - tr[-1, 1]) < 1e-6)
