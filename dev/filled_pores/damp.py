"""Which damping makes the short-range Coulomb sum closest to the full Ewald sum, on filled ZIF-8 arrangements?"""
import sys, math; sys.path.insert(0, "/Users/user45/Documents/mof-hmf/src"); sys.path.insert(0, "/private/tmp/scratchpad/gcmc")
import numpy as np
from scipy.special import erfc
from hmfscreen import gcmc, sampling, guests, db, widom
from test1 import ewald, KE
path = db.cif("2015[Zn][sod]3[ASR]1"); h = sampling.host(path); M = [guests.model("HMF", k) for k in range(3)]; S = gcmc.System(h, M); T = 298.0; H = S.keep["H"]; g, Q = S.keep["g"], S.keep["q"]
pools = gcmc.draw(h, M, [None] * 3, 100_000, 5); one = np.zeros((3, 1, 3)), np.tile(np.eye(3)[None, None], (3, 1, 1, 1)).reshape(3, 1, 9)
sites = [(np.zeros((1, 3)), np.eye(3)[None].reshape(1, 9)) for _ in M]; import hmfscreen.sampling as sm; keep = sm.FLAT; sm.FLAT = 1.0 - 1e-12     # uniform proposals only
w = np.array([.6, .2, .2]); out = []
for seed, f in ((1, 2.0), (2, 2.0), (3, 0.05)):
    st = None
    for n in range(3):
        tr, st, c = S.run(gcmc.lnz(f * w, S.V, T), T, pools, sites, 60_000, 6000, 10 * seed + n, state=st); P, R, K = st
        if len(P) < 2: continue
        X = np.concatenate([p + g[k] @ r.reshape(3, 3).T for p, r, k in zip(P, R, K)]); q = np.concatenate([Q[k] for k in K]); mol = np.repeat(np.arange(len(P)), 15); d = X[:, None] - X[None]; fr = d @ np.linalg.inv(H); fr -= np.rint(fr); r = np.linalg.norm(fr @ H, axis=2); np.fill_diagonal(r, 1e9); r[mol[:, None] == mol[None]] = 1e9; qq = q[:, None] * q[None]; full = ewald(q, X, H, mol)
        def dsf(a, c=11.97): e = erfc(a * c) / c; F = e / c + 2 * a / math.sqrt(math.pi) * math.exp(-a * a * c * c) / c; return KE * 0.5 * np.where(r < c, qq * (erfc(a * r) / r - e + F * (r - c)), 0).sum()
        out.append([len(P), full / len(P) * 8.314e-3, *[(dsf(a) - full) / len(P) * 8.314e-3 for a in (1e-6, .05, .1, .15, .2, .25)]])
print("molecules, Ewald kJ/mol per molecule, then error of the short-range sum at damping 0, 0.05, 0.10, 0.15, 0.20, 0.25"); print(np.array(out).round(2))
