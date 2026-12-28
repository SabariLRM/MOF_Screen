"""Widom insertion of a rigid guest in a rigid, dry framework, fast enough to converge.

Same energy as the RASPA2 set-up in raspa.py: Lennard-Jones truncated at the declared
cutoff without tail correction, Lorentz-Berthelot mixing, Ewald electrostatics.
RASPA2 stays the reference: tests/test_widom.py compares the two.

What this gives is the affinity of an isolated molecule for an empty pore. It is
not an aqueous affinity and is never reported as one.
"""
from __future__ import annotations
import ctypes, math, os, subprocess
import numpy as np
from scipy import constants as C
from scipy.fft import ifftn, next_fast_len
from scipy.ndimage import map_coordinates
from . import prov, raspa

SRC = prov.ROOT / "src/hmfscreen/widom.c"
KE = C.e ** 2 / (4 * math.pi * C.epsilon_0 * C.k) * 1e10          # e^2/(4 pi eps0 kB), K A
ALPHA = 0.30                                                      # 1/A; erfc(0.30 * 12) = 4e-7
UMAX = 1e5                                                        # K; exp(-U/T) is below 1e-140, so an insertion above it counts as zero
BIN = 3.0                                                         # A; neighbour-list bin width
SPACING = 0.35                                                    # A; grid of the smooth reciprocal potential
D, I = np.ctypeslib.ndpointer(np.float64, flags="C"), np.ctypeslib.ndpointer(np.int32, flags="C")


def compiled(src) -> ctypes.CDLL:
    """The shared library built from a C file here, rebuilt whenever the file changes."""
    so = prov.ROOT / f"build/{src.stem}-{prov.sha256(src)[:12]}.so"
    if not so.exists():
        so.parent.mkdir(exist_ok=True); tmp = so.with_suffix(f".{os.getpid()}")
        subprocess.run(["cc", "-O3", "-ffast-math", "-fno-finite-math-only", "-shared", "-fPIC", str(src), "-o", str(tmp), "-lm"], check=True); tmp.replace(so)
    return ctypes.CDLL(str(so))


def library():
    f = compiled(SRC).energies; i, d = ctypes.c_int, ctypes.c_double; f.restype = None
    f.argtypes = [i, D, D, i, D, D, D, D, i, D, D, I, D, d, I, D, I, d, d, d, d, D, D]; return f


def bins(x, lo, hi, width):
    """Sort points into cartesian bins: shape, start index of each bin, order."""
    nb = np.maximum(np.ceil((hi - lo) / width), 1).astype(np.int32); b = np.minimum(((x - lo) / width).astype(int), nb - 1); key = (b[:, 0] * nb[1] + b[:, 1]) * nb[2] + b[:, 2]
    return nb, np.r_[0, np.cumsum(np.bincount(key, minlength=int(np.prod(nb))))].astype(np.int32), np.argsort(key, kind="stable")


def images(h, s, reach):
    """Every periodic image of fractional points s within `reach` of the unit cell's bounding box: points, source index, box."""
    c = np.array([[a, b, c] for a in (0, 1) for b in (0, 1) for c in (0, 1)]) @ h; lo, hi = c.min(0) - reach, c.max(0) + reach; n = np.ceil(reach * np.linalg.norm(np.linalg.inv(h), axis=0)).astype(int) + 1
    im = np.array([[a, b, c] for a in range(-n[0], n[0] + 1) for b in range(-n[1], n[1] + 1) for c in range(-n[2], n[2] + 1)]); x = (s[None] + im[:, None]).reshape(-1, 3) @ h; k = ((x >= lo) & (x <= hi)).all(1)
    return x[k], np.tile(np.arange(len(s)), len(im))[k], lo.astype(float), hi


class Host:
    """A framework with its charges, neighbour bins and reciprocal potential."""

    def __init__(self, f, q=None, cutoff=raspa.CUTOFF, alpha=ALPHA):
        lj = raspa.framework_lj(); self.els = sorted(set(f.sym)); q = f.atoms.info.get("q") if q is None else q
        if q is None or len(q) != f.n: raise ValueError("no charge for every atom")
        if miss := [s for s in self.els if s not in lj]: raise ValueError(f"no Lennard-Jones parameters for {', '.join(miss)}")
        self.lj = [lj[s] for s in self.els]; self.rc, self.alpha = cutoff, alpha
        self.h = np.array(f.cell, float); self.hi = np.linalg.inv(self.h); self.V = abs(np.linalg.det(self.h))
        self.q = np.asarray(q, float) - np.mean(q); s = f.atoms.get_scaled_positions(wrap=True); self.mass = f.atoms.get_masses().sum()
        t = np.array([self.els.index(x) for x in f.sym])
        x, i, self.lo, hi = images(self.h, s, cutoff); self.nb, self.start, o = bins(x, self.lo, hi, BIN)
        self.atoms = np.ascontiguousarray(np.c_[x, self.q[i]][o]); self.types = t[i][o].astype(np.int32)
        self.phi = self.reciprocal(s)

    def reciprocal(self, s):
        """Reciprocal-space Ewald potential, K per elementary charge, on a periodic grid over the unit cell."""
        kmax = 2 * self.alpha * 3.9; L = np.linalg.norm(self.h, axis=1); G = 2 * math.pi * self.hi
        n = np.floor(kmax * L / (2 * math.pi)).astype(int); m = [next_fast_len(int(max(math.ceil(l / SPACING), 2 * k + 1))) for l, k in zip(L, n)]
        ax = [np.exp(-2j * math.pi * np.outer(np.arange(-k, k + 1), s[:, d])) for d, k in enumerate(n)]
        out = np.zeros(m, complex)
        for i, a in zip(range(-n[0], n[0] + 1), ax[0]):
            S = np.einsum("ja,ka,a->jk", ax[1], ax[2], a * self.q, optimize=True)
            J, K = np.meshgrid(np.arange(-n[1], n[1] + 1), np.arange(-n[2], n[2] + 1), indexing="ij"); k = np.stack([np.full_like(J, i), J, K], -1) @ G.T; k2 = (k ** 2).sum(-1)
            w = np.where((k2 > 1e-12) & (k2 < kmax ** 2), np.exp(-k2 / (4 * self.alpha ** 2)) / np.where(k2 > 1e-12, k2, 1), 0)
            out[i, J, K] = 4 * math.pi / self.V * w * S
        return ifftn(out, norm="forward").real * KE

    def energy(self, guest, pos, rot):
        """Host-guest energy in K for each position (cartesian) and rotation matrix; inf where atoms overlap."""
        g = np.array(guest["xyz"], float); g = np.ascontiguousarray(g - g.mean(0)); gq = np.array(guest["charges"], float); n, ng = len(pos), len(g)
        E = np.array([[4 * math.sqrt(a[0] * b[0]) for b in self.lj] for a in guest["lj"]]); S = np.array([[((a[1] + b[1]) / 2) ** 2 for b in self.lj] for a in guest["lj"]])
        u, x = np.empty(n), np.empty((n * ng, 3)); f = library()
        f(n, np.ascontiguousarray(pos), np.ascontiguousarray(rot.reshape(n, 9)), ng, g, gq, E, S, len(self.lj), self.h.copy(), self.hi.copy(), self.nb, self.lo, BIN, self.start, self.atoms, self.types, self.rc, self.alpha, UMAX, KE, u, x)
        ok = np.isfinite(u)
        if ok.any():
            p = x.reshape(n, ng, 3)[ok].reshape(-1, 3) @ self.hi * np.array(self.phi.shape)
            u[ok] += (map_coordinates(self.phi, p.T, order=3, mode="grid-wrap").reshape(-1, ng) * gq).sum(1)
        return u


def rotations(rng, n):
    q = rng.normal(size=(n, 4)); q /= np.linalg.norm(q, axis=1, keepdims=True); w, x, y, z = q.T
    return np.stack([1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w), 2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w), 2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)], -1).reshape(n, 3, 3)


def widom(host: Host, guest: dict, T: float, n: int, seed: int, batch=25000) -> dict:
    """Henry coefficient and adsorption energy from n uniform insertions. n_eff is how many of them the average effectively rests on."""
    rng = np.random.default_rng(seed); blocks = max(8, math.ceil(n / batch)); m = math.ceil(n / blocks); W, WU, sq, free = [], [], 0.0, 0
    for _ in range(blocks):
        u = host.energy(guest, rng.random((m, 3)) @ host.h, rotations(rng, m)); u = u[np.isfinite(u)]; w = np.exp(-u / T)
        W.append(w.sum() / m); WU.append((w * u).sum() / m); sq += (w ** 2).sum(); free += len(u)
    W, WU = np.array(W), np.array(WU); k = 1 / (C.R * T * host.mass / C.N_A * 1e-3 / (host.V * 1e-30)); t = W.sum()                # mol/kg/Pa per unit <W>
    return dict(henry_mol_kg_Pa=float(k * W.mean()), henry_err=float(k * W.std(ddof=1) / math.sqrt(blocks)), u_ads_K=float(WU.sum() / t) if t > 0 else None,
                n_eff=float((t * m) ** 2 / sq) if t > 0 else 0.0, insertions=m * blocks, accepted_fraction=free / (m * blocks), seed=seed)
