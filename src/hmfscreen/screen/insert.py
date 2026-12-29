"""The insertion energies of the original pipeline (widom.Host), computed about ten times as fast.

The sums are the same: Lennard-Jones truncated at the declared cutoff without tail correction, Lorentz-Berthelot mixing, Ewald
electrostatics, a rigid dry framework. More of the Coulomb sum is done in reciprocal space, where it is cheap, and the loops are arranged so that the
compiler can work on several atoms at once. With the same random numbers both give the same Henry coefficient; tests/test_screen.py compares them.
The original stays as it is: earlier results are hashed against it.
"""
from __future__ import annotations
import ctypes, functools, math
from pathlib import Path
import numpy as np
from scipy.fft import ifftn, next_fast_len
from scipy.ndimage import spline_filter
from .. import widom

SRC = Path(__file__).with_name("insert.c")
SPLIT = (50_000.0, (0.50, 7.0, 0.21), (widom.ALPHA, None, widom.SPACING))          # cells up to this volume (A^3): Ewald's alpha (1/A), cutoff of the charges (A), grid of the smooth part (A); larger cells as in the original, whose coarser grid needs less memory
F, D, I = (np.ctypeslib.ndpointer(t, flags="C") for t in (np.float32, np.float64, np.int32))


@functools.lru_cache
def library():
    f = widom.compiled(SRC).insertions; i, d = ctypes.c_int, ctypes.c_double; f.restype = None
    f.argtypes = [i, D, D, i, D, D, I, i, F, F, D, D, I, D, d, I, F, F, F, F, d, d, d, d, d, D, I, D]; return f


class Host(widom.Host):
    """A framework with its charges, ready for insertions."""

    def __init__(self, f, q=None):
        a, self.rq, self.spacing = SPLIT[1] if abs(np.linalg.det(np.array(f.cell, float))) <= SPLIT[0] else SPLIT[2]
        super().__init__(f, q, alpha=a); self.rq = self.rq or self.rc; self.phi = np.ascontiguousarray(spline_filter(self.phi, order=3, mode="grid-wrap"))
        self.x, self.y, self.z = (np.ascontiguousarray(self.atoms[:, d] - self.lo[d], np.float32) for d in range(3)); self.aq = np.ascontiguousarray(self.atoms[:, 3], np.float32)

    def reciprocal(self, s):
        """widom.Host.reciprocal() on this grid, with half of the wave vectors: the other half are complex conjugates."""
        kmax = 2 * self.alpha * 3.9; L = np.linalg.norm(self.h, axis=1); G = 2 * math.pi * self.hi
        n = np.floor(kmax * L / (2 * math.pi)).astype(int); m = [next_fast_len(int(max(math.ceil(l / self.spacing), 2 * k + 1))) for l, k in zip(L, n)]
        ax = [np.exp(-2j * math.pi * np.outer(np.arange(-k, k + 1), s[:, d])) for d, k in enumerate(n)]; out = np.zeros(m, complex)
        J, K = np.meshgrid(np.arange(-n[1], n[1] + 1), np.arange(-n[2], n[2] + 1), indexing="ij")
        for i in range(n[0] + 1):
            k = np.stack([np.full_like(J, i), J, K], -1) @ G.T; k2 = (k ** 2).sum(-1); ok = (k2 > 1e-12) & (k2 < kmax ** 2)
            if not ok.any(): continue
            S = (ax[1] * (ax[0][n[0] + i] * self.q)) @ ax[2].T
            out[i, J, K] = (1 if i == 0 else 2) * 4 * math.pi / self.V * np.where(ok, np.exp(-k2 / (4 * self.alpha ** 2)) / np.where(ok, k2, 1), 0) * S
        return ifftn(out, norm="forward").real * widom.KE

    def energy(self, guest, pos, rot):
        """Host-guest energy in K for each position (cartesian) and rotation matrix; inf where atoms overlap."""
        g = np.array(guest["xyz"], float); g = np.ascontiguousarray(g - g.mean(0)); ng, n, na = len(g), len(pos), len(self.x); L = [(e, s) for e, s in guest["lj"] if e > 0]
        site = np.cumsum([e > 0 for e, _ in guest["lj"]]).astype(np.int32) - 1; site[[e <= 0 for e, _ in guest["lj"]]] = -1
        shape = len(L), len(self.lj); u = np.empty(n)
        E = np.array([[4 * math.sqrt(e * b[0]) for b in self.lj] for e, _ in L], np.float32).reshape(shape)[:, self.types]; S = np.array([[((s + b[1]) / 2) ** 2 for b in self.lj] for _, s in L], np.float32).reshape(shape)[:, self.types]
        library()(n, np.ascontiguousarray(pos, float), np.ascontiguousarray(rot, float).reshape(n, 9), ng, g, np.array(guest["charges"], float), site, na, np.ascontiguousarray(E), np.ascontiguousarray(S), self.h.copy(), self.hi.copy(), self.nb, self.lo, widom.BIN, self.start,
                  self.x, self.y, self.z, self.aq, self.rc, self.rq, self.alpha, widom.UMAX, widom.KE, self.phi, np.array(self.phi.shape, np.int32), u)
        return u
