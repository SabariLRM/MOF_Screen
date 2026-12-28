"""Stage 6e: HMF isotherms with the pores as full as they were in the experiments.

The slope test of stage 6 (validate.py) puts one molecule into an empty pore. The measured points it is compared
with come from pores that already hold HMF. Here the same energy model fills the pore at each concentration:
grand canonical Monte Carlo of HMF's three rigid conformers in the rigid, dry framework. The fugacity comes from the
concentration and the SMD hydration energies, as in stage 6, so desolvation is counted once and in the same place.

Each concentration is run twice, from an empty and from a filled pore. If the two disagree, the run has not converged.
"""
from __future__ import annotations
import ctypes, functools, hashlib, math, os, subprocess
import numpy as np
from scipy.ndimage import spline_filter
from . import guests, prov, raspa, sampling, validate, widom
from .widom import D, I, KE, BIN, C as SI

SRC = [prov.ROOT / f"src/hmfscreen/{n}.c" for n in ("gcmc", "widom", "sampling")]
DAMP = 0.10                       # 1/A, damping of the Coulomb force between guests at a 12 A cutoff; tests/test_gcmc.py compares it with a full Ewald sum
i, d, pd, pi = ctypes.c_int, ctypes.c_double, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int)


class Sys(ctypes.Structure):
    _fields_ = [(n, i) for n in ("nk", "ng", "nt")] + [(n, pd) for n in ("g", "q", "eps4", "sig2", "e4", "s2", "h", "hi")] + [("nb", pi), ("lo", pd), ("w", d), ("start", pi), ("a", pd), ("t", pi), ("rc", d), ("ke", d), ("m", pi), ("phi", pd), ("H", pd), ("HI", pd), ("ewald", pd), ("dsf", pd)]


def library() -> ctypes.CDLL:
    """Built from gcmc.c, which includes the other two files; rebuilt when any of them changes."""
    so = prov.ROOT / f"build/gcmc-{hashlib.sha256(b''.join(p.read_bytes() for p in SRC)).hexdigest()[:12]}.so"
    if not so.exists():
        so.parent.mkdir(exist_ok=True); tmp = so.with_suffix(f".{os.getpid()}"); subprocess.run(["cc", "-O3", "-ffast-math", "-fno-finite-math-only", "-shared", "-fPIC", str(SRC[0]), "-o", str(tmp), "-lm"], check=True); tmp.replace(so)
    L = ctypes.CDLL(str(so)); L.check.restype = None; L.check.argtypes = [ctypes.POINTER(Sys), d, d, i, D, D, I, D, D]; L.gcmc.restype = i
    L.gcmc.argtypes = [ctypes.POINTER(Sys), d, d, d, D, i, i, i, i, I, I, D, D, D, D, i, D, D, d, d, d, d, ctypes.c_int64, ctypes.c_int64, ctypes.c_uint64, i, i, D, D, i, D, D, I, D, np.ctypeslib.ndpointer(np.int64, flags="C")]; return L


class System:
    """The arrays the C code reads for some conformers of one guest in one framework. They stay alive with this object."""
    def __init__(self, host: widom.Host, models: list):
        n = np.ceil(2 * host.rc * np.linalg.norm(host.hi, axis=0) - 0.01).astype(int); H = host.h * n[:, None]; f = lambda x: np.ascontiguousarray(x, float); ip = lambda x: np.ascontiguousarray(x, np.int32); lj = [t for m in models for t in m["lj"]]
        X = [np.array(m["xyz"], float) for m in models]; mix = lambda A, B, e: f([[4 * math.sqrt(a[0] * b[0]) if e else ((a[1] + b[1]) / 2) ** 2 for b in B] for a in A])
        self.keep = dict(g=f([x - x.mean(0) for x in X]), q=f([m["charges"] for m in models]), eps4=mix(lj, host.lj, 1), sig2=mix(lj, host.lj, 0), e4=mix(lj, lj, 1), s2=mix(lj, lj, 0), h=f(host.h), hi=f(host.hi), nb=ip(host.nb), lo=f(host.lo), start=ip(host.start), a=f(host.atoms), t=ip(host.types), m=ip(host.phi.shape), phi=f(spline_filter(host.phi, order=3, mode="grid-wrap")), H=f(H), HI=f(np.linalg.inv(H)))
        self.host, self.cells, self.V, self.mass = host, n, abs(np.linalg.det(H)), host.mass * int(np.prod(n)); self.c = Sys(nk=len(models), ng=len(X[0]), nt=len(host.lj), w=BIN, rc=host.rc, ke=KE, **{k: v.ctypes.data_as(pi if v.dtype == np.int32 else pd) for k, v in self.keep.items()})

    def energies(self, pos, rot, kind) -> tuple:
        """Host-guest energy of each molecule and the guest-guest energy of all, in K."""
        u, g = np.empty(len(pos)), np.empty(1); f = lambda x: np.ascontiguousarray(x, float); library().check(self.c, self.host.alpha, DAMP, len(pos), f(pos), f(rot).reshape(-1), np.ascontiguousarray(kind, np.int32), u, g); return u, float(g[0])

    def run(self, lnz, T, pools, sites, steps, every, seed, state=None, nmax=400, eta=None) -> tuple:
        """The trace (molecules, host-guest and guest-guest energy in K), the final state, the acceptance counts and gcmc.c's `stat`."""
        P, Q, U, L, total = pools; ok = np.array([len(u) for u in U], np.int32); off = np.r_[0, np.cumsum(ok)[:-1]].astype(np.int32); cat = lambda x: np.ascontiguousarray(np.concatenate(x), float).copy(); S = [np.ascontiguousarray(np.stack([s[k] for s in sites]), float) for k in (0, 1)]; ns = S[0].shape[1]
        pos, rot, kind, trace, count, stat = np.zeros((nmax, 3)), np.zeros((nmax, 9)), np.zeros(nmax, np.int32), np.zeros((steps // every, 3)), np.zeros(10, np.int64), np.zeros((nmax + 1, 4)); n = 0; eta = np.zeros(nmax + 1) if eta is None else np.ascontiguousarray(eta, float)
        if state is not None: n = len(state[0]); pos[:n], rot[:n], kind[:n] = state
        unit = (1 - sampling.FLAT) / ns * self.host.V / ((2 * math.pi) ** 1.5 * sampling.SX ** 3) * 8 * math.pi ** 2 / ((2 * math.pi) ** 1.5 * sampling.SW ** 3)
        n = library().gcmc(self.c, self.host.alpha, DAMP, T, np.ascontiguousarray(lnz, float), *map(int, self.cells), total, ok, off, cat(P), cat(Q), cat(U), cat(L), ns, S[0], S[1], sampling.SX, sampling.SW, sampling.FLAT, unit, steps, every, seed, 0, nmax, eta, stat, n, pos, rot, kind, trace, count)
        return trace, (pos[:n].copy(), rot[:n].copy(), kind[:n].copy()), count, stat


def draw(host, models, sites, n, seed) -> tuple:
    """Fresh insertion lists: for each conformer the placements that do not overlap with the framework, their energy, their log density, and how many were drawn."""
    out = [sampling.pool(host, m, s, n, seed + k) for k, (m, s) in enumerate(zip(models, sites))]; total = math.ceil(n / 25000) * 25000
    return [x[0] for x in out], [x[1].reshape(-1, 9) for x in out], [x[2] for x in out], [-np.log(x[3] * total) for x in out], total


def lnz(fugacity, V, T): return np.log(np.asarray(fugacity) * V * 1e-30 / (SI.k * T))


def fugacities(C, hyd, T, mw):
    """Fugacity of each conformer, Pa, over water holding C g/L. The hydration energies enter here and nowhere else."""
    e, dG = (np.array([g[k] for g in hyd]) for k in ("gas_Eh", "dG_hyd_kcal")); w = np.exp(-(e - e.min()) * 627.509474 * validate.KCAL / (SI.R * T)); w /= w.sum(); return w * C / mw * 1000 * SI.R * T / (w * np.exp(-dG * validate.KCAL / (SI.R * T))).sum()


@functools.lru_cache(1)
def system(path, n): return System(sampling.host(path), [guests.model("HMF", k) for k in range(n)])


_pools = {}
def pools(path, n, sites, size, seed):
    """Each worker keeps the lists of the framework it is on."""
    if (path, seed) not in _pools:
        for k in [k for k in _pools if k[0] != path]: del _pools[k]
        _pools[path, seed] = draw(sampling.host(path), [guests.model("HMF", k) for k in range(n)], sites, size, seed)
    return _pools[path, seed]


def log_ratio(stat):
    """ln of the odds of N+1 against N at the run's fugacity, from the acceptance probabilities; nan where a number was not visited."""
    with np.errstate(divide="ignore", invalid="ignore"): up, down = stat[:, 0] / stat[:, 1], stat[:, 2] / stat[:, 3]; r = np.log(up[:-1] / down[1:]); return np.where(np.isfinite(r), r, np.nan), np.log(up), np.log(down)


def bias(stat):
    """The bias that makes every number of molecules equally likely, as far as `stat` knows. Towards a number not yet visited it cancels the odds against moving there."""
    r, up, down = log_ratio(stat); step = np.where(np.isfinite(r), r, np.where(np.isfinite(up[:-1]), up[:-1], np.where(np.isfinite(down[1:]), -down[1:], 0))); return -np.r_[0, np.cumsum(step)]


def walk(job) -> dict:
    """A walk over all numbers of molecules from 0 to `top`, from the given start. Each block takes a fresh insertion list. The blocks before `settle` only teach the bias."""
    path, sites, f, T, state, top, blocks, settle, steps, size, seed = job; S = system(path, len(f)); z = lnz(f, S.V, T); stat, trace, acc = np.zeros((blocks, top + 1, 4)), [], 0
    for b in range(blocks): t, state, a, stat[b] = S.run(z, T, pools(path, len(f), sites, size, 1000 + 37 * (seed % 1000) + b), sites, steps, steps // 50, seed + b, state, nmax=top, eta=bias(stat[:b].sum(0))); trace.append(t[:, 0]); acc = acc + a
    return dict(log_ratio=log_ratio(stat[settle:].sum(0))[0], stat=stat, trace=np.concatenate(trace), accepted=(acc[1::2] / acc[::2]).tolist(), mass=S.mass)


def loading(log_ratio, f_rel):
    """Mean number of molecules at a multiple of the reference fugacity."""
    p = np.r_[0, np.cumsum(log_ratio)] + np.arange(len(log_ratio) + 1) * math.log(f_rel); p = np.exp(p - p.max()); return float((p * np.arange(len(p))).sum() / p.sum())


@functools.lru_cache(1)
def guests_mw(): return prov.load("results/guests.json")["HMF"]["mw"]
