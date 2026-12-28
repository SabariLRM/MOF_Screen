"""Placements of a rigid guest drawn where they matter, with known odds.

Uniform insertion wastes almost every placement in a wide pore whose few strong sites are small. A uniform
search finds low-energy sites; placements are then drawn half uniformly and half from clouds around those
sites. Each carries the ratio of the uniform density to the density it was drawn from, so a weighted mean equals
the uniform mean whichever sites were found, and no weight exceeds 2. A poor set of sites costs precision only.

Independent blocks repeat the final draw, and their spread is the error. The classical Henry coefficient from the
same blocks is the check: it has to agree with plain insertion wherever plain insertion converges.
"""
from __future__ import annotations
import ctypes, functools, math
import numpy as np
from . import prov, widom
from .framework import Framework

SRC = prov.ROOT / "src/hmfscreen/sampling.c"
SX, SW = 0.35, 0.25          # width of a cloud: position in A, rotation in rad. About the thermal spread in a site; they set the precision, not the answer
SITES, FLAT = 1500, 0.5      # clouds, and the share of placements drawn uniformly
SOFT = 2.0                   # sites are picked at this multiple of the temperature, so that a site the classical model underrates by a few kT is kept


def density(h, sites, P, Q):
    """Density of the mixture at each placement, in units of the uniform density. The rotation part is relative to the invariant measure. Clouds end at 7 widths."""
    if sites is None: return np.ones(len(P))
    f = widom.compiled(SRC).clouds; i, d, D = ctypes.c_int, ctypes.c_double, widom.D; f.restype, f.argtypes = None, [i, D, D, i, D, D, D, D, d, d, d, D]; out, c = np.empty(len(P)), lambda x: np.ascontiguousarray(x, float); h = c(h)
    f(len(P), c(P), c(Q).reshape(-1), len(sites[0]), c(sites[0]), c(sites[1]).reshape(-1), h, c(np.linalg.inv(h)), SX, SW, (7 * SX) ** 2, out)
    return FLAT + (1 - FLAT) / len(sites[0]) * out * abs(np.linalg.det(h)) / ((2 * math.pi) ** 1.5 * SX ** 3) * 8 * math.pi ** 2 / ((2 * math.pi) ** 1.5 * SW ** 3)


def place(rng, h, sites, n):
    """n placements from the mixture: centres (cartesian) and rotation matrices."""
    P, Q = rng.random((n, 3)) @ h, widom.rotations(rng, n)
    if sites is not None:
        k = np.flatnonzero(rng.random(n) >= FLAT); s = rng.integers(len(sites[0]), size=len(k)); w = rng.normal(scale=SW, size=(len(k), 3)); t = np.linalg.norm(w, axis=1)[:, None, None]; u = w / t[:, 0]
        K = np.zeros((len(k), 3, 3)); K[:, 0, 1], K[:, 0, 2], K[:, 1, 0], K[:, 1, 2], K[:, 2, 0], K[:, 2, 1] = -u[:, 2], u[:, 1], u[:, 2], -u[:, 0], -u[:, 1], u[:, 0]
        P[k] = sites[0][s] + rng.normal(scale=SX, size=(len(k), 3)); Q[k] = (np.eye(3) + np.sin(t) * K + (1 - np.cos(t)) * K @ K) @ sites[1][s]
    return P, Q


def pool(host, guest, sites, n, seed):
    """Placements that do not overlap: centres, rotations, classical energy in K and the weight that turns a sum over them into a uniform mean."""
    rng = np.random.default_rng(seed); out = []
    for _ in range(math.ceil(n / 25000)):
        P, Q = place(rng, host.h, sites, 25000); u = host.energy(guest, P, Q); k = np.isfinite(u); out.append((P[k], Q[k], u[k]))
    P, Q, u = (np.concatenate(x) for x in zip(*out)); return P, Q, u, 1 / (density(host.h, sites, P, Q) * math.ceil(n / 25000) * 25000)


def pick(rng, u, w, T, n):
    """n different placements, chosen with odds proportional to weight x Boltzmann factor at SOFT x T."""
    x = np.log(w) - u / (SOFT * T) + rng.gumbel(size=len(u)); return np.argsort(-x)[:n]


@functools.lru_cache(2)
def host(path, cutoff=None): return widom.Host(Framework(prov.ROOT / path), **({"cutoff": cutoff} if cutoff else {}))


def unit(h, T):
    """Henry coefficient, mol/kg/Pa, per unit mean Boltzmann factor."""
    return 1 / (widom.C.R * T * h.mass / widom.C.N_A * 1e-3 / (h.V * 1e-30))


def offer(job):
    """The placements one worker would offer as sites."""
    path, guest, sites, T, n, seed = job; P, Q, u, w = pool(host(path), guest, sites, n, seed); i = pick(np.random.default_rng(seed + 1), u, w, T, SITES // 2); return P[i], Q[i], u[i]


def find_sites(ex, path, guest, T, seed, n=1_000_000, workers=7):
    """Sites from a uniform search of `workers` x n placements, refined twice by searching around the sites found so far."""
    sites = None
    for k in range(3):
        P, Q, u = (np.concatenate(x) for x in zip(*ex.map(offer, [(path, guest, sites, T, n if k == 0 else 100_000, seed + 100 * k + 2 * i) for i in range(workers)])))
        i = pick(np.random.default_rng(seed + k), u, np.ones(len(u)), T, SITES); sites = P[i], Q[i]
    return sites


def block(job):
    """One independent block of n placements: the classical mean of exp(-u/T), its energy, and m placements picked for a second model.
    Half the picks follow the classical Boltzmann factor at T and half at 3 T. The mean over the picks of weight x f is the uniform mean of f."""
    path, guest, sites, T, n, m, seed = job; P, Q, u, w = pool(host(path), guest, sites, n, seed); b = w * np.exp(-u / T); out = dict(mean=float(b.sum()), u_K=float((b * u).sum() / b.sum()))
    if m:
        share = lambda t: (lambda x: x / x.sum())(w * np.exp(-(u - u.min()) / t)); odds = 0.5 * share(T) + 0.5 * share(3 * T); i = np.random.default_rng(seed + 1).choice(len(u), m, p=odds); X = np.array(guest["xyz"], float); X = X - X.mean(0)
        out |= dict(xyz=P[i][:, None] + np.einsum("nij,aj->nai", Q[i], X), u=u[i], weight=w[i] / odds[i])
    return out


def block_mean(x):
    """Mean over independent blocks and its standard error."""
    x = np.asarray(x, float); return float(x.mean()), float(x.std(ddof=1) / math.sqrt(len(x)))


def henry(ex, path, guest, T, seed, blocks=14, n=100_000):
    """Classical Henry coefficient with its error, the adsorption energy and the sites used."""
    s = find_sites(ex, path, guest, T, seed); B = list(ex.map(block, [(path, guest, s, T, n, 0, seed + 10_000 + 2 * i) for i in range(blocks)])); k, e = block_mean([b["mean"] for b in B]); c = unit(host(path), T)
    return dict(henry_mol_kg_Pa=k * c, henry_err=e * c, u_ads_K=float(np.average([b["u_K"] for b in B], weights=[b["mean"] for b in B])), blocks=blocks, placements=blocks * n, sites=len(s[0])), s
