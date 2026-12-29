"""Water's affinity where uniform insertion could not settle it.

Uniform insertion rests on a handful of placements where water has a few strong, narrow sites, such as a bare metal ion or an oxygen without its
hydrogen. This is the same average with the same energies (insert.Host), but half of the placements are drawn around the sites found so far, each with
its known odds (sampling.py, which does this for HMF). Sites are found by uniform insertion and refined by searching around the best ones until the affinity
stops growing. Independent blocks then give the value and its error. Where that is still above the limit, more sites are kept.
"""
from __future__ import annotations
import math, time
import numpy as np
from .. import henry, raspa, sampling
from . import insert, pores, props

SEARCH, ROUND, ROUNDS = 400_000, 50_000, 8          # uniform placements at the start, placements in each refinement, most refinements
SITES = 500, 1500, 4500                             # sites kept: the later numbers only if the ones before do not settle it
BLOCKS, EACH = 12, 50_000                           # independent blocks of the final draw


def affinity(host, guest, T, keep, seed=1) -> dict:
    """Henry coefficient of a rigid molecule with its error, from placements around `keep` sites and uniform ones."""
    sites = last = None; n = 0
    for k in range(ROUNDS + 1):
        m = SEARCH if k == 0 else ROUND; P, Q, u, w = sampling.pool(host, guest, sites, m, seed + 100 * k); n += m
        if not len(u): return dict(henry_mol_kg_Pa=0.0, henry_err=0.0, insertions=n, sites=0, seed=seed)
        now = float((w * np.exp(-u / T)).sum()); i = sampling.pick(np.random.default_rng(seed + k), u, np.ones(len(u)), T, keep); sites = P[i], Q[i]
        if k > 2 and abs(math.log(now / last)) < 0.1: break
        last = now
    B = []
    for b in range(BLOCKS): u, w = sampling.pool(host, guest, sites, EACH, seed + 10_000 + b)[2:]; f = w * np.exp(-u / T); B.append((f.sum(), (f * u).sum(), (f ** 2).sum()))
    s, su, sq = np.array(B).T; mean, err = sampling.block_mean(s); c = sampling.unit(host, T)
    return dict(henry_mol_kg_Pa=mean * c, henry_err=err * c, u_ads_K=float(su.sum() / s.sum()), n_eff=float(s.sum() ** 2 / sq.sum()), insertions=n + BLOCKS * EACH, sites=len(sites[0]), rounds=k, seed=seed)


def water(job) -> dict:
    """The same quantity as props.water()."""
    text, q = job; f = pores.load(text); t = time.time()
    with props.every_element(): host = insert.Host(f, q)
    for keep in SITES:
        r = affinity(host, raspa.spce(), props.T, keep)
        if henry.settled(r): break
    K = r["henry_mol_kg_Pa"]; return r | dict(converged=bool(henry.settled(r)), dry=-math.log10(K) if K > 0 else None, dry_error=r["henry_err"] / K / math.log(10) if K > 0 else None, seconds=round(time.time() - t, 2))
