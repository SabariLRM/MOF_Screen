"""The order in which passing frameworks should be tested. It orders; it never excludes, and it predicts no uptake.

1. Frameworks whose HMF uptake has been measured, by the uptake their own papers give at the feed's HMF concentration.
2. The rest by the original pipeline's unweighted tiers: tier 1 holds the frameworks no other matches or beats on room,
   aromatic faces, hydrogen-bonding sites and hydrophobicity together, tier 2 those left without tier 1, and so on.
   Inside a tier the equal-weight score only settles the listing. Frameworks that HMF fits into only with a small overlap come last.
The equal-weight score and the ranking without hydrophobicity stand beside it as further columns, never in its place.
"""
from __future__ import annotations
import numpy as np
from scipy.stats import rankdata
from .. import literature, prov
from ..sources import resolve
from .settings import cfg

TIERED = ("room", "pi", "hbond", "dry")          # the four criteria of rank.CHANNELS
SCORED = ("pi", "room", "dry")                   # the three of property_screen, averaged with equal weights
TOP = 10


MODIFIED = "only a chemically modified form was measured"


def measured() -> dict:
    """Framework name -> its published HMF uptake at the feed's concentration, and why it is not ranked by it where it is not."""
    out = {}
    for b in map(resolve, prov.cfg("benchmark")["frameworks"]):
        u = literature.at_feed(b); why = b["note"] if b["role"] == "prefers_other" else b.get("caveat") if u["implausible"] else u["none_because"] if u["low"] is None else MODIFIED if b.get("parent_coreid") else None
        out[b["name"]] = dict(name=b["name"], low_mg_g=u["low"], high_mg_g=u["high"], doi=b["doi"], conditions=b["conditions"], not_ranked_because=why, warning="From its own paper, at that paper's pH, temperature and dose; not measured in this feed and not directly comparable with other papers.")
    return out


def tiers(X, block=512) -> np.ndarray:
    """Non-dominated sorting, 1 is best. The same result as rank.tiers(), which needs too much memory for thousands of rows."""
    X = np.asarray(X, float); n = len(X); beats, left = np.zeros((n, (n + 7) // 8), np.uint8), np.zeros(n, np.int64)
    for s in range(0, n, block):
        x = X[s:s + block, None]; d = (x >= X[None]).all(2) & (x > X[None]).any(2); beats[s:s + block] = np.packbits(d, axis=1); left += d.sum(0)
    out, k = np.zeros(n, int), 0
    while (out == 0).any():
        k += 1; top = np.where((out == 0) & (left == 0))[0]; out[top] = k
        for s in range(0, len(top), block): left -= np.unpackbits(beats[top[s:s + block]], axis=1, count=n).sum(0, dtype=np.int64)
    return out


def share(v) -> np.ndarray:
    """Where each value stands among those compared: 0 for the lowest, 1 for the highest, ties averaged. Missing values stay missing."""
    v = np.array([np.nan if x is None else x for x in v], float); ok = np.isfinite(v); out = np.full(len(v), np.nan)
    if ok.sum() > 1: out[ok] = (rankdata(v[ok]) - 1) / (ok.sum() - 1)
    elif ok.any(): out[ok] = 1.0
    return out


def score(R, use=SCORED, **swap) -> np.ndarray:
    """Mean of the shares. A row that lacks one of the values gets no score."""
    return np.mean([share([r[swap.get(c, c)] for r in R]) for c in use], axis=0) if R else np.array([])


def places(s) -> list:
    """Rank of every score, 1 for the highest; None where there is no score."""
    s = np.asarray(s, float); ok = np.isfinite(s); out = np.full(len(s), np.nan); out[ok] = rankdata(-s[ok], "min"); return [int(x) if np.isfinite(x) else None for x in out]


def tiered(R, **swap) -> np.ndarray:
    """Tiers of the rows. As in the original pipeline, a missing water affinity counts as the least hydrophobic seen, and a framework whose rigid
    crystal has no room for HMF is not compared with the others: it comes after the last tier."""
    if not R: return np.array([], int)
    low = min((r[swap.get("dry", "dry")] for r in R if r[swap.get("dry", "dry")] is not None), default=0.0); has = np.array([r["room"] > 0 for r in R]); T = np.zeros(len(R), int)
    if has.any(): T[has] = tiers([[low if (v := r[swap.get(c, c)]) is None else v for c in TIERED] for r in R if r["room"] > 0])
    T[~has] = T.max() + 1; return T


def put(R) -> list:
    """The rows in order, with rank, tier and the alternative rankings."""
    if not R: return []
    T, s, p = tiered(R), score(R), score(R, ("pi", "room")); by_s, by_p, by_t = places(s), places(p), rankdata(T, "min").astype(int)
    for i, r in enumerate(R):
        r.update(tier=int(T[i]), tier_rank=int(by_t[i]), equal_weight_score=float(s[i]) if np.isfinite(s[i]) else None, equal_weight_rank=by_s[i], score_without_hydrophobicity=float(p[i]) if np.isfinite(p[i]) else None, rank_without_hydrophobicity=by_p[i])
        r["top_in_both"] = bool(by_s[i] and by_p[i] and by_s[i] <= TOP and by_p[i] <= TOP)
    use = lambda r: r["measured"] and not r["measured"]["not_ranked_because"]; key = lambda r: (0, -(r["measured"]["low_mg_g"] + r["measured"]["high_mg_g"]) / 2, 0, r["id"]) if use(r) else (1, r["tier"], -(r["equal_weight_score"] or 0), r["id"])
    R = sorted(R, key=key)
    for i, r in enumerate(R, 1): r.update(rank=i, ranked_by="measured HMF uptake" if use(r) else "unweighted tier" if r["room"] > 0 else "last: HMF fits only if atoms overlap by up to 0.4 A")
    return R


def weights(R, trials=None, seed=None, block=100) -> None:
    """How far a framework's place in the equal-weight ranking depends on the weights: random sets, all equally likely (flat Dirichlet)."""
    w = cfg()["weights"]; n = trials or w["trials"]; rng = np.random.default_rng(w["seed"] if seed is None else seed); P = np.column_stack([share([r[c] for r in R]) for c in SCORED]) if R else np.zeros((0, 3)); ok = np.where(np.isfinite(P).all(1))[0]
    m = len(ok); top, tot, best, worst = np.zeros(m, int), np.zeros(m), np.full(m, m + 1), np.zeros(m, int)
    for s in range(0, n if m else 0, block):
        for x in rng.dirichlet([1, 1, 1], min(block, n - s)) @ P[ok].T: q = rankdata(-x, "min").astype(int); top += q <= TOP; tot += q; best = np.minimum(best, q); worst = np.maximum(worst, q)
    for r in R: r["weights"] = None
    for k, i in enumerate(ok): R[i]["weights"] = dict(trials=n, times_in_top_10=int(top[k]), percent_in_top_10=100 * float(top[k]) / n, mean_rank=float(tot[k] / n), best_rank=int(best[k]), worst_rank=int(worst[k]))


def other_charges(R) -> None:
    """The same ranking with water's affinity from the second charge method, for frameworks that have both values."""
    both = [r for r in R if r["dry"] is not None and r["dry_eqeq"] is not None]; a, b = places(score(both)), places(score(both, dry="dry_eqeq"))
    for r in R: r["other_charges"] = None
    for r, x, y in zip(both, a, b): r["other_charges"] = dict(compared_with=len(both), rank_pacman=x, rank_eqeq=y, moves_by=y - x, dry_difference=r["dry_eqeq"] - r["dry"])


LEVELS = (10, 25, 50, 100, 250, 500, 1000)          # how many places at the top the reports ask about


def robust(R, top) -> list:
    """Frameworks that stay among the first `top` whatever is chosen: tiers, equal weights, no hydrophobicity, the other charges, and random weights: all of them, or nine of ten for the first TOP places."""
    if not R: return []
    w = max(top, 1); T = {r["id"] for r in sorted(R, key=lambda r: (r["tier"], -(r["equal_weight_score"] or 0)))[:w]}
    return [r["id"] for r in R if r["id"] in T and (r["equal_weight_rank"] or 1e9) <= top and (r["rank_without_hydrophobicity"] or 1e9) <= top and r["other_charges"] and r["other_charges"]["rank_eqeq"] <= top and r["weights"] and (r["weights"]["percent_in_top_10"] >= 90 if top == TOP else r["weights"]["worst_rank"] <= top)]
