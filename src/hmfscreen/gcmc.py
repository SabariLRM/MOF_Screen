"""Stage 6e: HMF isotherms with the pores as full as they were in the experiments.

The slope test of stage 6 (validate.py) puts one molecule into an empty pore. The measured points it is compared
with come from pores that already hold HMF. Here the same energy model fills the pore at each concentration:
grand canonical Monte Carlo of HMF's three rigid conformers in the rigid, dry framework. The fugacity comes from the
concentration and the SMD hydration energies, as in stage 6, so desolvation is counted once and in the same place.

Plain runs did not converge: one started empty stayed empty and one started filled stayed filled over a wide range of
concentrations. So the runs walk up and down over the number of molecules, and the odds between neighbouring numbers are worked
out from every attempted insertion and removal (transition-matrix Monte Carlo, 10.1063/1.1572463). The odds give the whole isotherm at once.
One walk over all numbers did not converge either (first run, 29 December: no answer). Each walk therefore covers four numbers, the size
of a full cage of ZIF-8, and each insertion or removal weighs 30 placements at once. Every window is walked twice, from an empty pore filled up
to it and from a full pore emptied down to it. If the two halves disagree, the runs have not converged.
In NU-1000 even such walks drifted: at 25 C a tight arrangement of HMF stays for longer than a run lasts. So seven hotter copies of the pore, up to 700 K,
walk beside each one and swap states with it (parallel tempering). Only the walk at the experiment's temperature is counted.
"""
from __future__ import annotations
import ctypes, functools, hashlib, json, math, os, re, subprocess, sys, tempfile, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy.ndimage import spline_filter
from . import db, guests, prov, raspa, sampling, validate, widom
from .framework import Framework
from .widom import D, I, KE, BIN, C as SI

SRC = [prov.ROOT / f"src/hmfscreen/{n}.c" for n in ("gcmc", "widom", "sampling")]
DAMP = 0.10                       # 1/A, damping of the Coulomb force between guests at a 12 A cutoff; tests/test_gcmc.py compares it with a full Ewald sum
i, d, pd, pi = ctypes.c_int, ctypes.c_double, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int)


class Sys(ctypes.Structure):
    _fields_ = [(n, i) for n in ("nk", "ng", "nt")] + [(n, pd) for n in ("g", "q", "eps4", "sig2", "e4", "s2", "h", "hi")] + [("nb", pi), ("lo", pd), ("w", d), ("start", pi), ("a", pd), ("t", pi), ("rc", d), ("ke", d), ("m", pi), ("phi", pd), ("H", pd), ("HI", pd), ("ewald", pd)]


@functools.lru_cache(1)
def library() -> ctypes.CDLL:
    """Built from gcmc.c, which includes the other two files; rebuilt when any of them changes."""
    so = prov.ROOT / f"build/gcmc-{hashlib.sha256(b''.join(p.read_bytes() for p in SRC)).hexdigest()[:12]}.so"
    if not so.exists():
        so.parent.mkdir(exist_ok=True); tmp = so.with_suffix(f".{os.getpid()}"); subprocess.run(["cc", "-O3", "-ffast-math", "-fno-finite-math-only", "-shared", "-fPIC", str(SRC[0]), "-o", str(tmp), "-lm"], check=True); tmp.replace(so)
    L = ctypes.CDLL(str(so)); L.check.restype = None; L.check.argtypes = [ctypes.POINTER(Sys), d, d, i, D, D, I, D, D]; L.gcmc.restype = i
    L.gcmc.argtypes = [ctypes.POINTER(Sys), d, d, d, D, i, i, i, i, I, I, D, D, D, D, i, D, D, d, d, d, d, ctypes.c_int64, ctypes.c_int64, ctypes.c_uint64, i, i, i, D, D, i, D, D, I, D, np.ctypeslib.ndpointer(np.int64, flags="C")]; return L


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

    def run(self, lnz, T, pools, sites, steps, every, seed, state=None, nmax=400, eta=None, nmin=0, tries=1) -> tuple:
        """The trace (molecules, host-guest and guest-guest energy in K), the final state, the acceptance counts and gcmc.c's `stat`. pools: from draw() or shared()."""
        P, Q, U, L, ok, total = pack(pools); off = np.r_[0, np.cumsum(ok)[:-1]].astype(np.int32); S = [np.ascontiguousarray(np.stack([s[k] for s in sites]), float) for k in (0, 1)]; ns = S[0].shape[1]
        pos, rot, kind, trace, count, stat = np.zeros((nmax, 3)), np.zeros((nmax, 9)), np.zeros(nmax, np.int32), np.zeros((steps // every, 3)), np.zeros(10, np.int64), np.zeros((nmax + 1, 4)); n = 0; eta = np.zeros(nmax + 1) if eta is None else np.ascontiguousarray(eta, float)
        if state is not None: n = len(state[0]); pos[:n], rot[:n], kind[:n] = state
        unit = (1 - sampling.FLAT) / ns * self.host.V / ((2 * math.pi) ** 1.5 * sampling.SX ** 3) * 8 * math.pi ** 2 / ((2 * math.pi) ** 1.5 * sampling.SW ** 3)
        n = library().gcmc(self.c, self.host.alpha, DAMP, T, np.ascontiguousarray(lnz, float), *map(int, self.cells), total, ok, off, P, Q, U, L, ns, S[0], S[1], sampling.SX, sampling.SW, sampling.FLAT, unit, steps, every, seed, tries, nmin, nmax, eta, stat, n, pos, rot, kind, trace, count)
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


def pack(pools) -> tuple:
    """The lists of all conformers one after the other, as the C code reads them, how many each has and how many were drawn."""
    if len(pools) == 6: return pools
    P, Q, U, L, total = pools; cat = lambda x: np.ascontiguousarray(np.concatenate(x), float).copy(); return cat(P), cat(Q), cat(U), cat(L), np.array([len(u) for u in U], np.int32), total


def part(job) -> tuple: path, sites, size, seed = job; return draw(sampling.host(path), [guests.model("HMF", k) for k in range(len(sites))], sites, size, seed)


def shared(ex, path, sites, folder, name, seed) -> str:
    """One long insertion list, drawn by all workers and kept in files that they read together."""
    X = list(ex.map(part, [(path, sites, LIST, seed + 10 * k) for k in range(PARTS)])); F = Path(folder) / name; F.mkdir()
    for c, i in zip("PQUL", range(4)): np.save(F / f"{c}.npy", np.concatenate([x[i][k] for k in range(len(sites)) for x in X]))
    np.save(F / "ok.npy", np.array([sum(len(x[2][k]) for x in X) for k in range(len(sites))], np.int32)); (F / "total").write_text(str(sum(x[4] for x in X))); return str(F)


@functools.lru_cache(2)
def lists(folder) -> tuple: return *(np.load(f"{folder}/{c}.npy", mmap_mode="r") for c in "PQUL"), np.load(f"{folder}/ok.npy"), int(Path(folder, "total").read_text())


def log_ratio(stat):
    """ln of the odds of N+1 against N at the run's fugacity, from the acceptance probabilities; nan where a number was not visited."""
    with np.errstate(divide="ignore", invalid="ignore"): up, down = stat[:, 0] / stat[:, 1], stat[:, 2] / stat[:, 3]; r = np.log(up[:-1] / down[1:]); return np.where(np.isfinite(r), r, np.nan), np.log(up), np.log(down)


def bias(stat):
    """The bias that makes every number of molecules equally likely, as far as `stat` knows. Towards a number not yet visited it cancels the odds against moving there."""
    r, up, down = log_ratio(stat); step = np.where(np.isfinite(r), r, np.where(np.isfinite(up[:-1]), up[:-1], np.where(np.isfinite(down[1:]), -down[1:], 0))); return -np.r_[0, np.cumsum(step)]


def bring(S, pools, sites, z, T, state, n, seed) -> tuple:
    """The same pore with n molecules: filled up at a very high concentration, or emptied at a very low one. If n cannot be reached, as many as there are after 40 rounds."""
    for b in range(40):
        have = 0 if state is None else len(state[0])
        if have == n: break
        _, state, *_ = S.run(z + math.copysign(14, n - have), T, pools, sites, 10_000, 10_000, seed + b, state, nmin=min(n, have), nmax=max(n, have), tries=TRIES)
    return state


def trade(z, T, eta, X, U, first, rng) -> list:
    """Offer each pair of neighbouring temperatures to swap states, with the probability that keeps the distribution at every temperature as it is. X: states, U: their energies in K. Returns which pairs did."""
    w, done = lambda r, q: float(z[r][X[q][2]].sum()) - U[q] / T[r] + eta[r][len(X[q][0])], []
    for r in range(first, len(T) - 1, 2):
        if ok := math.log(rng.random()) < w(r, r + 1) + w(r + 1, r) - w(r, r) - w(r + 1, r + 1): X[r], X[r + 1], U[r], U[r + 1] = X[r + 1], X[r], U[r + 1], U[r]
        done.append(ok)
    return done


def walk(job) -> dict:
    """A walk over the numbers of molecules from lo to hi, which starts from an empty pore filled up to lo or from a full one emptied down to hi. Hotter copies of the pore walk beside it and swap states with it
    (parallel tempering), because at 25 C a tight arrangement of HMF stays for longer than a run lasts. Only the walk at T is counted, and its first `settle` blocks only teach the bias."""
    path, sites, folder, f, T, state, (lo, hi), blocks, settle, steps, seed = job; S, P = system(path, len(f)), lists(folder); heat = T * (HOT / T) ** (np.arange(COPIES) / max(COPIES - 1, 1)); z = [lnz(f, S.V, t) for t in heat]; state = bring(S, P, sites, z[0], T, state, lo if state is None else hi, seed + 500)
    if not lo <= (0 if state is None else len(state[0])) <= hi: raise RuntimeError(f"{path}: {lo} to {hi} molecules could not be reached")
    stat, trace, acc, X, U, rng, swaps, n = np.zeros((COPIES, blocks, hi + 1, 4)), [], 0, [state] * COPIES, [0.0] * COPIES, np.random.default_rng(seed), [[] for _ in range(COPIES)], 0
    for b in range(blocks):
        eta = [bias(stat[r, :b].sum(0)) for r in range(COPIES)]
        for k in range(TRADES):
            for r in range(COPIES): n += 1; t, X[r], a, x = S.run(z[r], heat[r], P, sites, steps, steps, 1000 * seed + n, X[r], nmin=lo, nmax=hi, eta=eta[r], tries=TRIES); stat[r, b] += x; U[r] = t[-1, 1] + t[-1, 2]; acc = acc + a * (r == 0)
            [swaps[2 * i + k % 2].append(x) for i, x in enumerate(trade(z, heat, eta, X, U, k % 2, rng))]; trace.append(len(X[0][0]))
    return dict(window=(lo, hi), stat=stat[0, settle:], trace=np.array(trace).reshape(blocks, -1), accepted=(acc[1::2] / acc[::2]).tolist(), swapped=[float(np.mean(x)) for x in swaps if x], mass=S.mass)


def loading(log_ratio, f_rel):
    """Mean number of molecules at a multiple of the reference fugacity."""
    p = np.r_[0, np.cumsum(log_ratio)] + np.arange(len(log_ratio) + 1) * math.log(f_rel); p = np.exp(p - p.max()); return float((p * np.arange(len(p))).sum() / p.sum())


@functools.lru_cache(1)
def guests_mw(): return prov.load("results/guests.json")["HMF"]["mw"]


# ---- the stage
FRAMEWORKS = {"ZIF-8": dict(structure=lambda: db.cif(validate.ZIF8), T_K=298.0, top=32), "NU-1000": dict(structure=validate.STRUCTURES["as_measured"], T_K=297.0, top=36)}
# top: the largest number of molecules in the supercell. ZIF-8 took no more than 32 (4 in each cage) even at 10^6 g/L; for NU-1000 it is three times the uptake that is compared
WIDTH, BLOCKS, SETTLE, TRADES, STEPS = 4, 40, 8, 20, 1000                 # numbers of molecules that one walk covers, blocks in each walk, blocks that only teach the bias, rounds of swaps in a block, moves of each copy between them
HOT, COPIES = 700.0, 8                                                   # K, the hottest copy and how many there are, evenly spaced in log T. At 700 K even formic acid moves freely in ZIF-8 (CHECK below)
LIST, PARTS, TRIES = 25_000, 32, 30                                      # placements that a worker draws at once for each conformer, how many such parts make a list, and how many placements an insertion, removal or reinsertion looks at
LOW, HIGH, APART = 0.01, 100.0, 2.0                                      # g/L and factor: the limits in config/stages.yaml#s6e_filled_pores
CODE = [*(f"src/hmfscreen/{m}" for m in ("gcmc.py", "gcmc.c", "widom.py", "widom.c", "sampling.py", "sampling.c", "validate.py")), "results/guests.json", "results/hydration.json", "results/node.json", "data/digitised.json", "config/stages.yaml#s6e_filled_pores", "config/thresholds.yaml#smd_error"]


def measured(name) -> list:
    """The points read from the papers' plots: g/L, mg/g and their reading errors."""
    d = json.loads((prov.ROOT / "data/digitised.json").read_text()); P, k = (d["zifs"]["frameworks"]["ZIF-8"]["25 C"]["points"], 1.0) if name == "ZIF-8" else (d["nu1000"]["single"], guests_mw())
    return [dict(c=p["x"] * k, q=p["y"], dc=p["dx"] * k, dq=p["dy"]) for p in P]


def half(P) -> tuple:
    """Where the measured points reach half of the largest one, on straight lines between them: uptake, concentration and its reading error."""
    c, q, dc, dq = (np.array([p[k] for p in P]) for k in ("c", "q", "dc", "dq")); h = q.max() / 2; k = int(np.flatnonzero(q >= h)[0]); g = (c[k] - c[k - 1]) / (q[k] - q[k - 1]); return h, float(c[k - 1] + (h - q[k - 1]) * g), float(math.hypot(dc[k], g * math.hypot(dq[k], dq.max() / 2)))


def reaches(log_ratio, at, target, lo=1e-6, hi=1e6):
    """The concentration at which the mean number of molecules is `target`, for odds that were worked out at concentration `at`; None outside lo to hi."""
    f = lambda c: loading(log_ratio, c / at) - target
    if f(lo) > 0 or f(hi) < 0: return None
    for _ in range(80): mid = math.sqrt(lo * hi); lo, hi = (lo, mid) if f(mid) > 0 else (mid, hi)
    return math.sqrt(lo * hi)


def fill(job):
    """A pore as full as it gets, up to `top` molecules, from a run at a very high concentration."""
    path, sites, folder, f, T, top, seed = job; S = system(path, len(f)); return bring(S, lists(folder), sites, lnz(f, S.V, T), T, None, top, seed)


def ladder(walks, part=slice(None)) -> np.ndarray:
    """The odds of N+1 against N from several walks together, whichever numbers each of them covers. Numbers above the highest one reached count as impossible. part: which of the counted blocks to use."""
    out = np.zeros((max(w["stat"].shape[1] for w in walks), 4))
    for w in walks: s = w["stat"][part].sum(0); out[:len(s)] += s
    r = log_ratio(out)[0]; k = np.flatnonzero(np.isnan(r)); return r[:k[0]] if len(k) else r


def isotherm(ex, name, hyd) -> dict:
    """Walks for one framework, and the concentration at which they reach half of the largest measured uptake."""
    F = FRAMEWORKS[name]; path, T = F["structure"](), F["T_K"]; P = measured(name); h, c0, err = half(P); mw = guests_mw(); f = fugacities(c0, hyd, T, mw); n = len(hyd); t = time.time()
    sites = [sampling.find_sites(ex, path, guests.model("HMF", k), T, 77 + 1000 * k) for k in range(n)]; say = lambda x: print(f"{name}: {x} after {time.time() - t:.0f} s", file=sys.stderr, flush=True)
    with tempfile.TemporaryDirectory(prefix="gcmc_") as folder:
        own = [shared(ex, path, sites, folder, s, 1000 * (k + 1)) for k, s in enumerate(("empty", "filled"))]          # each half has its own list, so that the lists' errors show in the gap between the halves
        full = list(ex.map(fill, [(path, sites, own[1], f, T, F["top"], 500 + 100 * k) for k in range(4)])); top = min(len(s[0]) for s in full); full = [s for s in full if len(s[0]) == top]; say(f"sites, lists and pores filled with {top} molecules")
        J = [(path, sites, own[m], f, T, s, (a, min(a + WIDTH, top)), BLOCKS, SETTLE, STEPS, 10_000 * (1 + 2 * k + m)) for k, a in enumerate(range(0, top, WIDTH)) for m, s in enumerate((None, full[k % len(full)]))]
        first = sorted(range(len(J)), key=lambda k: -J[k][6][1]); W = dict(zip(first, ex.map(walk, [J[k] for k in first]))); W = [W[k] for k in range(len(J))]; one = mw / W[0]["mass"] * 1000; say("walks done")          # the fullest pores first: they take longest
    A = dict(empty=ladder(W[0::2]), filled=ladder(W[1::2]), all=ladder(W)); C = {k: reaches(a, c0, h / one) for k, a in A.items()}; m = len(W[0]["stat"]); each = [reaches(ladder(W, slice(k * m // 5, (k + 1) * m // 5)), c0, h / one) for k in range(5)]; ok = None not in C.values(); gap = abs(math.log10(C["empty"] / C["filled"])) if ok else None
    tol = dict(smd=prov.threshold("smd_error")["value_kcal_mol"] * validate.KCAL / (SI.R * T * math.log(10)), reading=math.log10(1 + err / c0), starts=gap); d = math.log10(C["all"] / c0) if ok else None; inside = ok and LOW <= C["all"] <= HIGH
    e = [math.log10(x) for x in each if x]; K = math.exp(A["all"][0]) / (f.sum() * W[0]["mass"] / 1000)
    return dict(structure=path, T_K=T, supercell=system(path, n).cells.tolist() if hasattr(system(path, n).cells, "tolist") else list(system(path, n).cells), one_molecule_mg_g=one, largest_measured_mg_g=2 * h, measured_half_g_L=c0, reading_error_g_L=err, simulated_half_g_L=C, simulated_half_each_fifth_g_L=each, fifths_standard_error_log10=float(np.std(e, ddof=1) / math.sqrt(len(e))) if len(e) > 1 else None,
                converged=bool(ok and gap <= math.log10(APART)), log10_simulated_over_measured=d, tolerance_log10=tol, tolerance_total_log10=sum(tol.values()) if ok else None, within_tolerance=bool(inside and abs(d) <= sum(tol.values())), most_molecules=top, molecules_reached=len(A["all"]), largest_simulated_mg_g=loading(A["all"], 1e6 / c0) * one,
                points=[dict(p, simulated_mg_g=loading(A["all"], p["c"] / c0) * one, from_empty=loading(A["empty"], p["c"] / c0) * one, from_filled=loading(A["filled"], p["c"] / c0) * one) for p in P], henry_mol_kg_Pa=K, ln_odds={k: a.tolist() for k, a in A.items()}, odds_at_g_L=c0, accepted={f"{w['window'][0]} to {w['window'][1]}, from {s}": w["accepted"] for w, s in zip(W, ("empty", "filled") * len(W))}, seconds=time.time() - t)


CHECK = dict(guest="formic_acid", T_K=700.0, pressures_Pa=(2e6, 2e7), full_Pa=1e8, blocks=18, cycles=2000, raspa_cutoff_A=11.9)
# A test of the code, not of formic acid at 700 K. At 298 K a pore full of it is close to a frozen liquid: runs of either program still drift after a million moves, and started empty and full they end apart.
# At 550 K the two starts still ended 10% apart at 30 bar; at 700 K they meet. Energies, moves and acceptance rules are the same at any temperature. At a cutoff of 12.0 A RASPA would repeat the cell three times each way instead of two, as here


def ours(job) -> tuple:
    """An ordinary grand canonical run of one guest in ZIF-8, started empty or overfull: molecules per unit cell and the spread of its blocks."""
    path, sites, f, T, blocks, full, seed = job; h = sampling.host(path); M = [guests.model(CHECK["guest"])]; S = System(h, M); n, state = [], None
    if full: _, state, *_ = S.run(lnz([CHECK["full_Pa"]], S.V, 298.0), 298.0, draw(h, M, sites, 50_000, seed), sites, 100_000, 50, seed, None)
    for b in range(blocks): t, state, *_ = S.run(lnz([f], S.V, T), T, draw(h, M, sites, 50_000, seed + 77 * b), sites, 50_000, 50, seed + b, state, tries=TRIES); n.append(t[:, 0].mean())
    n = np.array(n[blocks // 3:]) / np.prod(S.cells); return float(n.mean()), float(n.std(ddof=1) / math.sqrt(len(n)))


def raspas(job) -> dict:
    """The same run with RASPA2. This build always uses the same random numbers, so the second run (k = 1) gets another mix of moves to be a run of its own.
    RASPA prints 95% limits from five blocks, 2.776 standard errors; the standard error is kept."""
    path, f, T, cycles, k = job; F = Framework(prov.ROOT / path); g = CHECK["guest"]
    with tempfile.TemporaryDirectory(prefix="gcmc_") as d:
        raspa.write_mixture(Path(d), F, F.atoms.info["q"], {g: (guests.model(g), f)}, cycles, T, CHECK["raspa_cutoff_A"]); i = Path(d, "simulation.input"); i.write_text(i.read_text().replace("TranslationProbability 1.0", f"TranslationProbability {1 + k / 2}")); subprocess.run([str(raspa.HOME / "bin/simulate"), "simulation.input"], cwd=d, env=dict(os.environ, RASPA_DIR=str(raspa.HOME), DYLD_LIBRARY_PATH=str(raspa.HOME / "lib")), capture_output=True)
        o = next(Path(d, "Output/System_0").glob("*.data")).read_text()
    m = re.search(r"Average loading absolute \[molecules/unit cell\]\s+([\d.eE+-]+)\s+\+/-\s+([\d.eE+-]+)", o); return dict(molecules_per_cell=float(m[1]), error=float(m[2]) / 2.776, cycles=cycles, raw=prov.keep_raw(prov.ROOT / f"results/raw/filled/{g}_{f:g}Pa_{k}.data.gz", o))


def pair(x) -> tuple:
    """Mean of two runs and its error: from the runs' own errors, or half the gap between them if that is larger."""
    (a, e), (b, f) = x; return (a + b) / 2, max(math.hypot(e, f) / 2, abs(a - b) / 2)


def against_raspa(ex):
    """Start the runs that compare this kernel with RASPA2, and return a function that waits for them. Two runs of each program at each pressure, because a run's own error estimate assumes that it has settled."""
    path, T = db.cif(validate.ZIF8), CHECK["T_K"]; P = CHECK["pressures_Pa"]; b = [[ex.submit(raspas, (path, f, T, CHECK["cycles"], k)) for k in range(2)] for f in P]; sites = [sampling.find_sites(ex, path, guests.model(CHECK["guest"]), T, 5, n=200_000)]
    a = [[ex.submit(ours, (path, sites, f, T, CHECK["blocks"], full, 31 + 1000 * k + 500 * full)) for full in (0, 1)] for k, f in enumerate(P)]
    def wait() -> list:
        out = []
        for f, x, y in zip(P, a, b):
            K, R = [r.result() for r in x], [r.result() for r in y]
            if R[0]["molecules_per_cell"] == R[1]["molecules_per_cell"]: raise RuntimeError("the two RASPA runs are the same run")
            (m, e), (r, s) = pair(K), pair([(z["molecules_per_cell"], z["error"]) for z in R])
            out.append(dict(guest=CHECK["guest"], framework=validate.ZIF8, fugacity_Pa=f, T_K=T, kernel_from_empty=K[0], kernel_from_full=K[1], kernel_molecules_per_cell=m, kernel_error=e, raspa=R, raspa_mean=r, raspa_error=s, sigma_apart=float(abs(m - r) / math.hypot(e, s)), relative_difference=float(m / r - 1)))
        return out
    return wait


def henry_check(r, rec) -> dict:
    """The first rung of the ladder is Henry's law, which stage 6 worked out from single placements."""
    hyd = prov.load("results/hydration.json")["guests"]["HMF"]; e = np.array([g["gas_Eh"] for g in hyd]); f = fugacities(1.0, hyd, r["T_K"], guests_mw()); w = f / f.sum(); K = [c["henry_mol_kg_Pa"] for c in rec]; k = float((w * K).sum()); return dict(from_single_placements=k, error=float(math.sqrt(sum((a * c["henry_err"]) ** 2 for a, c in zip(w, rec)))), first_rung=r["henry_mol_kg_Pa"], ratio=r["henry_mol_kg_Pa"] / k)


def main(args):
    h = prov.hashes(CODE); hyd = prov.load("results/hydration.json")["guests"]["HMF"]; names = args or list(FRAMEWORKS); out = {}
    with prov.exclusive("filled"), ProcessPoolExecutor(8) as ex:
        check = against_raspa(ex) if set(names) == set(FRAMEWORKS) else list
        for name in names: out[name] = isotherm(ex, name, hyd)
        check = check()
    raw = {n: json.loads((prov.ROOT / f"results/{f}.json").read_text())["output"] for n, f in (("NU-1000", "validation"), ("ZIF-8", "validation_zif8"))}; rec = {"NU-1000": raw["NU-1000"]["structures"]["as_measured"]["conformers"], "ZIF-8": raw["ZIF-8"]["models"]["this work's charges"]["conformers"]}
    for n, r in out.items(): r["henry_check"] = henry_check(r, rec[n])
    print(json.dumps({n: {k: v for k, v in r.items() if k not in ("ln_odds", "points")} for n, r in out.items()}, indent=1))
    if set(names) != set(FRAMEWORKS): return print("not recorded: the stage needs both frameworks")
    prov.write_record(prov.ROOT / "results/filled_pores.json", stage="s6e_filled_pores", command="bin/run.py filled", tool="hmfscreen grand canonical transition-matrix Monte Carlo; PySCF SMD", tool_version=hashlib.sha256(b"".join(p.read_bytes() for p in SRC)).hexdigest()[:12], inputs=h, output=dict(raspa_cross_check=check, frameworks=out, validated=all(r["within_tolerance"] and r["converged"] for r in out.values())))
