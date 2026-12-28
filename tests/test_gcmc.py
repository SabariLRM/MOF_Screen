"""The filled-pore simulation against answers that are known without it."""
import functools, math
import numpy as np
import pytest
from scipy.special import erfc
from hmfscreen import db, gcmc, guests, prov, sampling, validate, widom

T = 298.0


@functools.lru_cache
def zif8(): h = sampling.host(db.cif(validate.ZIF8)); return h, gcmc.System(h, [guests.model("HMF", k) for k in range(3)])


@functools.lru_cache
def start(n=25_000):
    """Sites and an insertion list, small enough for a test."""
    h, S = zif8(); M = [guests.model("HMF", k) for k in range(3)]; sites = []
    for k, m in enumerate(M): P, Q, u, w = sampling.pool(h, m, None, 2 * n, k); i = sampling.pick(np.random.default_rng(k), u, w, T, 500); sites.append((P[i], Q[i]))
    return sites, gcmc.draw(h, M, sites, n, 5)


def ewald(q, x, H, mol, a=0.35, rc=11.9, kmax=4.2):
    """Coulomb energy between different molecules and their images, K: the full Ewald sum less that of each molecule with its own images."""
    V = abs(np.linalg.det(H)); n = np.ceil(kmax * np.linalg.norm(H, axis=1) / (2 * np.pi)).astype(int); k = np.stack(np.meshgrid(*[np.arange(-i, i + 1) for i in n], indexing="ij"), -1).reshape(-1, 3) @ (2 * np.pi * np.linalg.inv(H).T)
    k2 = (k ** 2).sum(1); keep = (k2 > 1e-9) & (k2 < kmax ** 2); k, k2 = k[keep], k2[keep]

    def total(q, x):
        d = x[:, None] - x[None]; f = d @ np.linalg.inv(H); f -= np.rint(f); r = np.linalg.norm(f @ H, axis=2); np.fill_diagonal(r, 1e9)
        return widom.KE * (2 * np.pi / V * (np.exp(-k2 / (4 * a * a)) / k2 * abs(np.exp(1j * (k @ x.T)) @ q) ** 2).sum() - a / math.sqrt(np.pi) * (q ** 2).sum() + 0.5 * (q[:, None] * q[None] * np.where(r < rc, erfc(a * r) / r, 0)).sum())
    return total(q, x) - sum(total(q[mol == i], x[mol == i]) for i in np.unique(mol))


def test_energy_with_the_framework_is_that_of_the_insertion_kernel():
    h, S = zif8(); rng = np.random.default_rng(1)
    for k in range(3):
        P, Q = rng.random((2000, 3)) @ h.h, widom.rotations(rng, 2000); a = h.energy(guests.model("HMF", k), P, Q); i = np.flatnonzero(a < 5000)
        assert len(i) > 50 and np.abs(S.energies(P[i], Q[i], np.full(len(i), k))[0] - a[i]).max() < 1e-6


def test_energy_between_guests_is_that_of_a_full_ewald_sum():
    h, S = zif8(); sites, pools = start(); hyd = prov.load("results/hydration.json")["guests"]["HMF"]
    trace, (P, R, K), *_ = S.run(gcmc.lnz([1.0, 0.3, 0.3], S.V, T), T, pools, sites, 40_000, 4000, 1); n = len(P); u, g = S.energies(P, R, K); assert n > 5 and np.allclose(trace[-1], [n, u.sum(), g])
    X = np.concatenate([p + S.keep["g"][k] @ r.reshape(3, 3).T for p, r, k in zip(P, R, K)]); q = np.concatenate([S.keep["q"][k] for k in K]); mol = np.repeat(np.arange(n), 15); lj = np.concatenate([guests.model("HMF", k)["lj"] for k in K]); H = S.keep["H"]
    f = (X[:, None] - X[None]) @ np.linalg.inv(H); f -= np.rint(f); r = np.linalg.norm(f @ H, axis=2); r[mol[:, None] == mol[None]] = 1e9
    s6 = ((lj[:, None, 1] + lj[None, :, 1]) / 2 / r) ** 6; e = 0.5 * np.where(r < 12, 4 * np.sqrt(lj[:, None, 0] * lj[None, :, 0]) * s6 * (s6 - 1), 0).sum() + ewald(q, X, H, mol)
    assert abs(g - e) / n * widom.C.R / 1000 < 0.5                      # kJ/mol per molecule


@pytest.mark.parametrize("tries", [1, 40])
def test_at_most_one_molecule_gives_henrys_law(tries):
    h, S = zif8(); sites, pools = start(); P, Q, U, L, total = pools; K = [float(np.exp(-l - u / T).sum() / total) for u, l in zip(U, L)]; z = np.log([1 / (3 * k) for k in K])   # each conformer a third of x = 1
    trace, *_ = S.run(z, T, pools, sites, 400_000 if tries == 1 else 150_000, 20, 2, nmax=1, tries=tries); n = trace[:, 0].reshape(20, -1).mean(1); m, e = sampling.block_mean(n[2:]); assert e < 0.03 and abs(m - 0.5) < 4 * e + 0.01


def test_fugacity_carries_the_hydration_energy_once():
    hyd = prov.load("results/hydration.json")["guests"]["HMF"]; mw = gcmc.guests_mw(); a, b = (gcmc.fugacities(1.0, [dict(g, dG_hyd_kcal=g["dG_hyd_kcal"] + x) for g in hyd], T, mw) for x in (0, 1)); assert np.allclose(b / a, math.exp(validate.KCAL / (widom.C.R * T))) and np.allclose(gcmc.fugacities(3.0, hyd, T, mw), 3 * a)
    K = np.array([1.0, 2.0, 3.0]); slope = validate.combine(K, [g["gas_Eh"] for g in hyd], [g["dG_hyd_kcal"] for g in hyd], T); assert (K * a).sum() * mw == pytest.approx(slope)


@pytest.mark.parametrize("tries", [1, 40])
def test_odds_between_neighbouring_numbers_are_exact_for_guests_that_ignore_each_other(tries):
    """Without forces the odds of N+1 against N are x/(N+1), whatever the bias, wherever the walk starts and however many places a move looks at."""
    h = sampling.host(db.cif(validate.ZIF8)); m = dict(symbols=["He"], charges=[0.0], lj=[(0.0, 3.0)], xyz=[[0, 0, 0]]); S = gcmc.System(h, [m]); P = gcmc.draw(h, [m], [(np.zeros((1, 3)), np.eye(3)[None])], 100_000, 3); x = 3.0 / float(np.exp(-P[3][0]).sum() / P[4])
    stat, state = np.zeros((9, 4)), None
    for b in range(4): _, state, _, s = S.run([math.log(x)], T, P, [(np.zeros((1, 3)), np.eye(3)[None])], 60_000, 60_000, 5 + b, state, nmax=8, eta=gcmc.bias(stat), tries=tries); stat += s
    r = gcmc.log_ratio(stat)[0]; assert np.allclose(r, np.log(3.0 / np.arange(1, 9)), atol=0.06) and gcmc.loading(np.log(3.0 / np.arange(1, 40)), 1.0) == pytest.approx(3.0)


def test_half_uptake_is_read_and_found():
    P = [dict(c=c, q=q, dc=0.1, dq=1.0) for c, q in ((1.0, 20.0), (2.0, 60.0), (8.0, 100.0))]; h, c, e = gcmc.half(P); assert (h, c) == (50.0, 1.75) and e == pytest.approx(math.hypot(0.1, math.hypot(1, 0.5) / 40))
    r = np.log(3.0 / np.arange(1, 60)); assert gcmc.reaches(r, 2.0, 6.0) == pytest.approx(4.0) and gcmc.reaches(r[:4], 2.0, 9.0) is None
    for n, half in (("ZIF-8", 2.16), ("NU-1000", 1.22)): assert gcmc.half(gcmc.measured(n))[1] == pytest.approx(half, abs=0.01)


def test_numbers_never_reached_count_as_impossible():
    s = np.zeros((3, 6, 4)); s[:, :3] = 1.0; s[:, 1, 2] = 0.5; w = dict(stat=s); r = gcmc.ladder([w]); assert len(r) == 2 and r[0] == pytest.approx(math.log(2))


def test_two_runs_that_disagree_have_a_wide_error():
    assert gcmc.pair([(1.0, 0.1), (1.0, 0.1)]) == (1.0, pytest.approx(0.0707, abs=1e-3)) and gcmc.pair([(1.0, 0.1), (3.0, 0.1)]) == (2.0, 1.0)
