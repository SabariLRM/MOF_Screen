"""The sampler against answers known without it."""
import math, numpy as np, pytest
from hmfscreen import db, raspa, sampling as s, widom

BOX, T = np.diag([11.0, 12.0, 13.0]), 298.0


def sites(n, h, seed=0): rng = np.random.default_rng(seed); return rng.random((n, 3)) @ h, widom.rotations(rng, n)


def test_no_weight_exceeds_two_and_they_average_to_one():
    S = sites(8, BOX); P, Q = s.place(np.random.default_rng(1), BOX, S, 40_000); w = 1 / s.density(BOX, S, P, Q); assert w.max() <= 2 and abs(w.mean() - 1) < 0.02


def test_a_peak_with_a_known_integral_is_integrated_correctly():
    """A Gaussian in position and angle on one site, too narrow for uniform sampling. Its uniform mean has a closed form up to one integral over the angle."""
    S = sites(4, BOX, 2); P, Q = s.place(np.random.default_rng(3), BOX, S, 200_000); w = 1 / s.density(BOX, S, P, Q); sp, sr = 0.4, 0.3
    d = P - S[0][0]; d -= np.round(d @ np.linalg.inv(BOX)) @ BOX; angle = np.arccos(np.clip((np.einsum("nij,ij->n", Q, S[1][0]) - 1) / 2, -1, 1)); f = w * np.exp(-(d ** 2).sum(1) / (2 * sp ** 2) - angle ** 2 / (2 * sr ** 2))
    x = (np.arange(20_000) + 0.5) * math.pi / 20_000; exact = (2 * math.pi) ** 1.5 * sp ** 3 / np.linalg.det(BOX) * float((np.exp(-x ** 2 / (2 * sr ** 2)) * (1 - np.cos(x))).sum()) * (math.pi / 20_000) / math.pi
    err = f.std() / math.sqrt(len(f)); assert err / exact < 0.03 and abs(f.mean() - exact) < 4 * err


@pytest.fixture(scope="module")
def water():
    path, g = db.cif("2015[Zn][sod]3[ASR]1"), raspa.spce(); P, Q, u, w = s.pool(s.host(path), g, None, 100_000, 11); i = s.pick(np.random.default_rng(0), u, w, T, 300); S = P[i], Q[i]
    return path, g, [s.block((path, g, S, T, 25_000, 60, 100 + 2 * k)) for k in range(6)]


def test_it_agrees_with_plain_insertion(water):
    path, g, B = water; m, e = s.block_mean([b["mean"] for b in B]); c = s.unit(s.host(path), T); p = widom.widom(s.host(path), g, T, 200_000, 5); assert abs(m * c - p["henry_mol_kg_Pa"]) < 4 * math.hypot(e * c, p["henry_err"]) and p["henry_err"] / p["henry_mol_kg_Pa"] < 0.1


def test_the_picks_for_a_second_model_give_back_the_first(water):
    """UMA's mean is formed from a few picked placements. If the second model is the classical one, the classical mean must come out."""
    B = water[2]; a = np.array([b["mean"] for b in B]); b = np.array([(x["weight"] * np.exp(-x["u"] / T)).mean() for x in B]); m, e = s.block_mean(b - a); assert abs(m) < 4 * e and e < 0.15 * a.mean()
