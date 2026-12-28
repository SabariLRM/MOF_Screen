import numpy as np
from hmfscreen import rank

ROW = dict(room=1.0, pi=1.0, hbond=1.0, dry=5.0, dry_eqeq=None, room_spread=0.0, dry_error=0.0, pi_overlap=1.0, hbond_overlap=1.0, flags=[], stability_evidence="none")
row = lambda i, **k: dict(ROW, coreid=i, **k)


def test_tiers_are_non_dominated_layers():
    assert rank.tiers([[2, 2], [1, 1], [3, 0], [0, 0], [1, 1]]).tolist() == [1, 2, 1, 3, 2]


def test_every_tier_is_dominated_only_from_above():
    X = np.random.default_rng(0).random((60, 3)); t = rank.tiers(X)
    for i in range(60):
        above = [(X[j] >= X[i]).all() and (X[j] > X[i]).any() for j in range(60) if t[j] == t[i]]; assert not any(above)
        if t[i] > 1: assert any((X[j] >= X[i]).all() for j in range(60) if t[j] == t[i] - 1)


def test_missing_hydrophobicity_never_helps():
    got = {r["coreid"]: r["tier"] for r in rank.order([row("a", dry=None), row("b", dry=5.0), row("c", dry=6.0)])}; assert got == {"c": 1, "a": 2, "b": 2}


def test_flags_and_evidence_order_a_tier_but_never_move_a_framework_out_of_it():
    got = rank.order([row("a", flags=["x"]), row("b"), row("c", stability_evidence="this_framework")]); assert [r["coreid"] for r in got] == ["c", "b", "a"] and {r["tier"] for r in got} == {1}


def test_share_of_draws_follows_the_errors():
    w = rank.steadiness([row("a", dry=6.0), row("b", dry=5.0)]); assert w == {"a": 1.0, "b": 0.0}
    w = rank.steadiness([row("a", dry=5.0, dry_error=1.0), row("b", dry=5.0, dry_error=1.0)]); assert abs(w["a"] - 0.5) < 0.1 and abs(w["a"] + w["b"] - 1) < 1e-9


def test_every_way_of_computing_water_affinity_counts_with_its_own_error():
    w = rank.steadiness([row("a", dry=6.0, dry_soft=4.0), row("b", dry=5.0, dry_soft=5.0)]); assert abs(w["a"] - 0.5) < 0.1 and abs(w["a"] + w["b"] - 1) < 1e-9
    w = rank.steadiness([row("a", dry=6.0, dry_eqeq=4.0, dry_soft=4.0), row("b", dry=5.0)]); assert abs(w["a"] - 1 / 3) < 0.1
    w = rank.steadiness([row("a", dry=6.0, dry_soft=6.0, dry_soft_error=100.0), row("b", dry=5.0)]); assert abs(w["a"] - 0.75) < 0.1


def test_half_the_draws_use_the_contacts_with_small_overlaps():
    w = rank.steadiness([row("a", pi=2.0), row("b", pi=1.0, pi_overlap=2.0)]); assert abs(w["a"] - 0.5) < 0.1 and abs(w["a"] + w["b"] - 1) < 1e-9


def test_copies_of_a_framework_are_listed_once():
    r = rank.distinct([row("a", key=("a", "b"), flags=["x"]), row("b", key=("a", "b")), row("c", key=("c",))]); assert [(x["coreid"], x["copies"]) for x in r] == [("b", ["a"]), ("c", [])]
