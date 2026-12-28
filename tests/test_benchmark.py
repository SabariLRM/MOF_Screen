import pytest
from hmfscreen import benchmark as b


def test_exact_limits_match_the_published_table():
    """Clopper-Pearson limits: 1 of 2 and 2 of 2."""
    assert b.interval(1, 2) == pytest.approx([0.0126, 0.9874], abs=1e-4) and b.interval(2, 2) == pytest.approx([0.1581, 1], abs=1e-4) and b.interval(0, 3) == pytest.approx([0, 0.7076], abs=1e-4)


def test_a_corrected_verdict_does_not_improve_the_first_figure():
    B = [dict(name=n, role="positive", set=s, coreid=n) for n, s in (("p", "original"), ("q", "original"), ("r", "supplied"))] + [dict(name="x", role="prefers_other", set="supplied", coreid="x"), dict(name="y", role="positive", set="original")]
    v = {n: dict(failed=f) for n, f in dict(p=None, q=None, r="s3_stability", x=None).items()}; r = b.recall(B, v, "A", [dict(name="q", scenarios=["A"])])
    assert (r["original"]["as_first_run"]["kept"], r["original"]["now"]["kept"], r["original"]["now"]["of"]) == (1, 2, 2) and r["enlarged"]["now"]["lost"] == ["r"] and r["enlarged"]["now"]["of"] == 3
    assert b.recall(B, v, "B", [dict(name="q", scenarios=["A"])])["original"]["as_first_run"]["kept"] == 2


def test_softer_hydrogen_changes_only_frameworks_that_have_hydroxyl_groups():
    """The published pass has to give the energies of the UMA comparison again; the softer one may only touch UiO-66, where water sits at a hydroxyl group."""
    from hmfscreen import prov
    known = {r["name"]: r["classical_kJ_mol"] for r in prov.load("results/ml_dft.json")["rows"]}; q = {r["name"]: r for r in b.relaxed()["rows"]}
    assert {n: r["published_kJ_mol"] for n, r in q.items()} == pytest.approx(known, abs=1e-6)
    assert all(r["softer_kJ_mol"] == r["published_kJ_mol"] and r["hydrogen_bond"] is None for n, r in q.items() if n.startswith("ZIF-8"))
    w = q["UiO-66 water"]; assert 1.7 < w["hydrogen_bond"]["H_to_O_A"] < 2.1 and w["hydrogen_bond"]["angle_deg"] > 150 and w["softer_kJ_mol"] < 0 < w["published_kJ_mol"]


def test_the_strict_contact_rule_misses_a_hydrogen_bond_in_uio66():
    """HMF relaxed by UMA in UiO-66 accepts a hydrogen bond from the metal node, with other atoms inside their Bondi radii by less than the second pass allows."""
    from hmfscreen import channels
    h = next(r for r in b.relaxed()["rows"] if r["name"] == "UiO-66 HMF"); assert h["hydrogen_bond"]["H_to_O_A"] < 2.5 and h["hydrogen_bond"]["angle_deg"] > 150 and 0.1 < h["largest_overlap_A"] < channels.TH["contact_overlap_soft"]
    assert all(r["hydroxyl_to_ring"]["H_to_centre_A"] < 2.6 and r["hydroxyl_to_ring"]["off_axis_deg"] < 40 for r in b.relaxed()["rows"] if r["name"].startswith("ZIF-8"))
