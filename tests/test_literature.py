import math, pytest
from hmfscreen import literature as l, prov


@pytest.fixture
def tables(monkeypatch):
    def use(rows): monkeypatch.setattr(prov, "cfg", lambda n: dict(literature=dict(selectivity=rows), sources={}, operating=dict(feed=dict(concentrations_g_per_L=dict(HMF=5.0, levulinic_acid=20.0, formic_acid=10.0))))[n])
    return use


ROW = {"adsorbent": "x", "class": "MOF", "doi": "10.1/x", "access": "abstract"}


def test_factor_is_the_ratio_of_uptakes_over_the_ratio_of_concentrations(tables):
    tables([dict(ROW, uptake_mg_g=dict(HMF=100.0, levulinic_acid=50.0), initial_g_L=dict(HMF=2.0, levulinic_acid=4.0))]); r = l.pairs()[0]
    assert r["alpha"] == pytest.approx(4.0) and r["hmf_per_other_at_feed"] == pytest.approx(1.0) and r["together"] == ["levulinic_acid"]


def test_a_factor_printed_the_other_way_round_is_inverted(tables):
    tables([dict(ROW, alpha=dict(levulinic_acid=4.0), alpha_is="other over HMF")]); r = l.pairs()[0]; assert r["alpha"] == 0.25 and "inverted" in r["how"]


def test_no_uptake_seen_gives_none_and_not_infinity(tables):
    tables([dict(ROW, uptake_mg_g=dict(HMF=100.0, formic_acid=0.0), initial_g_L=dict(HMF=2.0, formic_acid=4.0), undetected=["glucose"])]); r = {x["other"]: x for x in l.pairs()}
    assert r["formic_acid"]["alpha"] is None and r["glucose"]["alpha"] is None and "no uptake" in r["glucose"]["how"]


def test_langmuir_value_and_error():
    f = dict(q_max_mg_g=200.0, q_max_se=10.0, K_per_M=126.11, K_se=12.611); v, e = l.langmuir(f, 1.0); assert v == pytest.approx(100.0)          # K = 1 L/g
    assert e == pytest.approx(math.hypot(5.0, 100.0 * 0.1 / 2)) and l.langmuir(dict(q_max_mg_g=200.0, K_L_per_mg=0.001), 1.0) == (pytest.approx(100.0), None)


def test_reading_between_two_points_carries_their_errors():
    v, e = l.between([(0, 0, 0, 0), (4, 80, 0.1, 3), (6, 100, 0.1, 3)], 5); assert v == 90 and e == pytest.approx(math.hypot(3, 1.0))


def test_what_the_papers_print_can_be_worked_out_again():
    assert all(c["agrees"] is not False for c in l.checks())
