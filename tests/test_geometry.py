from hmfscreen import geometry, identity, prov


def test_the_band_belongs_to_neither_side():
    f = dict(doi="x"); assert [geometry.admit(p, 4.1, 6.6, None) for p in (6.6, 6.59, 4.1, 4.09)] == ["admits", "band", "band", "rejected"] and geometry.admit(4.09, 4.1, 6.6, f) == "admits_flexible"


def test_zeo_output_is_read():
    assert geometry.parse_res("s.res    11.38 3.40 11.37\n") == dict(lcd=11.38, pld=3.40, lfpd=11.37)


def test_a_closed_form_is_rejected_only_beside_its_open_copy():
    r = prov.load("results/geometry.json"); F = r["frameworks"]; n = 0
    for i, x in F.items():
        if x["verdict"] == "closed_form": n += 1; assert x["open_copy"] in identity.groups()[i] and F[x["open_copy"]]["pld"] >= r["lower_A"] > x["pld"]
        if x["verdict"] == "rejected": assert all(F[j]["pld"] < r["lower_A"] for j in identity.groups()[i])
    assert n == r["counts"]["closed_form"] > 0
