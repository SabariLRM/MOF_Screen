from hmfscreen import tested as t


def row(n, lo, hi, call="supported", decision="ranked"): return dict(name=n, low_mg_g=lo, high_mg_g=hi, decision=decision, stability=dict(call=call))


def test_ranges_that_overlap_share_a_rank():
    r = {x["name"]: x["rank"] for x in t.place([row("a", 270, 275), row("b", 203, 208), row("c", 181, 244), row("d", 129, 132), row("e", 500, 510, "contested"), row("f", 900, 900, decision="excluded")])}
    assert r == dict(a=1, b=2, c=2, d=4, e=1, f=None)


def test_the_first_reason_against_a_framework_is_the_one_given():
    b, up, st = dict(role="positive", note="n", caveat="c"), dict(implausible=False, low=1.0, none_because=None), dict(call="supported", note="s"); gate = dict(failed=None, reason=None)
    assert t.decide(b, up, st, gate) == ("ranked", None)
    assert t.decide(b, up, dict(st, call="degrades"), gate) == ("excluded", "s")
    assert t.decide(b, up, st, dict(failed="s2_geometry", reason="narrow")) == ("excluded", "narrow")
    assert t.decide(dict(b, role="prefers_other"), up, st, gate) == ("set aside", "n")
    assert t.decide(b, dict(up, implausible=True), st, gate) == ("set aside", "c")
    assert t.decide(b, dict(up, low=None, none_because="no isotherm"), st, gate) == ("not comparable", "no isotherm")


def test_only_a_test_at_the_feed_or_in_stronger_acid_counts():
    assert t.near([2, 11], 2.21) and t.near(1, 2.21) and not t.near([4, 11], 2.21) and not t.near(7, 2.21) and not t.near("stomach acid", 2.21) and not t.near(None, 2.21)
