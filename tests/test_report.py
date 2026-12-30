import pytest
from conftest import latest
from hmfscreen import prov, report as r, report_text as t


def test_a_sentence_the_records_do_not_support_stops_the_report():
    assert r.so(1 < 2, "fine") == "fine"
    with pytest.raises(ValueError, match="no longer support"): r.so(False, "wrong")


def test_a_missing_value_is_shown():
    assert r.md(["a", "b"], [[1, None], ["x|y", 0]]).splitlines()[2:] == ["| 1 | `None` |", "| x/y | 0 |"]


def test_ranges_and_factors_read_as_words():
    assert r.span(dict(low_mg_g=181.2, high_mg_g=243.8)) == "181 to 244" and r.span(dict(low_mg_g=73.1, high_mg_g=73.2)) == "73"
    assert t.off(1.148) == "14 times too strongly" and t.off(-3.295) == "2,000 times too weakly" and t.factor(0.5) == "3.2" and t.off(7.2) == "16 million times too strongly" and t.names("abc") == "a, b and c" and t.names(["x"]) == "x"


def test_every_database_entry_is_on_the_shortlist_or_excluded_with_a_reason():
    """Copies count with the framework they are listed under. A measured framework that fails a gate stands in both files, marked as excluded."""
    import csv
    from hmfscreen import db
    for k in "AB":
        S, E = (list(csv.DictReader(open(prov.ROOT / latest(f"report/{f}_{k}.csv"), encoding="utf-8"))) for f in ("shortlist", "exclusions")); on = {}
        for x in S: on.update({i: x["list"] for i in [x["database_id"], *x["copies"].split("; ")] if i not in ("None", "")})
        off = {x["database_id"] for x in E}; assert all(x["reason"] not in ("", "None") for x in E) and all(x["basis"] not in ("", "None") for x in S)
        assert on.keys() | off == set(db.table().index) and all(on[i] == "excluded" for i in on.keys() & off)
