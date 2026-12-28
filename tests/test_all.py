from hmfscreen import all as a


def test_an_identical_output_shows_no_difference():
    x = dict(n=[1, 2.5, None], k=dict(name="a", v=True)); assert a.compare(x, x)["different"] == 0 and a.compare(x, x)["values"] == 5


def test_every_changed_number_is_found_and_measured():
    r = a.compare(dict(v=[1.0, 2.0]), dict(v=[1.0, 2.2])); assert (r["different"], r["only_in_one"]) == (1, 0) and abs(r["largest_relative_change"] - 0.0909) < 1e-3


def test_a_new_row_does_not_make_the_rows_after_it_look_changed():
    row = lambda n: dict(name=n, v=len(n)); r = a.compare(dict(R=[row("a"), row("cc")]), dict(R=[row("a"), row("bbb"), row("cc")])); assert r["different"] == r["only_in_one"] == 2
