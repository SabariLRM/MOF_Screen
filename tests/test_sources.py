from hmfscreen import sources as s


def test_numbers_of_one_entry_must_stand_together():
    page = [{1.0, 2.0}, {3.0}, set(), {9.0}, {2.0, 3.0, 1.0}]; assert s.span([1.0, 2.0, 3.0], page) == 1 and s.span([1.0, 9.0], page) == 2 and s.span([7.0], page) is None


def test_small_constants_are_looked_for_as_printed():
    assert s.numbers(dict(a=[1.5, "text", None, True], b=0.00042)) == [1.5, 4.2]
