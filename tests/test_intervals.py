import math
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from kpcvar.intervals import combine, interval_error, is_censored, parse_interval


def test_exact_value():
    assert parse_interval("16") == (4.0, 4.0)


def test_lower_bound():
    low, high = parse_interval(">64")
    assert (low, high) == (6.0, math.inf)
    assert is_censored((low, high))


def test_upper_bound_with_unicode_sign():
    assert parse_interval("≤0.06") == (-math.inf, math.log2(0.06))


def test_combination_takes_the_active_agent():
    assert parse_interval("4/4") == (2.0, 2.0)


def test_nonsense_is_rejected():
    assert parse_interval("not a number") is None


def test_compatible_reports_intersect():
    assert combine([(3.0, math.inf), (-math.inf, 6.0)]) == (3.0, 6.0)


def test_contradictory_reports_stay_wide():
    low, high = combine([(5.0, 5.0), (-math.inf, 1.0), (-math.inf, 2.0)])
    assert low <= high


def test_prediction_inside_a_bound_is_not_an_error():
    assert interval_error(9.0, (3.0, math.inf)) == 0.0
    assert interval_error(1.0, (3.0, math.inf)) == 2.0
