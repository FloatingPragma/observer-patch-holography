import json
from fractions import Fraction as F

from .history_check import compare
from . import lens_energy as m
from .test_lens_ruler import lens_interval


def test_rates_and_reader():
    data = m.read()
    compare(data, json.loads(m.OUT.read_bytes()), ("rates",))
    for trial in data["rates"]:
        for same, odd in trial:
            assert abs(m.UNIT - 2 * same - odd) <= 1
    assert data["rates"][2][0] != data["rates"][2][1]
    assert data["rates"][2][4] != data["rates"][2][0]


def test_middle_only_lower():
    assert lens_interval(F(".95"), F(".8"))[1] < F(".487") < F(".495")
    t = m.lens_ruler.fraction(0, F("1.6"))
    assert t == F(".056")
    assert 1 - 2 * F(".505") + t == F(".046")


def test_long_pair_misses_both_zero_offset_lenses():
    for model, values in [
        ("reciprocal", (".8134", ".8307", ".745", ".686", ".722", ".29")),
        ("linear", (".9056", ".9298", ".76", ".70", ".71", ".295")),
    ]:
        low, high, d, h, u, r = map(F, values)
        for a in (0.147, 0.154):
            prediction = m.lens_ruler.predict(a, model == "reciprocal")
            assert float(low) < prediction["angular_radius"] < float(high)
        assert lens_interval(low, d)[0] > F(".505")
        assert lens_interval(high, 2 * h)[1] < F(".1633")
        # The point on the perpendicular bisector leaves the middle ball.
        assert m.lens_ruler.fraction(0, F("1.2")) > F(".1638")
        assert d * d - h * h > r**2
        bound = (F(".8") ** 2 - d**2) / (4 * F(".9") ** 2 * F(".6") * r)
        assert bound < F(".152") and 1 - bound**2 > F(".988") ** 2
        assert F(".012") * r * u < F(".83") * (r + u - 1)
        assert (r + u) * high < 1
        assert F(".8") * high <= F(".76")
        assert h * h + u * u < 1


def test_private_fraction_control():
    # In Euclidean space on a line, separation 1 gives adjacent .3125,
    # zero triple and private fraction .375. Those volumes can be assigned
    # to the two end contacts, two shared contacts and one three-way reader.
    f = m.lens_ruler.fraction(0, 1)
    assert f == 5 / 16 and m.lens_ruler.fraction(0, 2) == 0
    assert 1 - 2 * f == 3 / 8
