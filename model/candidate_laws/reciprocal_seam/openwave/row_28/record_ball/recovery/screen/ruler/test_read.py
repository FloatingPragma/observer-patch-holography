from fractions import Fraction as Q
from itertools import permutations
import json

from . import read, sky


def test_replay():
    result = read.audit()
    assert (
        json.dumps(result, indent=2) + "\n" == (read.HERE / "record.json").read_text()
    )
    assert all(
        min(row["required_error_ppm"].values()) > 30000 for row in result["windows"][1:]
    )


def test_setting_cannot_select_orientation():
    v = sky.descend(sky.screen.track(sky.screen.isolation.RECEIVER), sky.roots(), True)
    expected = sky.triangle(v)["aspect"]
    for t in permutations(v):
        assert sky.triangle(t)["aspect"] == expected


def test_positive_control():
    # M=9 H^-1 C H^-1. Supply a flat triangle and check the same
    # aspect on both sides even after multiplying the ruler by 7.
    from sympy import Matrix

    h = Matrix([[2, 1], [1, 2]])
    triangle = Matrix([[2, -1], [-1, 3]])
    c = h * triangle * h / 9
    tri = [str(c[i, j]) for i, j in [(0, 0), (0, 1), (1, 1)]]
    rho = read.envelope(dict(lower=tri, upper=tri))
    s = 2 + 3 + (2 + 3 - 2)
    d = sky.V.mpf(s**2) / (12 * 5) - 1
    assert read.gap(rho, sky.box(sky.aspect(d))) == 0
    larger = [str(49 * Q(x)) for x in tri]
    assert rho == read.envelope(dict(lower=larger, upper=larger))
    assert (
        read.envelope(dict(lower=["2", "1", "2"], upper=["2", "1", "2"]))[0] == read.OUT
    )


def test_second_record_necessary():
    x = read.transfer(read.single.pilot.geometry())
    actual, changed = x["actual"], x["double_7"]
    assert actual[:2] == changed[:2] == ["0", "0"]
    assert Q(actual[2]) == 2 * Q(changed[2]) == Q(1, 810)
