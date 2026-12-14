"""Check the independent timing and curvature bounds and the thin interior."""

import json
from math import ceil, log
from fractions import Fraction as F
import pytest
from . import rim_tide as m
from ...runner import check


def test_records_and_constants():
    d = m.run()
    check(d, json.loads(m.OUT.read_bytes()))
    p = d["profiles"][-1]
    assert d["measured_tide"] is None
    assert d["profiles"][0] is None
    a = F(6508, 1000000)
    b = F(171, 10000)
    delta = F(1, 2**20 + 1)
    assert p["proper_depth_over_R"] < 2 * delta / a < F(294, 1000000)
    assert p["required_radial_tide_times_R2"] > a * a / (2 * delta) > F(222, 10)
    assert p["required_tide_over_exterior"] > 650
    assert a * a / (2 * delta) / (12 * b) > 108
    assert d["one_extra_tick"]["required_radial_tide_times_R2"] > 11
    with pytest.raises(ValueError):
        m.limits(0, 1, 1)


def test_smooth_control_and_scheduled_wait():
    d = m.run()
    c = d["synthetic"]
    ref = json.loads(m.source.OUT.read_bytes())["synthetic"]["profiles"]["no_offset"]
    assert 0 < c["mixture"] < 1
    assert abs(ref["J"] - c["proper_energy_integral"]) < 1e-12
    assert abs(c["power"] * log(c["z"]) - (c["rim_y"] ** -2 - 1) / 2) < 1e-10
    assert c["dimensionless_rim_tide"] > 2500
    assert (
        d["conditional_GM_over_R"][0] < c["GM_over_R"] < d["conditional_GM_over_R"][1]
    )
    for h, z in [(c["flat_one_way"], 1)] + [(h, c["z"]) for h in c["one_way_bounds"]]:
        assert ceil(h / z) == 2
        assert 1 < 3 * z - h < 2
        assert [ceil((s + 1 - s % 2) * z + h) for s in [2, 3, 4]] == [5, 5, 7]
        # The sampled relay alternative with its original fixed margin.
        assert (2**20 + 3) * (z - 1) < 0.040 < 0.165
        assert h / 2 < 0.732
        assert ceil((1 + 0.165 + h / 2) / z) == 2
        assert 1 < 4 * z - 3 * h / 2 < 2
        assert [ceil((s + 2 - s % 2) * z + h / 2) for s in [2, 3, 4]] == [5, 5, 7]
        for n in [0, 128, 2**14, 2**20]:
            assert ceil((n + 2) * z + h / 2) == n + 3
            assert ceil((n + 1) * z + h) == n + 3
    # At a fixed positive slope this profile cannot fit arbitrarily late tags.
    n = 2**25
    assert ceil((n + 1) * c["z"] + c["one_way_bounds"][0]) > n + 3


def test_quadratic_threshold():
    for a in [F(1, 50), F(1, 100)]:
        e = F(1, 2**20 + 1)
        width = 2 * e / a
        tide = a * a / (2 * e)
        assert 1 - a * width + tide * width * width / 2 == 1 - e
        assert -a + tide * width == 0
