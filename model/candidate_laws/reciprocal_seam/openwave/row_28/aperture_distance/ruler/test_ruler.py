"""Independent controls on the scale inversion."""

import json
import math
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.aperture_distance.ruler import (
    read as r,
)


def test_frozen():
    assert r.record() == json.loads((r.HERE / "record.json").read_text())


def test_speed():
    for flat in (False, True):
        for moving in (False, True):
            obs = r.c.observe(flat=flat, moving=moving)
            with pytest.raises(ValueError):
                r.recover(obs)
            del obs["length_at_return"]
            C, p, q = r.recover(obs)
            assert C == (1 if flat else r.F(25, 16))
            assert p == q == (r.F(5, 4) if moving else 1)


def test_turn():
    with pytest.raises(ValueError):
        r.turn(1, r.F(5, 4), r.F(5, 4))
    u, v = map(math.atanh, r.turn(r.F(25, 16), r.F(5, 4), r.F(5, 4)))
    assert (u + v) / (5 * math.log(37 / 13)) == pytest.approx(0.2)
    assert 2 * math.log(2) / (5 * math.log(37 / 13)) > 0.26


def test_sharp_bound():
    for a in (0, 0.1, 2, 8):
        for u in (0, 0.125, 0.5, 0.75, 1):
            v = 1 - u
            value = math.cosh(u) * math.cosh(v) + math.cosh(a) * math.sinh(
                u
            ) * math.sinh(v)
            ceiling = 1 + math.cosh(a / 2) ** 2 * (math.cosh(1) - 1)
            assert math.cosh(1) - 1e-10 <= value <= ceiling + 1e-10
            assert math.isclose(value, ceiling) == (u == 0.5 or a == 0)
