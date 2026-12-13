"""Check coverage independently against registered one-link sectors."""

import json
from pathlib import Path

import numpy as np
import pytest

from ...dynamics import Sector
from ...runner import check
from . import contact_coverage as m
from .formation_cost import infer

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_intersections():
    check(m.read(), DATA)
    assert len(DATA["groups"]) == 25
    assert DATA["bookings"] == dict(
        count=52699118, eligible_lower=28537207, eligible_upper=28747429
    )
    assert DATA["strict"] == dict(
        count=12501370, eligible_lower=12501370, eligible_upper=12501370
    )
    assert DATA["with_issuer_counts"] == dict(
        third_double_upper=164892,
        third_minus3_lower=45330,
        bookings_lower=28582537,
        quiet_lower=26620164,
        distinct_strict_or_quiet_lower=39121534,
    )
    assert DATA["unbooked_quiet"] == 321704239
    for r in DATA["groups"].values():
        assert 0 <= r["eligible_lower"] <= r["eligible_upper"] <= r["count"]
        assert (r["example"] is None) == bool(r["reason"])


def test_distinguish_load_from_charge():
    g = DATA["groups"]
    assert g["formed_to_third/-3"]["launches"] == ["UD", "UL"]
    assert g["formed_to_third/3"]["launches"] == ["LU", "LV"]
    assert g["held_to_nonsingle/-3"]["launches"] == ["UD"]
    assert g["held_to_nonsingle/-1"]["launches"] == ["CV"]
    assert g["held_to_nonsingle/3"]["launches"] == ["LV"]
    assert not g["held_to_nonsingle/-4"]["eligible_upper"]
    assert not g["held_to_held/0"]["eligible_upper"]
    assert g["strict/0"]["example"]["delta"] == 3
    with pytest.raises(ValueError):
        Sector(((0, 1),), {0: 4, 1: 6}, (0,))
    # Equal charge can still carry distinguishable labels.
    assert abs(Sector(((0, 1),), {0: 4, 1: 0}, (0,)).evolve(2)[1]) ** 2 > 0.99999
    with pytest.raises(ValueError):
        m.cost(0, 0)


def test_all_routed_comparisons():
    for r in DATA["groups"].values():
        if r["example"] is None:
            continue
        for labels in r["launches"]:
            word = ["VCCCULD".index(x) for x in labels]
            e = r["example"]
            for f in (e["release_field"], -2, 6):
                s = Sector(((0, 1),), dict(enumerate(word)), (f,))
                assert s.fluxes[1][0] - f == e["delta"]
                v = m.cost(e["delta"], f)
                if f == e["release_field"]:
                    check(v, e)
                a, b = s.evolve(1)
                vals = [abs(b) ** 2, abs(s.evolve(2)[1]) ** 2, abs(a - b) ** 2 / 2]
                h = s.hamiltonian
                lo, hi = np.linalg.eigvalsh(h)
                measured = infer(*vals)
                np.testing.assert_allclose(
                    vals + [hi - lo, h[0, 0] - lo],
                    [v[k] for k in ("p1", "p2", "odd", "gap", "excess")],
                    rtol=0,
                    atol=1e-12,
                )
                for k in ("gap", "excess"):
                    assert measured[k][0] < v[k] < measured[k][1]
