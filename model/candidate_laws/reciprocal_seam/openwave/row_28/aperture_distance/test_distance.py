"""Replay the aperture and independent scalar controls."""

from fractions import Fraction as F
from itertools import combinations
import json
import math

import pytest

from . import control, flashes


def test_replay():
    assert json.loads((control.HERE / "control.json").read_text()) == control.record()
    data = json.loads((control.HERE / "flashes.json").read_text())
    assert data == json.loads(json.dumps(flashes.record()))
    intervals = []
    for i in ("2", "18"):
        row = data["estimates"][i]
        ang = list(map(math.radians, row["angles"]))

        def sine(a, b):
            return abs(math.sin((ang[a] - ang[b]) / 2))

        r = sine(0, 1) * sine(2, 3) / (sine(0, 2) * sine(1, 3))
        assert abs(r - float(F(row["ratio"][0]))) < 1e-7
        intervals.append(list(map(F, row["with_direction_error"])))
    assert intervals[1][1] < F(384, 1000) < F(421, 1000) < intervals[0][0]


def test_two_tips_in_motion():
    for flat in [True, False]:
        a = control.observe(flat, True)
        # Both sky maps differ under the two end boosts. Each gives the same cross ratio.
        s, t = [[F(v) for v in a[name]] for name in ["at_send", "at_return"]]
        assert s != t

        def X(x):
            return x[0] * x[7] / (x[1] * x[5])  # 01,23 vs 02,13 among five points

        assert X(s) == X(t)
        b = control.reduce(a)
        assert b["centre"] == ["1/8", "1/4", "1/4", "3/8"]
        assert F(b["Lambda"]) == (0 if flat else F(3, 25))
        a["length_at_return"] = str(2 * F(a["length_at_return"]))
        assert 4 * F(control.reduce(a)["Lambda"]) == F(b["Lambda"])
        # Alter both frequency transfers for the withheld relay only.
        a["relay"][-1][1:] = [str(2 * F(y)) for y in a["relay"][-1][1:]]
        with pytest.raises(ValueError, match="extra flash"):
            control.reduce(a)


def test_disjoint_four_source_release():
    d = json.loads((control.HERE / "flashes.json").read_text())
    for i in ["2", "18"]:
        r = d["estimates"][i]
        m = [[F(x) for x in row] for row in r["first_changes"]]
        assert not any(flashes.code(m, list(map(F, r["null"]))))
        assert all(
            any(flashes.code(m, [int(j == k) for k in range(4)])) for j in range(4)
        )
        # Each receiver can separate all words with just three selected sides.
        ids = [j for j in range(6) if any(col[j] for col in m)]
        assert ids
        seq = [flashes.code(m, k) for k in flashes.product((-1, 0, 1), repeat=4)]
        assert any(
            len({tuple(v[j] for j in js) for v in seq}) == 81
            for js in combinations(ids, 3)
        )


def test_same_first_panel():
    from . import short

    r = short.entry()
    assert json.loads(json.dumps(r)) == json.loads(
        (control.HERE / "short.json").read_bytes()
    )
    assert F(r["sine_half_angle"][0]) > F(81, 100)
    # With real signed weights, changing just one additional direction
    # between the records must take the moment off the first line.
    x, y = [list(map(F, t)) for t in r["returns_at_17"]]
    assert x[:-1] == y[:-1] and x[-1] == 0 < y[-1]


def test_scope_checks():
    z = control.observe(True, False)
    for relay in z["relay"]:
        relay[1] = "1/2"
    with pytest.raises(ValueError, match="outside this branch"):
        control.reduce(z)
    z = control.observe()
    z["at_return"][-1] = str(F(z["at_return"][-1]) / 2)
    with pytest.raises(ValueError, match="angular cross ratios"):
        control.reduce(z)
    z = control.observe()
    z["length_at_return"] = "-1"
    with pytest.raises(ValueError, match="positive distance"):
        control.reduce(z)
