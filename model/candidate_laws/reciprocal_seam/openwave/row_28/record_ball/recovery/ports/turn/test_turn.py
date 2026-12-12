import json
from itertools import permutations
from math import cos, pi, sin

import numpy as np
import pytest
from mpmath import mp

from . import read as t
from ...screen import read as screen


@pytest.fixture(scope="module")
def receipt():
    r = t.record()
    assert r == json.loads((t.HERE / "record.json").read_bytes())
    return r


def test_received(receipt):
    pairs = json.loads(t.RAW.read_bytes())
    for i, (rows, result) in enumerate(zip(pairs, receipt["comparisons"], strict=True)):
        assert result["signed_chart"] == [31, 31, 30, 30][i]
        for name in ("midpoint", "rotated", "equal"):
            assert result[name]["signed_chart"] == result["signed_chart"]
            for row, panel in zip(rows, result[name]["ends"], strict=True):
                assert panel["remaining_margin"][0] > 32_000_000
                if name != "equal":
                    assert panel["choice"] == row["mouths"]
                    assert len(panel["at_zero"]) == 2
                    assert panel["score_gap_scaled"][0] > 5_860_000_000
                else:
                    assert len(panel["at_zero"]) == 1
            assert (result[name]["pointers"] == result["pointers"]) == (
                name != "equal" or i == 3
            )
    # A changed launched pointer cannot pass as a matched booking.
    a, b = pairs[0]
    data = bytearray.fromhex(a["row"])
    data[27] ^= 1
    with pytest.raises(AssertionError):
        t.compare(dict(a, row=data.hex()), b)


def test_finite_pitch(receipt):
    # Independent coordinates, numerical projection on S^3 and direct maximization.
    with mp.workdps(160):
        q = mp.mpf(2) / 5
        s = mp.sqrt(1 - q * q)
        vertices = [mp.matrix([mp.mpf(v.a) for v in u]) for u in t.vertices()]
        for key, index in (("midpoint", 0), ("equal", 1), ("rotated", 1)):
            row = json.loads(t.RAW.read_bytes())[0][0]
            n, *peers = [screen.point(k)[index] for k in [row["owner"], *row["peers"]]]
            if key == "rotated":
                a, b, c = screen.point(screen.isolation.RECEIVER)[1]
                u = mp.matrix([a, b, c])
                w = mp.matrix([[0, -c, b], [c, 0, -a], [-b, a, 0]])
                rot = (4 * mp.eye(3) + 3 * w + u * u.T) / 5
                n, *peers = [rot * r for r in [n, *peers]]
            p = mp.matrix([*(s * n), q])
            x = screen.unit(mp.matrix([-n[1], n[0], 0, 0]))
            y = mp.matrix([-n[2] * x[1], n[2] * x[0], n[0] * x[1] - n[1] * x[0], 0])
            z = mp.matrix([*(q * n), -s])
            dots = []
            for w in peers:
                r = mp.matrix([*(s * w), q])
                direction = screen.unit(r - mp.fdot(p, r) * p)
                arm = mp.matrix([mp.fdot(direction, e) for e in (x, y, z)])
                dots.append([mp.fdot(arm, v) for v in vertices])
            best = max(
                permutations(range(12), 3),
                key=lambda tags: sum(dots[k][tag] for k, tag in enumerate(tags)),
            )
            assert list(best) == receipt["comparisons"][0][key]["ends"][0]["choice"]


def test_return_map(receipt):
    assert len(receipt["loops"]) == 3
    for loop in receipt["loops"]:
        assert loop["return_map"] == list(t.IDENTITY)
        assert loop["turns"] == [15] * 6
        assert t.GROUP[15] != t.IDENTITY
    # A positive twentieth of a round sphere gives a nontrivial turn.
    theta = 4 * pi / 20
    test = np.array([[cos(theta), -sin(theta)], [sin(theta), cos(theta)]])
    assert np.linalg.norm(test @ np.array([1.0, 0.0]) - [1, 0]) > 0.6


def test_pulse(receipt):
    panels = receipt["pulse"]["stations"]
    assert receipt["pulse"]["bins"] == [2, 3, 6, 7, 9, 10, 11]
    for row in panels.values():
        assert row["midpoint"]["max_error"] < 1e-13
        assert row["midpoint"] == row["rotated"]
    assert panels["Near"]["equal"] == panels["Near"]["midpoint"]
    far = panels["Far"]
    assert far["equal"]["worst_bin"] == 10
    assert far["midpoint"]["prediction"][5] < 0 < far["equal"]["prediction"][5]
    assert far["equal"]["max_error"] > 9.2e-6
