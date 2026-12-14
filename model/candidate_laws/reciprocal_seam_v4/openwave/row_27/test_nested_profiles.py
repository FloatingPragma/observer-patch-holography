"""Check the radial inference, including a strictly attractive alternative."""

import json
from math import sqrt
from scipy.integrate import quad
import numpy as np
from . import nested_rays as s
from ..row_26.history_check import compare


def test_held_receipt():
    data = s.read()
    compare(data, json.loads(s.OUT.read_bytes()))
    equal = data["synthetic"]["equal"]
    other = data["synthetic"]["hidden"]
    for j in (0, 2, 4):
        assert equal["records"][j] == other["records"][j]
    assert (
        equal["shells"][:2]
        == other["shells"][:2]
        == [{"spatial": 4.0, "release": 4.0}] * 2
    )
    assert abs(equal["prediction"]["log_spacing"] - 16 / 15) < 1e-13
    assert abs(equal["prediction"]["bend"] - 32 / 3 * (sqrt(0.91) - sqrt(0.75))) < 1e-13
    assert abs(other["prediction"]["bend"] - equal["prediction"]["bend"]) > 0.024
    assert abs(other["shells"][2]["release"] - 4.4) < 1e-14
    assert abs(other["shells"][3]["release"] - 26 / 7) < 1e-14


def test_hidden_clock():
    # A regular monotone inner continuation with A(1)=C(1)=3/2.
    u = sqrt(7 / 12)

    def mass(x):
        y = min(x / u, 1.0)
        return 2 * y**3 * (5 - 3 * y**2)

    assert abs(quad(lambda x: x * mass(x), 0, 1, points=[u])[0] - 1.5) < 1e-13

    def pull(x):
        return mass(x) + (
            48 * (x - 1) ** 2 * (2 - x) ** 2 * (3 - 2 * x) / x if 1 < x < 2 else 0
        )

    b = s.B
    for x in (1.0, 1.375, 1.5, 1.875, 2.0, 2.5, 3.0):
        points = [r for r in [u, 1, 2] if r < x]
        expected = quad(lambda r: r * pull(r), 0, x, points=points)[0]
        assert abs(s.contrast(x, "hidden")[1] * x**3 + expected) < 1e-12

    def phase(x):
        return quad(lambda r: pull(r) / r**2, s.LEFT, x, points=[2] if x > 2 else [])[0]

    def radial(f):
        return quad(f, s.LEFT, s.RIGHT, points=[2])[0]

    def w(x):
        return 1 / sqrt(x * x - b * b)

    delay = radial(
        lambda x: mass(x) * w(x) + phase(x) * x * (2 * b * b - x * x) * w(x) ** 3
    )
    tilt = radial(lambda x: b * w(x) * (mass(x) + pull(x)) / x**2)
    result = s.held(lambda x: s.contrast(x, "hidden"))
    np.testing.assert_allclose(
        list(result.values()), [phase(s.RIGHT), tilt, delay], atol=2e-12, rtol=0
    )
