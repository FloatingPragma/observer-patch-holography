"""Check local charge contrast, the two-edge law and a missing-coherence control."""

import json
from math import acos, cos, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ...runner import check
from . import two_edges as t

RECEIPT = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())


def test_replay_and_holdout():
    check(t.read(), RECEIPT)
    for panel in RECEIPT["panels"].values():
        first, second, held = panel["positive"]
        fit = t.infer(first, second)
        low, high = fit["predicted_middle"]
        assert low < held[1] - held[0] < high
        assert high - low < 5e-7
        assert max(low, t.current(held)[0]) < min(high, t.current(held)[1])
        sharp = panel["sharp_curvature"]
        assert fit["near"][0] < sharp[0] < sharp[1] < fit["near"][1]
        assert fit["near"][1] < panel["sine_over_p"][0] < panel["phase_over_p"][0]
        # A mark on the incoming side spoils the relation even after refitting.
        a, b, c = ([v[0], v[2], v[2]] for v in (first, second, held))
        assert t.infer(a, b)["predicted_middle"][0] > t.current(c)[1] + 0.013
        with pytest.raises(ValueError, match="positive current"):
            t.infer(panel["negative"][0], second)


def test_independent_native_contact():
    for name, panel in RECEIPT["panels"].items():
        f = int(name)
        # Rightward edge 11 has reference -3-f. Other links have a common cost.
        local = np.diag([(-3 - f) ** 2, f**2]) / 108
        gate = expm(-1j * (local + (pi / 4) * np.array([[1, -1], [-1, 1]])))
        p = abs(gate[1, 0]) ** 2
        d = (6 * f + 9) / 108
        beta = 2 * d + np.angle(gate[1, 1] / gate[0, 0])
        a = (1 - p) * cos(beta)
        for sign, tag in ((1, "positive"), (-1, "negative")):
            for k, row in zip(t.ANGLES, panel[tag], strict=True):
                v = t.prepare(f, k, sign)
                before = abs(v[1]) ** 2
                after = abs((gate @ v)[1]) ** 2
                marked = (abs(gate[1]) ** 2) @ (abs(v) ** 2)
                np.testing.assert_allclose(
                    row, [before, after, marked], atol=1e-13, rtol=0
                )
                omega = acos(a + p * cos(k))
                assert abs(after - before - sign * p * sin(k) / sin(omega)) < 1e-13
                if k == pi / 2:
                    assert p / sqrt(1 - a) > abs(after - before) + 0.12
        for label, z in (("near", a + p), ("far", a - p)):
            lo, hi = panel["currents"][label]
            assert lo < sqrt(1 - z * z) / p < hi


def test_uniform_and_staggered_dispersion():
    for d in (1 / 36, 1 / 12):
        g = pi / 4
        w = hypot(g, d / 2)
        p = (g * sin(w) / w) ** 2
        for beta in (0, 0.1, 0.28):
            a = (1 - p) * cos(beta)
            near = sin(acos(a + p)) / p
            far = sin(acos(a - p)) / p
            if not beta:
                assert near == 0 and abs(far - 2 * sqrt((1 - p) / p)) < 1e-14
            ceiling = 1 / sqrt(1 + (near + far) ** 2 / 4)
            for k in np.linspace(0.05, pi - 0.05, 51):
                omega = acos(a + p * cos(k))
                v = p * sin(k) / sin(omega)
                assert v <= ceiling + 1e-13
                y = (near * cos(k / 2)) ** 2 + (far * sin(k / 2)) ** 2
                assert abs(sin(k) ** 2 * (1 / v**2 - 1) - y) < 1e-13
                assert (
                    abs(sin(omega / 2) ** 2 - ((1 - a - p) / 2 + p * sin(k / 2) ** 2))
                    < 1e-14
                )
