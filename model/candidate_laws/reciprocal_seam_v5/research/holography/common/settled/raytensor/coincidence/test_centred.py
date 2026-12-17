"""The central comparison reads a curvature, not a second copy of the action."""

from math import sqrt

import numpy as np

from . import centred as c
from . import forecast as f
from . import frames
from . import reader as m


def test_same_source_and_two_admissions():
    raw = f.load("centred.json")
    assert raw == c.run()
    tests = c.read(raw)
    words = m.panel.settings()
    for i, word in enumerate(words):
        t, *w = map(float, word.normal)
        w = np.array(w)
        b = f.U + w * (1 + f.U @ w / (1 + t))
        origin = m.source(word, "sharp", m.APERTURES[0], c.GAIN)
        assert origin > 0.5
        for j, y in enumerate(m.APERTURES):
            p = m.source(word, "sharp", y, c.GAIN, central=True)
            previous = m.source(word, "sharp", y, c.GAIN)
            assert abs(p - 0.5 - (previous - origin)) < 2e-14
            assert abs(p - 0.5 + c.GAIN**2 / 36 * (b @ y) ** 2 / 28) < 1e-14
            for trial in raw["sharp"][i][j]:
                counts = trial["angle"]
                for k in ("central_losses", "gate_losses"):
                    assert abs(counts[k] / counts["offers"] - 25 / 7) < 2e-7
        for row in tests.values():
            a, r = row["all"][i]
            assert abs(a - float(frames.scale(word))) < r
    expected = (41 / 35) ** 2
    for row in tests.values():
        for k in ("ten", "held"):
            a, r = row[k]
            assert abs(a - expected) < r
        for k in ("oblique_prediction", "oblique"):
            a, r = row[k]
            assert abs(a - (49 / 80) ** 2) < r
        for k in ("blind", "central"):
            a, r = row[k]
            assert abs(a) < r
    # The reference moves the aperture at the pole, without changing EQUAL.
    earlier = f.load("marks.json")["centre"]["sharp"][-1]
    newest = raw["sharp"][-1][0]
    for method in ("angle", "clock"):
        old = f.finite(earlier, np.zeros(3), c.GAIN, method)
        new = f.finite(newest, np.zeros(3), c.GAIN, method)
        assert old[0] > new[2] and new[0] < 0 < new[2]


def test_ratio_inverse_and_central_hessian():
    for y in m.APERTURES:
        E = c.GAIN**2 / 36
        s = sqrt(1 - y @ y)
        for r in (0.3, 0.43):
            for x in (0, 1, 2):
                u = E * x / 28
                value = sqrt(2) * r * s * u / (1 + 4 * u * u)
                w = value / (sqrt(2) * s * r)
                assert abs(2 * w / (1 + sqrt(1 - 16 * w * w)) - u) < 1e-17
    for word in m.panel.settings():
        t, *w = map(float, word.normal)
        w = np.array(w)
        b = f.U + w * (1 + f.U @ w / (1 + t))
        for E in [1 / 36, -1 / 36]:
            z = 4 / (3 * np.pi)
            h = -z * E * np.outer(b, b) / 14
            assert abs(np.trace(h) ** 2 - np.trace(h @ h)) < 1e-18
            assert (
                abs(-2 * np.trace(h) - 32 / np.pi * E * float(frames.scale(word)) / 168)
                < 1e-17
            )
