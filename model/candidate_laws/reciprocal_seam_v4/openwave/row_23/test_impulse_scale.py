"""Native six-holder check and independent endpoint predictions."""

import json
from math import sqrt
from shutil import which

import numpy as np
import pytest

from ...dynamics import Sector
from . import impulse_scale as s

DATA = json.loads(s.OUT.read_text())


def test_native_and_loss_ports():
    # A short charged path of the same balanced type. The shifted input
    # is legal. Forbidden shifts on exit have their own orthogonal labels.
    edges = ((0, 1), (2, 3), (4, 5), (1, 2), (3, 4))
    model = Sector(edges, {0: 2, 1: 1, 2: 1, 3: 1, 4: 1, 5: 5}, [2] * 5)
    x, y = np.transpose([(w.index(2), w.index(5)) for w in model.words])
    v = np.zeros((6, 6), complex)
    v[0, 5] = 1
    moved = np.roll(v, -2, axis=1)
    left = model.evolve(3, v[x, y])
    right = model.evolve(3, moved[x, y])
    a, b = np.zeros_like(v), np.zeros_like(v)
    a[x, y], b[x, y] = left, right
    for layer in ([0, 2, 4], [1, 3], [0, 2, 4]):
        s.m.layer(v, layer)
        s.m.layer(moved, layer)
    phase = np.exp(-1j * 3 * 20 / 108)
    np.testing.assert_allclose(a, v * phase, atol=1e-13)
    np.testing.assert_allclose(b, moved * phase, atol=1e-13)
    padded = np.pad(a, ((0, 0), (0, 2)))
    other = np.pad(b, ((0, 0), (2, 0)))
    for i, factor in enumerate((1, -1j)):
        bright = np.linalg.norm(padded + factor * other) ** 2 / 4
        assert abs(bright - s.ports(a, b)[i] / s.UNIT) < 1e-10
    assert np.linalg.norm(a[:, :2]) ** 2 + np.linalg.norm(np.diag(a[:, 2:])) ** 2 > 0


def test_forecasts():
    eps = 0.0001
    for index, row in enumerate(DATA["rows"].values()):
        ir = 2 * sqrt(1 - row["initial"][0] / s.UNIT + eps)
        assert ir < 0.147
        for name in ("positive", "balanced", "negative"):
            trial = row[name]
            p = trial["lower"][0] / s.UNIT
            lo, hi = 2 * sqrt(1 - p - eps) - ir, 2 * sqrt(1 - p + eps) + ir
            check = trial["early_late"][0] / s.UNIT
            assert lo < 2 * sqrt(1 - check - eps) < 2 * sqrt(1 - check + eps) < hi
            if name != "negative":
                assert lo > 1.40 if index == 0 else hi < 1.36
        base = row["balanced"]
        prediction = s.predict(row)
        np.testing.assert_allclose(
            prediction, np.array(base["lower"]) / s.UNIT, atol=3e-10, rtol=0
        )
        trial = row["positive"]
        displaced = prediction + (np.array(base["probe"]) - trial["probe"]) / s.UNIT
        assert np.max(abs(displaced - np.array(trial["lower"]) / s.UNIT)) > 0.09
        assert trial["address"] * 199 / s.UNIT > 138
        assert abs(trial["early_late"][0] / s.UNIT - 0.5) > 0.09


@pytest.mark.skipif(
    not which("node"), reason="The independent neutral flights use Node."
)
def test_replay():
    replay = s.read()
    actual = replay.pop("rows")
    assert replay == {k: v for k, v in DATA.items() if k != "rows"}
    for label, row in actual.items():
        for k, values in row.items():
            baseline = DATA["rows"][label][k]
            if k == "initial":
                np.testing.assert_allclose(values, baseline, atol=2, rtol=0)
            else:
                for name, v in values.items():
                    np.testing.assert_allclose(v, baseline[name], atol=2, rtol=0)
