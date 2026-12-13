"""Check the sharp decoder against independent one-pair exponentials."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ...runner import check
from . import refraction as r

SAVED = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(r.read(), SAVED)


def test_clocks_and_missing_turn():
    for k, row in enumerate(SAVED["registered"] + [SAVED["changed_angle"]]):
        f = row["winding"] * 2 / 27
        g = np.pi / (6 if k == 5 else 4)
        np.testing.assert_allclose(
            [
                row["inferred"]["mass"],
                row["local"]["price"],
                row["local"]["exchange"],
                row["turns"],
            ],
            [2 / np.tan(g), f, g, int(k == 4)],
            rtol=0,
            atol=1e-11,
        )
        assert abs(row["inferred"]["step"] - np.angle(np.exp(5j * f))) < 1e-11
    assert SAVED["ends"] == [[4174, 4175, 4173], [175, 174, 162]]
    assert SAVED["cut"] == [4927, 4925]


def test_shuffled_contacts():
    # Change the interior, the two endpoint orders and the unit of time.
    for reverse in [False, True]:
        n = 18
        g = 0.684
        f = 0.053
        u = np.eye(n, dtype=complex)
        generator = g * np.array([[1, -1], [-1, 1]])
        layers = [list(range(i, n - 1, 3)) for i in range(3)]
        for layer in layers[::-1] if reverse else layers:
            h = np.diag(np.repeat([0.0, f], n // 2))
            for j in layer:
                h[j : j + 2, j : j + 2] += generator
            u = expm(-1j * h) @ u
        roots, modes = np.linalg.eig(u)
        used = 0
        for theta, v in zip(-np.angle(roots), modes.T, strict=True):
            if 3 * f < theta < 2 * g:
                p = abs(v) ** 2
                fit = r.decode(p[:3].tolist(), p[-1:-4:-1].tolist())
                expected = [2 / np.tan(g), 3 * f, np.sin(g - theta / 2) / np.sin(g)]
                actual = [float(fit[k].mid) for k in ("mass", "step", "left_cos")]
                np.testing.assert_allclose(actual, expected, atol=1e-10, rtol=0)
                used += 1
        assert used >= 5


def test_precision_and_holdout():
    p, q = SAVED["registered"][:2]
    bounds = r.decode(p["left"], p["right"], r.ERROR)
    assert 1.9948 < bounds["mass"] < 2.0052
    assert 0.3667 < bounds["step"] < 0.3741
    pred = r.predict(bounds, q["left"], r.ERROR)
    assert 0.292 < pred < 0.339
    assert q["right"][1] / q["right"][0] in pred
    # No price jump would preserve the endpoint ratio.
    assert q["left"][1] / q["left"][0] > 0.41
    assert abs(SAVED["held_ratio"] - SAVED["predicted"]) < 1e-11
    local = r.calibrate(p["visit"], r.ERROR)
    assert 0.07407 < local["price"] < 0.07408
    assert 5 * local["price"] in bounds["step"]


def test_singular_data():
    right = SAVED["registered"][0]["right"]
    for p in [[0.0, 0.0, 0.0], [0.1, 0.1, 0.1], [0.1, 0.09, 0.01], [0.1, 0.09, 0.15]]:
        with pytest.raises(ValueError):
            r.decode(p, right)
    with pytest.raises(ValueError):
        r.calibrate([0.0, 0.5, 0.5])
