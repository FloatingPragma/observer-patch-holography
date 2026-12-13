"""Independently compare entire clipped-pair distributions after extending the rails."""

import json
from pathlib import Path
import numpy as np
from ...runner import check
from . import shift


def law(layers, k, extra):
    n = 44 + 2 * extra
    x, y = np.indices((n, n)) - extra
    launch = np.where(
        (abs(x - 15) < 4) & (abs(y - 28) < 4),
        np.cos(np.pi * (x - 15) / 8)
        * np.cos(np.pi * (y - 28) / 8)
        / 4
        * np.exp(1j * (x - y + 13) * np.pi / k),
        0,
    )
    # Store both symmetric copies. A row/column update mixes singletons only.
    z = np.stack([launch + launch.T] * 2)
    gate = np.array([[1 - 1j, 1 + 1j], [1 + 1j, 1 - 1j]]) / 2
    for i, m in enumerate(layers):
        ext = [
            j
            for j in range(-extra, 43 + extra)
            if (j < 0 or j >= 43) and j % 2 == i % 2 and all(abs(j - e) > 1 for e in m)
        ]
        for j in m + ext:
            a = j + extra
            ids = [a, a + 1]
            keep = np.delete(np.arange(n), ids)
            block = gate @ z[:, ids, :][:, :, keep]
            z[:, a, keep] = z[:, keep, a] = block[:, 0, :]
            z[:, a + 1, keep] = z[:, keep, a + 1] = block[:, 1, :]
            z[1, a, a + 1] *= -1j
            z[1, a + 1, a] *= -1j
    out = np.zeros((2, 44, 44))
    for i, t in enumerate(z):
        np.add.at(out[i], (x.clip(12, 31), y.clip(12, 31)), abs(np.triu(t, 1)) ** 2)
    return out


def test_delay():
    d = shift.read()
    check(d, json.loads(Path(shift.__file__).with_suffix(".json").read_bytes()))
    layers = (
        json.loads(Path(shift.__file__).with_name("headon.json").read_bytes())["layers"]
        * 12
    )
    for k in (4, 6):
        a, b = law(layers, k, 0), law(layers, k, 9)
        np.testing.assert_allclose(a, b, rtol=0, atol=1e-13)
        gap = np.subtract.outer(np.arange(44), np.arange(44)).T
        for j, name in enumerate(["registered", "free"]):
            assert abs((a[j] * gap).sum() - d["rows"][str(k)]["clipped"][name]) < 1e-12
