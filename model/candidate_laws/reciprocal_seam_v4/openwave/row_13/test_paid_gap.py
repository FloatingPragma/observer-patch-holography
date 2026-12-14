"""Check the controlled exchange, including failures and a which-route control."""

import json
from math import pi, sqrt

import numpy as np

from . import paid_gap as m


def test_conserving_interferometer():
    # Coordinate 0 is the cheap line, not the split. The operator on the two
    # copies conserves their summed response for ANY common Hermitian reader.
    eye = np.eye(4)
    swap = eye[[0, 2, 1, 3]]
    h = np.array([[1.0, 1.0 + 2j], [1.0 - 2j, 3.0]])
    full = np.kron(h, np.eye(2)) + np.kron(np.eye(2), h)
    for p in [0.0003, 0.05, 0.75]:
        r = 1 - p
        x = np.array([1.0, 0.0])
        y = np.array([sqrt(r), -sqrt(p)])
        split = np.array([sqrt(p), sqrt(r)])
        k = (eye - r * swap) / (1 + r)
        other = sqrt(r) * (eye + swap) / (1 + r)
        v = np.block([[k, -other], [other, k]])
        np.testing.assert_allclose(v.T @ v, np.eye(8), atol=1e-14)
        np.testing.assert_allclose(
            v.T @ np.kron(np.eye(2), full) @ v, np.kron(np.eye(2), full), atol=1e-14
        )
        a, b = [(u @ np.kron(x, y)).reshape(2, 2) for u in (k, other)]
        np.testing.assert_allclose(a[:, 0], sqrt(p * r) / (1 + r) * split, atol=1e-14)
        np.testing.assert_allclose(
            a @ a.T + b @ b.T,
            (np.outer(x, x) + r * np.outer(y, y)) / (1 + r),
            atol=1e-14,
        )
        classical = (r * np.outer(x, x) + r**2 * np.outer(y, y)) / (1 + r) ** 2
        assert abs(split @ classical @ split - p * r / (1 + r) ** 2) < 1e-14
        assert (
            abs(split @ classical @ split / np.trace(classical) - p / (1 + r)) < 1e-14
        )


def price(visit):
    return np.array(visit[0]) + pi / 2 * np.sum(visit[1:], axis=0)


def test_receipt():
    data = json.loads(m.OUT.read_bytes())
    assert data["layers"] == list(map(list, m.s.LAYERS))
    for key in ("N", "P"):
        for t in data[key]:
            p, zero, one = t["gap"][0]
            assert abs(zero) < 1e-14 and abs(one - 1) < 1e-12
            assert abs(t["success"] - p * (1 - p) / (2 - p) ** 2) < 1e-14
            p_lower, gain, active, end = (
                (0.00149, 0.00018, 0.00037, 0.403)
                if key == "N"
                else (0.00368, 0.00025, 0.00137, 0.412)
            )
            assert p - 1e-5 > p_lower
            assert p_lower / (2 - p_lower) * (0.246 if key == "N" else 0.142) > gain
            assert (1 - p) / (2 - p) * (
                price(t["visits"][0])[0] - price(t["visits"][0])[1]
            ) > active
            assert t["gap"][4][2] > end
            assert p / (2 - p) < 0.00186
            assert t["success"] > (0.000376 if key == "N" else 0.000922)
            assert 1e-10 / (p_lower * (1 - p)) < 1e-7
            assert sum(price(v)[2] for v in t["visits"][:4]) > 3.5


def test_source_and_precision():
    data = json.loads(m.OUT.read_bytes())

    from hashlib import sha256
    from pathlib import Path

    assert (
        sha256(Path(m.a.__file__).with_suffix(".json").read_bytes()).hexdigest()
        == data["cuts_sha256"]
    )
    assert all(data[k] == v for k, v in m.s.wiring().items())
    assert data["companion"] == 1557806145
    assert 8 * (3e-6 + 6.1e-6) + (1 + 3 * pi / 2) * 1e-5 < 0.00014
