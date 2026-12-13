"""Exact signs, raw clock addresses, prefix constructions and error margins."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import positive_action as a


def test_raw_and_controls():
    assert a.read() == json.loads(Path(a.__file__).with_suffix(".json").read_text())
    data = json.loads(Path(a.cal.__file__).with_suffix(".json").read_text())
    for name in ("N", "P"):
        for p in (0, 1):
            raw = np.array(data[name]["response"])
            r = a.aligned(raw, p)
            # One physical address per upper triangle entry, without clock().
            for u in range(4):
                for v in range(u, 4):
                    i, j = 2 * u + p, 2 * v + p
                    s = [2, 1, 0, 3, 2, 1, 0, 1][j]
                    delta = [0, 1, 2, 3, 4, 5, 6, 5]
                    for k in range(1, 6):
                        n = 4 * k - 3 + delta[i] - delta[j]
                        while n < 1:
                            n += 4
                        if k <= v - u:
                            assert r[k - 1, u, v] == 0
                        else:
                            assert raw[s, n - 1, i, j] == r[k - 1, u, v]
            g, h = a.blocks(r)
            # The two lag-five scalar scores are squares in the Gram basis.
            for b, t, w in (
                ([0, 1, 2, 0], [2, -2, 1], a.P_WEIGHTS),
                ([1, 2, 3, 1] if p == 0 else [1, 3, 2, 1], [2, -3, 2], a.N_WEIGHTS),
            ):
                x = np.kron(t, b)
                assert x @ g @ x == w @ (b @ r @ b)
            # Check exact positivity with .005 of slack on all good prefixes.
            k = 4 if (name, p) == ("P", 0) else 8
            assert all(
                a.positive(
                    2 * g[:k, :k] + sign * h[:k, :k] - 5_000_000 * np.eye(k, dtype=int)
                )
                for sign in [-1, 1]
            )
            if (name, p) == ("P", 0):
                # Minimal support for the three-lag Gram test in this basis.
                for q in combinations(range(8), 4):
                    assert a.positive(g[np.ix_(q, q)])
            if (name, p) == ("P", 1):
                assert a.positive(g - 5_000_000 * np.eye(12, dtype=int))
            # Check a stable positive realization of the allowed prefix.
            b = np.linalg.cholesky(g[:k, :k] / a.UNIT).T
            inv = np.linalg.inv(b)
            model = inv.T @ (h[:k, :k] / a.UNIT) @ inv
            assert np.max(abs(np.linalg.eigvalsh(model))) < 2
            x = b[:, :4]
            y = np.zeros_like(x)
            for target in r[: k // 2]:
                np.testing.assert_allclose(
                    b[:, :4].T @ x, target / a.UNIT, atol=1e-12, rtol=0
                )
                x, y = model @ x - y, x


def test_noise():
    records = a.read()
    p, control = records["P"]
    assert p["short"] == -613719421 and control["short"] > 0
    assert p["pair_score"] == -4067664981 and control["pair_score"] > 0
    assert all(
        z["broad_score"] == -22637943774 and z["short"] > 0 for z in records["N"]
    )
    assert all(z["broad_score"] > 0 for z in records["P"])
    for value, weight, threshold in (
        (p["short"], 261, 607_000_000),
        (p["pair_score"], 315, 4_059_000_000),
        (records["N"][0]["broad_score"], 3822, 22_542_000_000),
    ):
        assert value + 25_000 * weight < -threshold


def test_sampled_negative_weight():
    # Exact integer margins. The polynomial bounds are 3^4 and (2*7)^2.
    panels = a.read()
    cases = [(panels["P"][0], "pair", a.P_WEIGHTS, 9, 81, 501, 116, 207)]
    cases.extend((r, "broad", a.N_WEIGHTS, 49, 196, 1150, 28, 476) for r in panels["N"])
    for row, key, weights, size, cap, m, fraction, strength in cases:
        y = row[key]
        err = size * 25_000
        worst = -int(weights @ y) - int(abs(weights).sum()) * err
        upper = y[0] + err
        assert y[0] > err
        assert worst * 10_000 > m * a.UNIT * cap
        assert worst * 10_000 > fraction * (upper * cap + 2 * worst)
        # sin(omega)<0 implies |sin(omega)|/omega <= 1/(pi+1).
        assert 414 * m > strength * 1000
