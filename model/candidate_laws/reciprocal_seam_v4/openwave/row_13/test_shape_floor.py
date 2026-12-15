"""Verify each relative-shape row by exchanging physical neighbours."""

from fractions import Fraction as F
import json

import numpy as np

from . import shape_floor as f


def test_integer_rows():
    v, positions, _ = f.exact_data()
    words = []
    for i, p in enumerate(positions):
        w = [0] * 27
        for j, place in enumerate(p):
            w[place + 1] = -3 if j == i % 4 else 1
        words.append(tuple(w))
    lookup = dict(zip(words, map(int, v), strict=True))
    assert len(lookup) == 8096
    power = field = exchange = adjacent = 0
    for word, val in lookup.items():
        cuts = sum(sum(word[:i]) ** 2 for i in range(1, len(word)))
        kinetic = motion = adj = 0
        for i, (a, b) in enumerate(zip(word[:-1], word[1:], strict=True)):
            if a == b:
                if a == 1:
                    kinetic += 2 * val
                    adj += 2 * val
                continue
            shifted = list(word)
            shifted[i], shifted[i + 1] = b, a
            while shifted[0] == 0:
                shifted.pop(0)
            while shifted[-1] == 0:
                shifted.pop()
            if len(shifted) > 25:
                motion += val
            else:
                other = lookup[tuple([0] + shifted + [0] * (26 - len(shifted)))]
                kinetic += val - other
        assert (cuts * 10**6 - 188294 * 108) * val + 108 * 112199 * kinetic >= 0
        power += val**2
        field += val**2 * cuts
        exchange += val * (kinetic + motion)
        adjacent += val * adj
    data = f.report()
    assert data == json.loads(f.OUT.read_bytes())
    assert data["certificate"] == dict(
        span=24,
        size=8096,
        norm=power,
        field=field,
        exchange=exchange,
        adjacent=adjacent,
    )


def test_guards_and_modes():
    rate = F(112200, 10**6)
    assert F(376588, 10**6) * F(9999, 10000) - 8 * rate / 100 > F(3675, 10000)
    cost = F(376592, 10**6) + 10 * rate * (F(4, 70**2) + F(4, 58**2) + F(1, 44**2))
    assert cost < F(379430, 10**6)
    assert cost - 2 * F(16100, 10**6) < F(347230, 10**6)
    for size in (69, 57, 43):
        a = np.pi * np.arange(1, size + 1) / (size + 1)
        vec = np.column_stack([np.sin(a), np.sin(2 * a)]) * np.sqrt(2 / (size + 1))
        np.testing.assert_allclose(vec.T @ vec, np.eye(2), atol=1e-14, rtol=0)
        grad = np.diff(np.pad(vec, ((1, 1), (0, 0))), axis=0)
        np.testing.assert_allclose(
            grad.T @ grad, np.diag(2 - 2 * np.cos(a[:2])), atol=1e-14, rtol=0
        )
        if size == 69:
            t = np.sqrt(2) / sum(vec[:, 0])
            assert np.isclose(
                sum(vec @ [t, np.sqrt(1 - t * t)]) ** 2, 2, atol=1e-12, rtol=0
            )
