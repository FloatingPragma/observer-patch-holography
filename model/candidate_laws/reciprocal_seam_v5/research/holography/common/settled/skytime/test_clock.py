"""Explicit record decoder, finite counter kernel and physical pulse checks."""

import json
from itertools import product
from math import comb, sqrt

import numpy as np

from . import clock as c


def test_tape():
    for word in product(range(2), repeat=12):
        z, t = np.reshape(word, (2, 3, 2))
        a = b = k = 0
        for (i, j), (l, r) in zip(z, t, strict=True):
            a += l
            b += r
            if i != j or a == b:
                a = b = 0
                k += 1
        assert c.ticks(z, t)[0] == k
    for n in range(1, 8):
        survival = 0
        for letters in product((-1, 1), repeat=2 * n):
            survival += all(np.cumsum(letters)[1::2])
        assert survival == comb(2 * n, n)


def test_counter():
    for m in (1, 2, 3, 4, 8, 16, 32):
        for d in (0, 1e-9, 0.02, 0.32, 0.5):
            P = np.zeros((2 * m - 1, 2 * m - 1))
            for j in range(len(P)):
                for k, w in ((j - 1, 0.25), (j, 0.5), (j + 1, 0.25)):
                    if k != m - 1 and 0 <= k < len(P):
                        P[j, k] += w * (1 - d)
            tau = np.linalg.solve(np.eye(len(P)) - P, np.ones(len(P)))[m - 1]
            assert abs(1 / tau - c.finite(d, m)) < 1e-13
            assert -1e-13 <= 1 / tau - sqrt(d) <= 1 / m + 1e-13


def test_same_stock():
    # Each detected owner, including either helper on X, can send the very
    # same retained signal to A or C for the transverse comparison.
    s = c.s
    for axis in s.AXES:
        word, yes, no = s.analysis(2, axis)
        for j, sign in enumerate((1, -1)):
            after = s.product(word) @ s.prepare(axis, sign)
            hits = (yes, no)[j]
            assert abs(sum(abs(after[h]) ** 2 for h in hits) - 1) < 1e-13
            for h in hits:
                code = tuple(k for k in range(h - 1, 1 + j, -1) for _ in range(2))
                routed = s.product(code) @ s.ROOT[:, h]
                assert abs(abs(routed[2 + j]) - 1) < 1e-13
                t = s.product((2,)) @ routed
                assert max(abs(abs(t[2:4]) ** 2 - 0.5)) < 1e-13


def test_counts_and_native():
    v = c.run()
    assert json.loads(json.dumps(v)) == json.loads(
        (c.HERE / "results.json").read_text()
    )
    for pair in v["trials"].values():
        ratio = pair["observed"]["per_primary"] / pair["reference"]["per_primary"]
        assert abs(ratio - pair["from_sky"]) < 0.003
        assert (
            abs(
                pair["observed"]["disagreements"] / pair["reference"]["disagreements"]
                - 0.64
            )
            < 0.005
        )
    assert v["native"]["0.6"][:4] == [0.8, 0.5, 0.2, 0.5]
    assert v["native"]["0.8"][:4] == [0.9, 0.5, 0.1, 0.5]
    assert all(abs(a["relative"] - 0.8) < 0.003 for a in v["other_axes"].values())
