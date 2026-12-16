"""Independent local channels, finite count laws and both unfavorable controls."""

from itertools import product
import json
from math import cos, exp, pi

import numpy as np
from scipy.stats import binom, hypergeom

from . import delft_transfer as t


def test_replay_and_flags():
    def check(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for k in a:
                check(a[k], b[k])
        elif isinstance(a, str):
            assert a == b
        else:
            np.testing.assert_allclose(a, b, rtol=1e-10, atol=0)

    result = t.report()
    check(result, json.loads(t.OUT.read_bytes()))
    assert t.N.tolist() == [53, 79, 62, 51] and result["observed_wins"] == 196
    assert abs(result["observed_chsh"] - 2.42249987) < 1e-8
    assert 0.85692 < result["conditional_label_tail"] < 0.85693
    np.testing.assert_allclose(
        result["marked_equality_tail"], hypergeom.sf(45, 113, 56, 62), rtol=1e-11
    )
    assert max(result["marked_equality_control"]) < 4.91e-9
    data = json.loads(t.WINGS.read_bytes())
    for name in ("conditional", "marked"):
        np.testing.assert_allclose(
            data[name + "_data"]["occupancies"], [0.25, 0.5, 0.25, 0]
        )
    assert 110.49 < result["conditional"]["omit_right_exchange"]["wins"] < 110.50
    assert 198.28 < result["conditional"]["symmetric"]["wins"] < 198.29
    assert 166.39 < result["marked"]["symmetric"]["wins"] < 166.40


def test_asymmetric_transfer_and_independent_tails():
    def channel(s, a):
        # Each column is an actual binary readout law given the intended sign.
        yes = (1 + a + s * np.array([1, -1])) / 2
        return np.array([yes, 1 - yes])

    data = json.loads(t.WINGS.read_bytes())
    results = json.loads(t.OUT.read_bytes())
    for name in ("conditional", "marked"):
        c = np.array(
            [
                -cos(pi * (a - b))
                if name == "conditional"
                else -cos(pi * a) * cos(pi * b)
                for a, b in product(*t.ANGLES)
            ]
        )
        np.testing.assert_allclose(t.correlations(data[name]), c, atol=1e-15)
        block = results[name]["twice_width"]
        for left, right in product(
            ((0.934, 0.066), (0.950, -0.05), (0.943, 0.04)),
            ((0.914, -0.086), (0.938, 0.062), (0.92, 0.03)),
        ):
            p = np.array(
                [
                    channel(*left)
                    @ np.array([[1 + v, 1 - v], [1 - v, 1 + v]])
                    @ channel(*right).T
                    / 4
                    for v in c
                ]
            ).reshape(4, 4)
            np.testing.assert_allclose(p, t.table(c, left, right), atol=1e-15)
            lo, hi = block["deviance"]
            assert lo - 1e-10 <= t.deviance(p) <= hi + 1e-10
        # All effective rate extrema here occur at lowest or highest gains.
        u = np.array(
            [
                (
                    (1 + s * v * 0.950 * 0.938 + 0.05 * 0.062) / 2
                    if abs(v) > 0.01
                    else (1 + 0.066 * 0.086) / 2
                )
                for s, v in zip(t.GAME, c, strict=True)
            ]
        )
        pmf = np.array([1.0])
        for n, w in zip(t.N, u, strict=True):
            pmf = np.convolve(pmf, binom.pmf(np.arange(n + 1), n, w))
        np.testing.assert_allclose(
            pmf[196:].sum(), block["upper_tail_bound"], rtol=2e-12
        )
    gap = (
        results["marked"]["twice_width"]["deviance"][0]
        - results["conditional"]["twice_width"]["deviance"][1]
    )
    assert exp(gap / 2) > 1600
