"""Check the finite inequalities with exact neutral histories and the electric turn."""

from fractions import Fraction
import json
from math import hypot, pi, sin

import numpy as np

from . import history_cone as c
from . import test_return_axes as exact


def test_early_comparisons_and_reversal():
    # Include all returns, including repeated returns with no intermediate sign.
    paths = {(): ()}
    for n, count in enumerate([1, 8, 82, 0], 1):
        paths = {
            (*h, dest): ops + turns
            for h, ops in paths.items()
            for dest, turns in exact.sweep(h[-1] if h else c.HOME)
            if n < 4 or (*h, dest) == c.WORDS["aab"]
        }
        axes = [exact.axis(ops) for h, ops in paths.items() if h[-1] == c.HOME]
        products = [z - 9 * x - 3 * y for x, y, z in axes]
        if n < 4:
            assert len(products) == count and min(products) == 1
        else:
            assert products == [-5]
            assert (1 + products[0]) / 16 == -Fraction(1, 4)
    for rho in c.ARMS:
        np.testing.assert_allclose(np.trace(rho), 1)
        assert np.linalg.eigvalsh(rho).min() > 0


def test_native_replay_and_weighting():
    old = json.loads(c.OUT.read_bytes())
    new = json.loads(json.dumps(c.report()))
    for key in ("manifest_sha256", "group", "homes", "histories"):
        assert old[key] == new[key]
    for field in ("0", "-1"):
        a = old["panels"][field]
        b = new["panels"][field]
        for n, count in enumerate([1, 8, 82], 1):
            raw = b["by_sweep"][str(n)]
            np.testing.assert_allclose(a["by_sweep"][str(n)], raw, atol=1e-13, rtol=0)
            assert raw[0] == count and raw[1] > 1.52e-5
        w = hypot(pi / 4, (9 + 6 * int(field)) / 216)
        x = (pi / 4 * sin(w) / w) ** 2
        pa, pb = (1 - x) ** 3, x**6
        for h, p in [("a", pa), ("b", pb), ("aab", pa**2 * pb)]:
            event = b["events"][h]
            for label, value in event.items():
                np.testing.assert_allclose(
                    a["events"][h][label], value, atol=1e-13, rtol=0
                )
            np.testing.assert_allclose(event["probability"], p, atol=1e-13, rtol=0)
        event = b["events"]["aab"]
        assert np.diff(event["odd_per_launch"]).item() < -6.1e-5
        np.testing.assert_allclose(
            event["odd_per_launch"], pa**2 * pb * np.array([13, 5]) / 32
        )
    for word, data in new["hidden_equal_prior"].items():
        np.testing.assert_allclose(
            old["hidden_equal_prior"][word], data, atol=1e-13, rtol=0
        )
        change = data[1] - data[0]
        assert change > 8e-5 if word == "a" else change < -8.7e-6
