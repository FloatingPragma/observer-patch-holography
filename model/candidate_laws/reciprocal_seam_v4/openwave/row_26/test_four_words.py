"""Independent forward replay and arithmetic of all possible three-bin masses."""

from itertools import product
import json
import numpy as np
import pytest

from . import four_words as f
from . import regional_null as reg

n = f.live.n


def simulate(x):
    table = np.zeros(4)
    for i, word in enumerate(product((0, 1), repeat=5)):
        y = x
        for j, (link, odd) in enumerate(zip((1, 3, 0, 2, 4), word, strict=True)):
            if j == 2:
                y = n.B @ y @ n.B.conj().T
            sign = (n.ID + (-1) ** odd * n.swap(link)) / 2
            y = sign @ y @ sign
        k = next(k for k, s in enumerate(f.BINS) if i in s)
        table[k] += y.trace().real
    return table


def test_controls_and_slope():
    result = f.report()
    saved = json.loads(f.OUT.read_text())
    assert saved["bins"] == list(map(list, f.BINS))
    for name, d in f.ep.differences().items():
        for key, t in (("low", f.ep.LOW), ("high", f.ep.HIGH)):
            x = simulate(f.ep.arm(d, t))
            np.testing.assert_allclose(x, saved["pairs"][name][key], atol=1e-12, rtol=0)
        for key in ("exchange", "blank_score", "entropy"):
            assert result["pairs"][name][key] == pytest.approx(
                saved["pairs"][name][key], abs=1e-12, rel=0
            )
    assert abs(result["pairs"]["minus_V0"]["blank_score"]) < 1e-12
    assert result["pairs"]["minus_V0"]["entropy"] > 0.0049
    B = simulate(n.ID / 20)
    np.testing.assert_allclose(B, [0.5, 0.25, 0.125, 0.125], atol=1e-14)
    v, u = reg.directions()
    d = f.live.c.launch_directions()
    for change in (d["F"], d["R"], v, u):
        p = simulate(change)
        assert -p @ np.log(B) == pytest.approx(
            result["slope_per_Q"] * np.vdot(n.Q, change).real, abs=1e-12
        )
    wrong = f.group(f.live.panel("A"))
    assert np.vdot(wrong[1] + 2 * wrong[2:].sum(axis=0), v) == 145 / 8
    # Combining the two equal-mass bins changes the reference entropy slope.
    assert simulate(u)[2:].sum() != 0


def test_three_distinct_sizes():
    # If the two log ratios are rationally dependent their prime exponent
    # differences are proportional. Test the 320 total directly.
    def exps(x):
        primes = {}
        for p in range(2, x + 1):
            while x % p == 0:
                primes[p] = primes.get(p, 0) + 1
                x //= p
        return primes

    vectors = {i: exps(i) for i in range(1, 321)}
    for a in range(1, 107):
        for b in range(a + 1, (321 - a) // 2):
            c = 320 - a - b
            if b >= c:
                continue
            x, y, z = map(vectors.get, (a, b, c))
            cols = [
                (x.get(k, 0) - z.get(k, 0), y.get(k, 0) - z.get(k, 0))
                for k in x.keys() | y.keys() | z.keys()
            ]
            assert any(i * b1 != j * a1 for i, j in cols for a1, b1 in cols)
