"""Independent branch propagation and withheld total, also away from steady inputs."""

from itertools import product
import json
from math import log

import numpy as np

from . import live_overlap as x
from . import regional_null as reg

n = x.n


def simulate(rho, rev=False):
    left, mid, right = (4, 3, 2) if rev else (0, 1, 2)
    powers = n.T[3] @ n.T[1]

    def stop(edge, odd, a):
        z = (n.ID + (-1) ** odd * n.swap(edge)) / 2
        return z @ a @ z

    words = []
    for a, b, c in product((0, 1), repeat=3):
        after = stop(mid, a, rho)
        after = powers @ after @ powers.conj().T
        words.append(np.trace(stop(left, b, stop(right, c, after))).real)
    return np.array(words)


def test_same_copy_protocol():
    x.certify()
    saved = json.loads(x.OUT.read_text())
    assert saved["manifest"] == json.loads(x.bit.INPUTS.read_text())["manifest"]
    assert saved["blank_out_of_40"] == x.BLANK
    np.testing.assert_array_equal(simulate(n.ID) * 2, x.BLANK)
    for name, d in x.pair.differences().items():
        row = saved["results"][name]
        for j, t in enumerate((x.pair.LOW, x.pair.HIGH)):
            table = simulate(x.pair.arm(d, t))
            np.testing.assert_allclose(
                table, row["probabilities"][j], rtol=0, atol=1e-12
            )
        for rev in (False, True):
            arms = [x.pair.arm(d, t) for t in (x.pair.LOW, x.pair.HIGH)]
            y = x.read(simulate(arms[1], rev) - simulate(arms[0], rev))
            q = np.vdot(n.Q, arms[1] - arms[0]).real
            for key in ("Q2", "Q3", "pooled"):
                assert abs(y[key] - q) < 1e-12
                assert abs(row["estimates"][key] - q) < 1e-12


def test_marginal_entropies_and_full_control():
    u, v = reg.directions()
    ab = x.word_weights()
    assert np.all(ab > 0)
    for d in [*x.bit.launch_directions().values(), u, v]:
        rates = simulate(d)
        blank = np.array(x.BLANK) / 40
        partial = [
            -np.log(np.array([19, 9, 9, 3]) / 40)
            @ rates.reshape(2, 2, 2).sum(axis=k).reshape(4)
            for k in (2, 1)
        ]
        assert abs(ab @ partial - np.vdot(n.Q, d)) < 1e-10
        if d is u:
            assert abs(-np.log(blank) @ rates - 1.99935977739) < 1e-9
            assert max(abs(np.array(partial))) == 0
        if d is v:
            assert not rates.any()
    # The marginal logical slopes are responses of a physical probability
    # list reconstructed from the two signs. Compare by finite differences.
    for name in ("F", "R"):
        d = x.bit.launch_directions()[name]

        def entropy(scale, axis):
            p = simulate(n.ID / 20 + scale * d).reshape(2, 2, 2).sum(axis=axis)
            q = np.array([p[1].sum(), 4 * p[0, 1] / 3])
            w = np.append(q, 1 - sum(q))
            return -w @ np.log(w)

        h = 1e-7
        a, b = ((entropy(h, k) - entropy(-h, k)) / (2 * h) for k in (2, 1))
        assert abs((34 * a + 55 * b) / (15 * log(4 / 3)) - 2) < 1e-7


def test_failure_without_matching():
    # Two different moving words yield exactly the same eight probabilities.
    a, b = [
        np.diag([int(v == w) for v in n.WORDS])
        for w in [(0, 0, 4, 0, 4, 4), (0, 4, 0, 4, 0, 4)]
    ]
    np.testing.assert_array_equal(simulate(a), simulate(b))
    assert np.vdot(n.Q, b - a) == 2
