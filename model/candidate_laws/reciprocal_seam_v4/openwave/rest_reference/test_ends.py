"""Counterfactual endpoint price tests for the one-marker guide."""

from itertools import pairwise, permutations
from math import factorial

import numpy as np

from . import step as s


def powers(order):
    d = sum(a > b for a, b in pairwise(order))
    return range(d + 1 - len(order), d + 1)


def test_native_intervals_and_endpoints():
    chart = s.wire()
    labels = [
        next(t for t, layer in enumerate(chart["layers"]) if j in layer)
        for j in range(199)
    ]
    assert [chart["holders"][j] for j in (0, -1)] == [4174, 175]
    for endpoint, times, interval in [
        (0, labels[:100], range(-49, 51)),
        (-1, labels[::-1][:100], range(-51, 49)),
    ]:
        assert powers(times) == interval
        for u in (1, 34):
            sweep = s.sweep(chart["layers"], u * 2 / 27, s.G)
            zero = s.sweep(chart["layers"], 0, s.G)
            for sign in (-1, 1):
                a = b = np.eye(s.N)[:, endpoint]
                phase = np.exp(-1j * sign * 10 * u / 27) if endpoint == -1 else 1
                for n in range(1, 1 + max(abs(interval[0]), interval[-1])):
                    if sign * n not in interval:
                        break
                    a = (sweep if sign > 0 else sweep.conj().T) @ a
                    b = phase * (zero if sign > 0 else zero.conj().T) @ b
                    np.testing.assert_allclose(a, b, rtol=0, atol=2e-14)


def example(order, cut, angle, connected=True):
    # A product of independent turns with idle phases and a deliberately
    # asymmetric order. The load is split around each visit for this control.
    n = len(order) + 1
    d = np.diag(np.exp(-0.5j * angle * (np.arange(n) > cut) / len(order)))
    u = np.eye(n)
    for j in order:
        v = np.eye(n)[j] - np.eye(n)[j + 1]
        g = 0.66 + j / 17 if j != cut or connected else 0
        gate = np.eye(n) + (np.exp(-2j * g) - 1) * np.outer(v, v) / 2
        u = d @ gate @ d @ u
    return u


def family(u, powers):
    return np.array([np.linalg.matrix_power(u, i) for i in powers])


def test_all_small_calendars():
    cases = 0
    for n in range(2, 7):
        for order in permutations(range(n - 1)):
            times = np.argsort(order)
            for cut in range(n - 1):
                left = powers(times[: cut + 1])
                right = powers(times[cut:][::-1])
                union = sorted(set(left) | set(right))
                assert len(union) < n
                assert union == list(range(min(union), max(union) + 1))
                y = example(order, cut, 0)
                x = example(order, cut, 0.42)
                xu, yu = family(x, union), family(y, union)
                for k, window in enumerate((left, right)):
                    j = -k
                    assert np.linalg.matrix_rank(xu[:, :, j]) == len(union)
                    indices = [union.index(t) for t in window]
                    a, b = xu[indices, :, j], yu[indices, :, j]
                    far = slice(cut + 1, n) if not k else slice(0, cut + 1)
                    assert np.max(abs(a[:, far])) < 1e-12
                    assert np.linalg.matrix_rank(a) == len(window)
                    np.testing.assert_allclose(
                        a,
                        b * np.exp(-0.42j * k * np.array(window))[:, None],
                        atol=1e-12,
                    )
                # In the common Laurent window, the end changes have no
                # constant coefficient, even allowing all complex prices.
                both = set(left) & set(right)
                diff = (xu - yu)[[union.index(t) for t in both], :, -1]
                vec = np.eye(n)[-1]
                assert np.linalg.matrix_rank(np.vstack([diff, vec]), tol=1e-10) == len(
                    both
                )
                cases += 1
    assert cases == sum(factorial(k) * k for k in range(1, 6))


def test_cut_control():
    r = np.diag(np.arange(8) > 2)
    for active in (False, True):
        u = example([2, 1, 5, 0, 3, 4, 6], 2, 0.42, active)
        residual = np.linalg.norm(u @ r - r @ u)
        assert residual > 0.8 if active else residual < 1e-14
