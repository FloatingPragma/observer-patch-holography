"""Exact tests of the current projection plus numerical checks of the ceiling."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import atanh, expm1, isclose, log, sqrt


def ceiling(s, t, eta):
    if s >= (1 - eta**2) * t:
        return t
    return (sqrt((1 - eta**2) * s) + eta * sqrt(t - s)) ** 2


def entropy(u):
    return 2 * u * atanh(u)


def inverse(x):
    a, b = 0.0, 1.0
    for _ in range(52):
        u = (a + b) / 2
        if entropy(u) < x:
            a = u
        else:
            b = u
    return (a + b) / 2


def split(d, u):
    return (d + (1 - d) * u) ** 2, 1 - 2 * d * (1 - d) * (1 - u)


def numerical():
    for u in (0, 0.03, 0.2, 0.5, 0.75, 0.9, 0.98):
        m = entropy(u) / 2
        assert isclose(inverse(2 * m), u, abs_tol=1e-14)
        if m < 1:
            eta = sqrt(m * (1 - u * u)) - u * sqrt(1 - m)
            assert isclose(ceiling(u * u, 1, eta), m, abs_tol=1e-13)
            assert ceiling(u * u, 1, eta + 1e-5) > m
    m = log(3) / 4
    assert 0.02802 < sqrt(0.75 * m) - 0.5 * sqrt(1 - m) < 0.02803
    for cap, u, v in product(
        (0.2, 0.5, 0.8, 1.0), (0, 0.3, 0.6, 0.95), (0.2, 0.55, 0.92)
    ):
        # Two original slots with different biases and fractional slopes.
        slots = [(0.25, u, 0.4 * cap), (0.75, v, 0.75 * cap)]
        s, t = [sum(a * split(d, b)[k] for a, b, d in slots) for k in range(2)]
        ss = tt = 0
        for g in (0, 1):
            weights = [a * (d / cap if g else 1 - d / cap) for a, b, d in slots]
            mass = sum(weights)
            x = (
                sum(w * entropy(b) for w, (_, b, _) in zip(weights, slots, strict=True))
                / mass
            )
            a, b = split(g * cap, inverse(x))
            ss += mass * a
            tt += mass * b
        assert s <= ss + 1e-14 and t <= tt + 1e-14
        for eta in (0.0, 0.02, 0.25, 0.6, 1.0):
            f = ceiling(s, t, eta)
            assert f <= ceiling(ss, tt, eta) + 1e-13
            for p in (1, 0.1, 0.01, 0.001):
                kappa = 1 + p * expm1(-1 / p)
                angle = min(eta, sqrt(max(0, 1 - s / t)))
                actual = (
                    sqrt((1 - angle**2) * s) + angle * sqrt(max(0, kappa * (t - s)))
                ) ** 2
                assert kappa * f - 1e-13 <= actual <= f + 1e-13


def history(groups, n):
    """Condition on n arrivals at arbitrary fixed times. Check every signed gain."""
    assert sum(a for a, *_ in groups) == 1
    s = sum(a * (d + h * u) ** 2 for a, u, h, d in groups)
    t = sum(a * (h * h + d * d + 2 * h * d * u) for a, u, h, d in groups)
    marks = list(product(range(len(groups)), (-1, 1), (-1, 1)))
    moments = defaultdict(F)
    cross = defaultdict(F)
    for initial, events in product(range(2), product(marks, repeat=n)):
        site = initial
        predicted = None
        mass = F(1, 2)
        score = signed = residual = blank = 0
        gains = []
        for k, (i, sigma, eps) in enumerate(events):
            a, u, h, d = groups[i]
            mass *= a * (1 + eps * u) / 4
            pair = site if eps == 1 else 1 - site
            gains.append(((k, i, sigma, pair), eps))
            score += sigma * (h + d * eps)
            signed += sigma * (d + h * u) * eps
            residual += sigma * h * (1 - u * eps)
            # Predictable antisymmetric gains indexed by the physical pair.
            plus = [0, 0]
            if predicted is not None:
                plus[predicted] = sigma * h * (1 - u)
                plus[1 - predicted] = -sigma * h * (1 + u)
            blank += eps * plus[pair]
            predicted = 1 - pair if eps == 1 else pair
            site = 1 - site
            assert predicted == site
        assert score == signed + residual
        for label, sign in gains:
            cross[label, 0] += mass * sign * residual
            cross[label, 1] += mass * sign * blank
        for name, value in enumerate(
            (
                1,
                score,
                signed,
                blank,
                score**2,
                signed**2,
                residual**2,
                blank**2,
                blank * score,
                signed * score,
            )
        ):
            moments[name] += mass * value
    assert not any(cross.values())
    assert [moments[i] for i in range(10)] == [
        1,
        0,
        0,
        0,
        n * t,
        n * s,
        n * (t - s),
        (n - 1) * (t - s),
        (n - 1) * (t - s),
        n * s,
    ]


def main():
    numerical()
    for groups in (
        [(F(1), F(0), F(1), F(0))],
        [(F(1), F(1, 2), F(0), F(1))],
        [(F(1, 3), F(1, 4), F(1), F(0)), (F(2, 3), F(3, 5), F(2, 3), F(1, 3))],
    ):
        for n in range(1, 4):
            history(groups, n)
    print(
        "Signed projection, blank counter, entropy threshold and two-group bounds passed"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
