"""Independent integer-interval Taylor certificate for Rise. See NUMERIC.md."""

from math import isqrt, pi, sqrt

from .roll import STOP, step

# Closed intervals in multiples of 1/B. All enclosing operations round out.
B = 1 << 112
K = 26
SPLIT = 4
VACUUM = (sqrt(5 / 3), -2 * sqrt(5 / 3) / 3)
STARTS = ((1, 0), (1, 0.125), (1.25, -0.75), (1.25, -0.78125), (1.5, -1.5), VACUUM)


def _point(x):
    a, b = x.as_integer_ratio()
    assert B % b == 0
    exact = a * (B // b)
    return exact, exact


def _add(x, y):
    return x[0] + y[0], x[1] + y[1]


def _div(x, n):
    return x[0] // n, -((-x[1]) // n)


def _mul(x, y):
    terms = [a * b for a in x for b in y]
    return _div((min(terms), max(terms)), B)


def _widen(x, numerator, denominator):
    error = (numerator * B + denominator - 1) // denominator
    return x[0] - error, x[1] + error


def _inverse_tangent(n):
    # Alternating series for atan(1/n), up to and excluding term 28.
    s = (0, 0)
    for i in range(28):
        s = _add(s, _div(_point((-1) ** i), (2 * i + 1) * n ** (2 * i + 1)))
    return _widen(s, 1, 57 * n**57)


def _spacing(level):
    faces = 20 * 4**level
    du = sqrt(1.5) / (3 * sqrt(faces * sqrt(3) / (16 * pi)))
    # Machin identity, then du² = 8π/(3·faces·√3).
    pi_box = _add(
        _mul(_point(16), _inverse_tangent(5)), _mul(_point(-4), _inverse_tangent(239))
    )
    root = isqrt(3 * B * B)
    lo = isqrt(8 * pi_box[0] * B * B // (3 * faces * (root + 1)))
    hi = isqrt(8 * pi_box[1] * B * B // (3 * faces * root)) + 1
    value = _point(du)[0]
    h = _div((min(lo, value), max(hi, value)), SPLIT)
    assert h[0] > 0 and h[1] * 60 <= B
    return du, h


def _convolve(a, b, n):
    lo, hi = 0, 0
    for j in range(n + 1):
        x, y = a[j]
        u, v = b[n - j]
        terms = x * u, x * v, y * u, y * v
        lo += min(terms)
        hi += max(terms)
    return _div((lo, hi), B)


def _advance(q, p, h):
    """One exact-ODE enclosure, using power series in t/h."""
    speed = max(map(abs, p))
    assert q[1] <= 3 * B and speed <= 15 * B
    assert 60 * q[0] - speed - 6 * B > 48 * B  # q(t) > 4/5, so convex
    a = [q, _mul(h, p)]
    square, fourth = [], []
    delta, phase = (0, 0), (0, 0)
    for n in range(K - 1):
        square.append(_convolve(a, a, n))
        fourth.append(_convolve(square, square, n))
        fifth = _convolve(fourth, a, n)
        force = 3 * fifth[0] - a[n][1], 3 * fifth[1] - a[n][0]
        derivative = _div(force, 4 * (n + 1))
        a.append(_div(_mul(_mul(h, h), derivative), n + 2))
        delta = _add(delta, derivative)
        phase = _add(phase, _div(square[n], n + 1))
    position = sum(x[0] for x in a), sum(x[1] for x in a)
    velocity = _add(p, _mul(h, delta))
    return (
        _widen(position, 3 * 6, 5 * 6 ** (K + 1)),
        _widen(velocity, 30 * (K + 1) * 36, 25 * 6**K),
        _widen(_mul(h, phase), 9 * 6, 60 * 5 * 6 ** (K - 1)),
    )


def certificate(level, q, p):
    du, h = _spacing(level)
    qbox, pbox, total = _point(q), _point(p), (0, 0)
    if (q, p) == VACUUM:
        # Include the exact zero-energy target as well as the implemented start.
        root = isqrt(5 * B * B // 3)
        qbox = min(root, qbox[0]), max(root + 1, qbox[1])
        lo, hi = _div((-2 * (root + 1), -2 * root), 3)
        pbox = min(lo, pbox[0]), max(hi, pbox[1])
    elapsed = 0.0
    errors = dict.fromkeys(["q", "p", "q2", "interval", "prefix"], 0)
    for completed in range(256):
        q, p, phase, halted = step(q, p, du)
        area = (0, 0)
        for _ in range(SPLIT):
            qbox, pbox, increment = _advance(qbox, pbox, h)
            if qbox[0] ** 2 >= 8 * B * B:
                assert halted and (q, p, phase) == (STOP, 0.0, 0.0)
                return completed, elapsed, errors
            assert qbox[1] ** 2 < 8 * B * B
            area = _add(area, increment)
        assert not halted
        total = _add(total, area)
        elapsed += phase
        for key, x, box in (
            ("q", q, qbox),
            ("p", p, pbox),
            ("q2", q * q, _mul(qbox, qbox)),
            ("interval", phase, area),
            ("prefix", elapsed, total),
        ):
            distance = max(abs(_point(x)[0] - z) for z in box)
            errors[key] = max(errors[key], distance)
    raise AssertionError("no optical stop certified")


def test_saturation_and_equilibrium():
    for start in ((STOP, 0), (3, 1)):
        assert step(*start, 0.05) == (STOP, 0.0, 0.0, True)
    q = 3 ** (-0.25)
    end, v, phase, halt = step(q, 0.0, 0.05)
    assert not halt and abs(end - q) < 1e-15 and abs(v) < 1e-15
    assert abs(phase - 0.05 * q * q) < 1e-15
    assert step(1, 0, 0.05)[0] > 1


EXTRA = ((1.01, 0), (1.02, 0), (1.1, 0.125), (1.15, 0.125))
CASES = (
    (3, STARTS, (23, 20, 37, 46, 37, 38)),
    (4, STARTS, (47, 40, 75, 93, 75, 77)),
    (3, EXTRA, (22, 22, 16, 14)),
)


def test_complete_epochs():
    limits = dict(q=4, p=50, q2=20, interval=1, prefix=3)
    for level, starts, counts in CASES:
        for start, expected in zip(starts, counts, strict=True):
            n, _, errors = certificate(level, *start)
            assert n == expected
            for key, bound in limits.items():
                assert errors[key] * 10**9 < B * bound


def test_short_stationary_control():
    # Compare the computed trajectory with the intended exact equilibrium.
    root = isqrt(3 * B * B)
    exact_q2 = B * B // (root + 1), B * B // root + 1
    for level in (3, 4):
        q, p, elapsed = 3 ** (-0.25), 0.0, 0.0
        du, h = _spacing(level)
        for n in range(1, 97):
            q, p, phase, halted = step(q, p, du)
            elapsed += phase
            assert not halted and abs(p) < 1e-12
            target = _mul(_point(n * SPLIT), _mul(h, exact_q2))
            for value, box in ((q * q, exact_q2), (elapsed, target)):
                assert max(abs(_point(value)[0] - z) for z in box) * 10**12 < B


if __name__ == "__main__":
    for level, starts, _ in CASES:
        for start in starts:
            n, elapsed, errors = certificate(level, *start)
            print(
                level,
                start,
                n,
                round(elapsed, 9),
                *[f"{e / B:.3g}" for e in errors.values()],
            )
