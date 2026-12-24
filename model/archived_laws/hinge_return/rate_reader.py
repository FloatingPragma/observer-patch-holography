"""An oscillator and two propagation coefficients inferred from signed measurements."""

from fractions import Fraction as Q
import numpy as np


def cosine(first):
    """Cancel the common gain and DC level. Four consecutive measurements."""
    a, b, c, d = first
    if b == c:
        raise ValueError("No rate on this window")
    return Q(d - c + b - a, 2 * (c - b))


def continuation(first, c, n):
    if len(first) != 3:
        raise ValueError("Three initial values required")
    out = list(first)
    while len(out) < n:
        out.append((1 + 2 * c) * (out[-1] - out[-2]) + out[-3])
    return out


def polynomial(q, x, length):
    """Predicted impulse and minus its derivative in the spatial eigenvalue."""
    m = 6 - q
    d = np.array([q, m, -m, -q], dtype=object)
    l = np.array([q, m], dtype=object)
    # Pad the derivatives to the degrees of the numerator and denominator.
    bottom_x = np.array([0, 0, 4, 8, 4, 0, 0], dtype=object)
    top_x = np.convolve(l, np.array([0, 0, 2, 2], dtype=object)) * Q(1, 3)
    top = np.convolve(l, d) + x * top_x
    bottom = np.convolve(d, d) + x * bottom_x
    f, g = [], []

    def previous(poly, values):
        return sum(a * v for a, v in zip(poly[1:], reversed(values)))

    for i in range(length + 1):
        a, b = (top[i], top_x[i]) if i < len(top) else (0, 0)
        g.append(Q(previous(bottom_x, f) - b - previous(bottom, g), bottom[0]))
        f.append(Q(a - previous(bottom, f), bottom[0]))
    return tuple(f[1:]), tuple(g[1:])


def shortest(values):
    """Return a monic forward recurrence only at full column rank."""
    for order in range(1, len(values) // 2 + 1):
        rows = np.array(
            [values[k : k + order + 1] for k in range(len(values) - order)],
            dtype=object,
        )
        for i in range(order):
            pivot = next((k for k in range(i, len(rows)) if rows[k, i]), None)
            if pivot is None:
                break
            rows[[i, pivot]] = rows[[pivot, i]]
            rows[i] *= Q(1, rows[i, i])
            for k in range(len(rows)):
                if k != i:
                    rows[k] -= rows[i] * rows[k, i]
        else:
            if not rows[order:, -1].any():
                return tuple(-x for x in rows[:order, -1]) + (Q(1),)
    raise ValueError("No identified recurrence")


def apply(series, coeff):
    return [
        sum(a * b for a, b in zip(series[i:], coeff))
        for i in range(len(series) + 1 - len(coeff))
    ]


def slopes(c, field, moment):
    """Read both squared slopes. Only the xx moment enters."""
    g = [3 * x for x in moment]
    dc = -c / (1 - c)
    gap = (1, -2 * c, 1)
    slow = g
    for _ in range(3):
        slow = apply(slow, gap)
    values = {v / (dc * (2 - 2 * c) ** 3) for v in apply(slow, (1, -2, 1))}
    if len(values) != 1:
        raise ValueError("Inconsistent acoustic coefficient")

    def isolate(series):
        out = apply(series, (-1, 3, -3, 1))
        for _ in range(2):
            out = apply(out, (1, 1) if c == -1 else gap)
        return out

    # Compare with a unit squared slope. Lower powers in t have disappeared.
    reference = isolate([t * t * (v - dc) / 2 for t, v in enumerate(field, 1)])
    measure = isolate(g)
    ratios = {x / y for x, y in zip(measure, reference, strict=True) if y}
    if len(ratios) != 1 or any(
        x and not y for x, y in zip(measure, reference, strict=True)
    ):
        raise ValueError("Inconsistent second coefficient")
    return values.pop(), ratios.pop()
