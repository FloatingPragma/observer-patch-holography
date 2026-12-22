"""Search all aliased affine steps, with rejection by a likelihood bound."""

from math import log, pi
import numpy as np
from . import score
from .reader import read


def upper(inputs, base, delta, a, b):
    # Centre and half-widths in radians. Two bounds, both on the
    # whole rectangle. Keep the smaller one. All scores are unscaled.
    c, z, n, w = inputs
    v = z * np.exp(-2j * (base * n + delta * w))
    mid = c + v.real
    r = a * abs(n) + b * abs(w)
    distance = abs(z)
    cap = np.minimum(1, mid + 2 * distance * np.minimum(1.0, r))
    box = score.log_score(cap)
    # log(u) <= log(t) + (u-t)/t. Bound the total linear term
    # after adding the signed derivatives. |P''| <= 4 |z|.
    t = np.maximum(mid, 0.001)
    grad = 2 * v.imag / t
    slope = a * abs(grad @ n) + b * abs(grad @ w)
    tangent = float((np.log(t) + (mid - t + 2 * distance * r * r) / t).sum() + slope)
    return min(box, tangent) + 1.0e-7 * len(c)


def cover(inputs, reference, resolution=0.0004, constant=False):
    """Outer cover of the 99% confidence set. Numerical, double precision."""
    threshold = reference - log(100)
    stack = [(0.0, 0.0, pi / 2, 0.0 if constant else pi / 2)]
    retained = []
    cells = 0
    while stack:
        x, y, a, b = stack.pop()
        cells += 1
        if upper(inputs, x, y, a, b) < threshold:
            continue
        if max(a, b) <= resolution:
            retained.append((x - a, x + a, y - b, y + b))
        elif a >= b:
            stack.extend([(x - a / 2, y, a / 2, b), (x + a / 2, y, a / 2, b)])
        else:
            stack.extend([(x, y - b / 2, a, b / 2), (x, y + b / 2, a, b / 2)])
    if not retained:
        return cells, 0, None
    boxes = np.asarray(retained)
    return (
        cells,
        len(retained),
        [(float(boxes[:, k].min()), float(boxes[:, k + 1].max())) for k in (0, 2)],
    )


def diagnose(book):
    inputs = score.terms(book, book.ticks)
    a, b = score.calibration(book)[2][:2]
    reference = score.likelihood(inputs, a, b - a)
    return dict(
        reference=reference,
        constant=cover(inputs, reference, constant=True),
        phase=cover(inputs, reference),
        every_question=cover(score.terms(book, book.questions), reference),
        home_only=cover(score.terms(book, book.at_home), reference),
    )


if __name__ == "__main__":
    print(diagnose(read()))
