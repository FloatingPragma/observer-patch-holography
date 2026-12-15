"""Check the spacetime representative of the exact source and a clocked probe."""

from math import pi

import numpy as np
from scipy.special import expn

from . import signed_marks as marks


def test_null_projection():
    # chi' is a negative smooth bump of integral -1 on (R,2R).
    nodes, weights = np.polynomial.legendre.leggauss(96)
    R = 1 / 256
    radius = R * (3 + nodes[:, None]) / 2
    volume = np.outer(weights, weights) * R / 2
    bump = marks.p.bump(nodes)
    first = (-2 * bump / (R * (weights @ bump)))[:, None]
    second = first * (-4 * nodes[:, None] / (R * (1 - nodes[:, None] ** 2) ** 2))
    cosine = nodes[None, :]
    n, width = marks.BASE, 1 / 80
    indices, primitive = marks.shape(width, n)
    stops = marks.ORIGIN + indices / n
    source, probe, wrong = [], [], []
    for s in stops:
        m = s + radius * cosine
        u = m - radius
        t = u - 0.5
        v = np.maximum(1 - (t / width) ** 2, 1e-12)
        g = -np.e * v * expn(2, 1 / v) / 2
        dg = t * marks.p.bump(t / width) / width**2
        # Direct 3D plane projection, not the angular integration by parts.
        factor = 2 * pi * volume * radius**2

        def smear(w, dw):
            return (second * w - 2 * first * dw) / (4 * pi * radius * m)

        source.append(np.sum(factor * m * smear(2 * pi * g, 2 * pi * dg)))
        probe.append(np.sum(factor * m * smear(u * g, g + u * dg)))
        wrong.append(np.sum(factor * m**2 * smear(2 * pi * g, 2 * pi * dg)))
    np.testing.assert_allclose(source, 2 * pi * primitive, atol=3e-9, rtol=0)
    np.testing.assert_allclose(probe, stops * primitive, atol=3e-9, rtol=0)
    assert max(abs(wrong - 2 * pi * primitive)) > 0.5
