"""Check the local maps against the full collar and the common protected service."""

from collections import defaultdict
from itertools import product
from math import sqrt

import numpy as np
from scipy.linalg import expm

from ....reciprocal_seam.electric import repair_terms
from ... import cell, delivery
from .law import Link, Record, Q, LOAD, contact, build, G, launch
from .line import cell as local_matrix

Y = (0, 2, 2, 2, -3, -3, -6)


def flip(w):
    return Link(w.b, w.a, -w.f, -w.collar)


def central(w):
    return (Q[w.a] - w.f, Q[w.b] + w.f, Y[w.a] + Y[w.b], LOAD[w.a] + LOAD[w.b])


def test_projector_and_edge_reversal():
    for a, b, x, c in product(range(7), range(7), range(-3, 4), (-2, 0, 2)):
        w = Link(a, b, x, c)
        square = defaultdict(float)
        for z, r in contact(w):
            assert central(w) == central(z)
            assert dict(contact(z))[w] == r
            # Reversing the incidence order also reverses the singlet convention.
            phase = 1 if bool(w.collar) == bool(z.collar) else -1
            assert dict(contact(flip(w)))[flip(z)] == phase * r
            for dest, t in contact(z):
                square[dest] += r * t
        for y, t in square.items():
            assert abs(t - 2 * dict(contact(w))[y]) < 1e-14


def test_coin_compression_and_resonance():
    for a, b, f in product(range(7), range(7), range(-4, 5)):
        if {a, b} != {0, 6}:
            continue
        terms = repair_terms(a, b, f)
        v = dict(launch(a, b, f))
        assert len(terms) == 4
        for t in terms:
            assert (
                abs(
                    v[Link(t.left, t.right, t.flux, t.collar[1])] / sqrt(2)
                    - float(t.amplitude)
                )
                < 1e-14
            )
    # Use a separate analytic calibration at equal squared prices.
    equal = local_matrix(-1.5)
    s = np.array([0, 1, -1]) / sqrt(2)
    unit = expm(-2j * (equal - np.eye(3) / 48))
    np.testing.assert_allclose(unit[:, 0], s, atol=1e-13)
    np.testing.assert_allclose(unit @ s, [1, 0, 0], atol=1e-13)
    # Keeping the forward transfer alone loses norm conservation.
    forward = np.outer(s, [1, 0, 0])
    assert np.linalg.norm(expm(-1j * G * forward)[:, 0]) > 1.2


def test_protected_stock_delivery():
    operators = []
    for i, h in zip(cell.LABELS, cell.reference_prices(), strict=True):
        start = Record((i, 0), (0,), (0,))
        words, _, _, H = build(start, ((0, 1),))
        assert words == [start, Record((0, i), (-Q[i],), (0,))]
        operators.append(H.toarray() + np.eye(2) * h / 108)
    for n in (1, 2, 4):
        direct = np.array([expm(-1j * n * h)[:, 0] for h in operators]).T
        np.testing.assert_allclose(direct, cell.route(n), rtol=0, atol=2e-13)
    r = delivery.run()
    assert r["checked_probabilities"] == 904320 and r["max_joint_residual"] < 5e-12
    assert (
        r["filtered"]["rank"] == [9, 10, 12] and r["free_then_booked"]["rank"][-1] == 12
    )
    assert r["copied_label"]["rank"][-1] < 12
