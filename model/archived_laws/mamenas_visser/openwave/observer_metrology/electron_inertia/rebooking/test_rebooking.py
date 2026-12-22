"""Preserve the finite gap cancellation and independent-service coverage."""

from itertools import product

import numpy as np

from . import __main__ as bookings


def test_shared_service_interval_includes_every_corner():
    pe = [0.000268, 0.000272]
    pm = [0.0560, 0.0562]
    service = np.array([0.0109, 0.0112])
    lo, hi = bookings.ratio_bounds(pe, pm, service, shared=True)
    for p, q, a in product(pe, pm, np.linspace(*service, 9)):
        ratio = bookings.gap(p, a) / bookings.gap(q, a)
        assert lo <= ratio <= hi
    separate = bookings.ratio_bounds(pe, pm, service, shared=False)
    assert separate[0] < lo < hi < separate[1]
    for p, q, a, b in product(pe, pm, service, service):
        ratio = bookings.gap(p, a) / bookings.gap(q, b)
        assert separate[0] <= ratio <= separate[1]


def test_full_selector_normalization_and_refinement():
    p = bookings.weight(2 / 9, np.arange(3))
    np.testing.assert_allclose(p.sum(), 1, atol=1e-15)
    a = bookings.angle(np.sqrt(2) / 1e5)
    near_limit = bookings.gap(p[1], a) / bookings.gap(p[2], a)
    np.testing.assert_allclose(near_limit, p[1] / p[2], atol=1e-13)
