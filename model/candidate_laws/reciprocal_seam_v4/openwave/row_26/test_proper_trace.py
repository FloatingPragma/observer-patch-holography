"""Conditional scalar wave controls. All traces use local proper-time filters."""

from math import exp, isclose, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre


def trace(s, a, b, *, modes=320, points=380, cells=None):
    """Two wall choices on [0,1] × two unit circles, in D,N order.

    Include the zero mode for Neumann and the angular degeneracies.
    Use cell-integrated orthonormal modes instead of point densities
    when cells per direction is supplied.
    """
    if cells is None:
        x, weight = roots_legendre(points)
        x, weight = (1 + x) / 2, weight / 2
    else:
        x = (np.arange(cells) + 0.5) / cells
        weight = np.full(cells, 1 / cells)
    f = 1 - 6 * x * (1 - x)
    lapse_cube = 1 + a * f + b * (1 - f)
    # Returning a complex perturbation supports a complex-step derivative.
    t = s / lapse_cube ** (2 / 3)
    n = np.arange(1, modes + 1)
    phase = pi * x[:, None] * n
    wall = np.exp(-(pi**2) * t[:, None] * n**2)
    circle = np.exp(-4 * pi**2 * t[:, None] * n**2)
    if cells is not None:
        # Exact squared overlap of a normalized cell indicator with
        # each mode includes its cell length, collected into weight.
        wall *= np.sinc(n / (2 * cells)) ** 2
        circle *= np.sinc(n / cells) ** 2
    periodic = (1 + 2 * circle.sum(axis=1)) ** 2
    d = 2 * (wall * np.sin(phase) ** 2).sum(axis=1)
    n_wall = 1 + 2 * (wall * np.cos(phase) ** 2).sum(axis=1)
    return (4 * pi * s) ** 1.5 * (np.array([d, n_wall]) @ (periodic * weight))


def rates(s, a, b):
    d, n = trace(s, a, b)
    single = 2 * (d - trace(4 * s, a, b)[0]) / sqrt(pi * s)
    return (n + d) / 2, (n - d) / sqrt(pi * s), single


def test_proper_clock_filter():
    omega, lapse, s = 7.0, 1.4, 0.09
    # Real wave contrast averaged over the positive half Gaussian.
    amplitude = quad(
        lambda tau: exp(-tau * tau / (4 * s))
        * np.cos(omega * tau / lapse)
        / sqrt(pi * s),
        0,
        10,
    )[0]
    assert isclose(amplitude, exp(-s * (omega / lapse) ** 2), abs_tol=1e-13)
    squared = (1 + exp(-4 * s * (omega / lapse) ** 2)) / 2
    assert abs(squared - amplitude) > 0.3


def test_area_and_volume():
    for a, b in ((0.0, 0.0), (0.3, 0.0), (0.0, 0.2), (-0.2, 0.15)):
        area = 2 * (1 + a) ** (2 / 3)
        previous = np.inf
        for size in (16, 32, 64, 128):
            s = size**-2
            v, pair, single = rates(s, a, b)
            print((a, b), size, v, pair, single)
            assert abs(pair - area) <= 0.65 * previous + 1e-11
            previous = abs(pair - area)
            assert isclose(v, 1 + b, abs_tol=2e-12, rel_tol=0)
            if size == 128:
                assert abs(pair - area) < 0.02 and abs(single - area) < 0.06
                np.testing.assert_allclose(
                    trace(s, a, b),
                    trace(s, a, b, modes=400, points=510),
                    atol=5e-12,
                    rtol=0,
                )


def test_raw_dirichlet_derivative_at_reference():
    step = 1e-18j
    for size in (16, 32, 64, 128):
        s = size**-2
        normalized = trace(s, step, 0)[0].imag / step.imag
        change_volume = trace(s, 0, step)[0].imag / step.imag
        # Derivatives from independent reflected Gaussian integrals.
        assert isclose(
            normalized, -2 * sqrt(pi * s) / 3 + 2 * s, abs_tol=1e-12, rel_tol=0
        )
        assert isclose(change_volume, 1 - 2 * s, abs_tol=1e-12, rel_tol=0)
        assert isclose(
            s * normalized / (4 * pi * s) ** 1.5,
            -1 / (12 * pi) + 2 * sqrt(s) / (4 * pi) ** 1.5,
            abs_tol=1e-12,
        )
        assert s * change_volume / (4 * pi * s) ** 1.5 > size / 50


def test_cell_normalization_and_fixed_grid_failure():
    s = 1 / 1024
    expected = trace(s, 0.3, 0)
    for cells, bound in [(16, 0.39), (64, 0.033), (256, 0.0021), (1024, 0.00013)]:
        err = np.max(abs(trace(s, 0.3, 0, cells=cells) - expected))
        assert err < bound
    # Each of 8^3 equal cells has spectral weight at most one.
    s = 1 / 128**2
    coarse = trace(s, 0.3, 0, cells=8)
    assert np.all(coarse <= (4 * pi * s) ** 1.5 * 8**3)
    assert coarse.max() < 0.012 and trace(s, 0.3, 0).min() > 0.9
