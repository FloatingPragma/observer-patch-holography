"""Both error signs at both radii and sufficient margins for the drift controls."""

from fractions import Fraction

import numpy as np
import pytest

from . import range_precision as p
from . import tetra_ranges as t


def perturbed(radius, eps, raw):
    d = t.chords(np.vstack([np.zeros(3), radius * t.U]))
    # Choose opposite signs for radial and rim errors.
    q = d - eps * np.outer([-1, 1, 1, 1, 1], [-1, 1, 1, 1, 1])
    if raw:
        a = q.diagonal().copy()
        q -= (a[None, :] + a[:, None]) / 2
    else:
        np.fill_diagonal(q, 0)
    return t.infer(q, radius)


@pytest.mark.parametrize("raw", [False, True])
@pytest.mark.parametrize("sign", [-1, 1])
def test_attained(raw, sign):
    for eps in [1e-8, 3.4e-5, 0.02**2 / 3]:
        a = perturbed(0.02, sign * eps, raw)
        b = perturbed(0.04, -sign * eps, raw)
        for y, orientation in ((a, sign), (b, -sign)):
            assert y["scalar"] == pytest.approx(
                orientation * p.scalar_error(y["radius"], eps, raw=raw), abs=1e-7
            )
        assert t.extrapolate(a, b) == pytest.approx(
            sign * p.two_radius_error(0.02, eps, raw=raw), abs=1e-7
        )


def test_supplied_controls_and_resolution():
    r = Fraction(1, 50)
    for raw, threshold in [(False, "1.04e-9"), (True, "7.18e-10")]:
        assert p.two_radius_error(r, Fraction(threshold), raw=raw) < 1
        for mode in ("space", "product"):
            for k in (0, -1, 1):
                for x in (0.02, 0.04):
                    assert p.positive_weights(t.synthetic(x, mode, k), 3.4e-5, raw=raw)
