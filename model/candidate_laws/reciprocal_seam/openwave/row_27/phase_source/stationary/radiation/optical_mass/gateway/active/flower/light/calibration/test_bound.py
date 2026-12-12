"""Check the spectral polynomial on a periodic chart larger than its walk range."""

from fractions import Fraction
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway.active.flower.light.calibration import (
    bound,
)


def test_bound():
    data = bound.certificate()
    p = 2 * np.pi * np.arange(48) / 48
    x = p[:, None]
    lam = 6 - 2 * (np.cos(x) + np.cos(p) + np.cos(x - p))
    z = 1 - lam / 9
    # sqrt(1-z) = (1-z) sum_i binom(2i,i) (z/4)^i.
    poly = np.ones_like(z)
    for i in range(31, 0, -1):
        poly = 1 + poly * z * (2 * i - 1) / (2 * i)
    y = lam / 36
    low = 3 * (1 - z) * poly * (1 + y / 2 + 3 * y * y / 8)
    assert np.all(low <= np.sqrt(lam / (1 - y)) + 1e-13)
    mean = np.mean((8 - lam) ** 2 * low)
    assert abs(mean - float(Fraction(*data["spectral"]))) < 1e-13
    assert np.exp(-mean / 72) < data["visibility_upper"]
