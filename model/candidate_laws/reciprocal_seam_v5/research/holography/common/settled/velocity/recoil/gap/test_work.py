"""Check the two-price calibration and sum the action on the two bulk modes."""

import json
import os

import numpy as np
import pytest
from scipy.linalg import expm

from . import experiment as e, reader, work


def sum_prices(b):
    # A two-site periodic interior with integer holds after both matchings.
    # This is the shifted zone edge where the derivative in k vanishes.
    g, u = np.pi/4, 1/72
    k = np.pi+(b-2)*u
    v = np.diag([-u, u])
    even = v+g*np.array([[1, -1], [-1, 1]])
    odd = v+g*np.array([[1, -np.exp(-1j*k)], [-np.exp(1j*k), 1]])
    sequence = [even, odd]+[v]*(b-2)
    unitary = np.linalg.multi_dot([expm(-1j*h) for h in sequence[::-1]])
    roots, waves = np.linalg.eig(unitary)
    angles = -np.angle(roots)
    prices = np.zeros(2)
    for h in sequence:
        prices += np.diag(waves.conj().T @ h @ waves).real
        waves = expm(-1j*h) @ waves
    return np.ptp(angles)/2, 6*np.ptp(prices)/(2*b)


def test_price_comparison():
    data = json.loads(work.OUTPUT.read_bytes())
    assert work.run(os.environ.get("OPH_LDC_ROOT")) == data
    earlier = json.loads(e.OUTPUT.read_bytes())
    for name in ("world8", "world12", "sphere48", "sphere80"):
        b = len(earlier["shots"][name]["groups"])
        band, clock, _ = reader.audit(earlier, name)
        out = work.comparison(data, b)
        gap, price = sum_prices(b)
        assert out["gap"].overlaps(band.gap()) and out["tick"].overlaps(clock.step)
        assert out["gap"].contains(float(gap)) and out["action_price"].contains(float(price))
        assert out["conversion"].contains(6)
        assert out["action_price"] < out["phase_price"]
    data["rows"]["down"]["after"] = 0
    with pytest.raises(ValueError, match="price"):
        work.comparison(data, 7)
