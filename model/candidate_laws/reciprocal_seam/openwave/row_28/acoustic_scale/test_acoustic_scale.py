"""Numerical checks using adaptive integration and a different parameterization."""
import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from project import PAD, SAVED, clock, read_bao, shapes
from contrast import RECORD, compare, sensitivity


def test_shapes():
    z, names, *_ = read_bao()
    m = np.array([0., 0.1, 0.3, 0.8, 1.])
    for observed, dust in zip(shapes(z, names, m), m):
        for x, name, value in zip(z, names, observed):
            def radial(t):
                return 1 / sqrt(1-dust + dust*(1+t)**3)
            dm = quad(radial, 0, x)[0]
            wanted = {"DH_over_rs": radial(x), "DM_over_rs": dm,
                      "DV_over_rs": (x*radial(x)*dm**2)**(1/3)}[name]
            assert abs(value - wanted) < PAD
    with pytest.raises(ValueError):
        shapes(z, names, np.array([1.01]))


@pytest.mark.parametrize("label,idx", [("DR2", 2), ("replacement", 3)])
def test_product_boundary(label, idx):
    data = read_bao()
    z, names = data[:2]
    y, cov = data[idx]
    bounds = json.loads(SAVED.read_text())[label]
    # Independent coordinate mu = rho_m / rho_vac, integrate at fixed product.
    def minimum(product):
        def score(mu):
            def ray(t):
                return 299792.458 / product / sqrt(1 + mu*(1+t)**3)
            expected = []
            for redshift, tag in zip(z, names):
                dm = quad(ray, 0, redshift)[0]
                dh = ray(redshift)
                dv = (redshift*dm*dm*dh)**(1/3)
                expected.append(dict(DM=dm, DH=dh, DV=dv)[tag[:2]])
            r = y - expected
            return r @ np.linalg.solve(cov, r)
        fit = minimize_scalar(score, bounds=(0.1, 1.), method="bounded", options={"xatol": 1e-11})
        assert fit.success
        return fit.fun - bounds["chi2_ceiling"]

    lo, hi = bounds["product_km_s"]
    assert lo < brentq(minimum, 8000, 8500) < lo + 1.
    assert hi - 1. < brentq(minimum, 8500, 9000) < hi
    assert (minimum(55.26744969*147.05) > 0) == (label == "replacement")
    assert minimum(55.77120917*147.05) < 0


def test_velocity_and_control():
    k = sensitivity(.934, .3153) / sensitivity(4., .3153)
    for key in ["DR2", "replacement"]:
        record = json.loads(RECORD.read_text())[key]
        m = json.loads(SAVED.read_text())[key]["fraction_bounds"]
        assert record["unit_weight"]["signed_gap"] < 0
        assert record["weighted"]["strict_per_line_error_limit"] > 0.013
        for h, branch in [(55.26744969, "screen"), (55.77120917, "reference")]:
            a, b = record["weighted"][branch]
            for dust in np.linspace(*m, 101):
                def velocity(z):
                    # Derivative of the ratio of two comoving scale factors.
                    h0 = h / sqrt(1-dust)
                    he = sqrt(h*h + (h0*h0 - h*h)*(1+z)**3)
                    return 2.99792458e10 * 315576000/3.0856775814913673e19 * (h0 - he/(1+z))
                assert a < velocity(.934)-k*velocity(4.) < b
            assert clock(m[0], h, 2.33) > 0 > clock(m[1], h, 2.33)
            assert compare(m, h, h, k)["signed_gap"] < 0
            # An additive zero point affects the weighted receiver.
            bias = 0.1
            assert (1-k)*bias > record["weighted"]["signed_gap"]
    assert clock(1/2, 55., .934) < clock(0, 55., .934)
