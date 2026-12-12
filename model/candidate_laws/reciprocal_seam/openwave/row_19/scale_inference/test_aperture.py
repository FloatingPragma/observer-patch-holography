"""Check the aperture inequalities and the independent shell program."""

from fractions import Fraction as Q
from itertools import product
from math import isclose, log, pi, sqrt

import numpy as np
from scipy.optimize import linprog

from model.candidate_laws.reciprocal_seam.openwave.row_19.scale_inference import aperture as a


def test_controls():
    assert a.fraction_boxes([(1, 0, -1)]) is None
    assert a.fraction_boxes([(1, 3, 4), (2, 1, 2)]) is None
    assert a.fraction_boxes([(1, 0, 0), (2, 0, 0)]) == [(1, 0, 0), (2, 0, 0)]
    # A point source and any interior second moment cancel in the contrast.
    for w, q, moment in product((Q(0), Q(1, 17)), repeat=3):
        def f(r):
            return 2*w/3 + q/r - moment/r**3
        assert 3*(16*f(4) - 10*f(2) + f(1))/14 == w


def test_binary_and_independent_reports():
    check = a.guard()["product_checks"]
    # A single fair verdict, a re-used one and independent local verdicts
    # have distinct responses at the same three-panel calibration.
    assert Q(check[2]["single_verdict_information"]) <= 1
    assert Q(check[0]["signed_slope_bits"]) < Q(check[2]["signed_slope_bits"]) < Q(3, 66)
    # One fair verdict saturates the optimistic bound for S = ±1/4
    # with no erasure and capacity ln(2). Varying the sign tests sensitivity.
    for direction in (-1, 0, 1):
        u = (-direction, direction)
        s = (-Q(1, 4), Q(1, 4))
        j = sum(x*y for x, y in zip(u, s, strict=True))/2
        assert j == Q(direction, 4)
        assert 16*j*j == sum(x*x for x in u)/2


def test_independent_ngc3198():
    # Parse the source table directly, with mass lengths scaled by 10^6
    # for LP stability. Primal variables are nonnegative shell increments.
    panel = a.report()["ngc3198"]
    data = a.HERE.parents[5] / "code/cosmology/rar_deep_regime/data/table2.dat"
    rings = []
    for line in data.read_text().splitlines():
        name, _, r, v, e, gas, disk, bulge, *_ = line.split()
        if name != "NGC3198":
            continue
        r, v, e, gas, disk, bulge = map(float, (r, v, e, gas, disk, bulge))
        b = gas*abs(gas) + 0.5*disk*abs(disk) + 0.7*bulge*abs(bulge)
        if 0 < b/r*1e6/3.085677581491367e19 < 1.2e-11:
            scale = 1e6*r/299792.458**2
            rings.append((r, scale*((v-e)**2-b), scale*((v+e)**2-b)))
    radii, low, high = np.array(rings).T
    mat = np.tri(len(radii))
    # Spherical shell weights take their extrema at interval edges.
    for row, r in zip(panel["allowed_fractions_one_error"], radii, strict=True):
        assert r == row["kpc"]
        for d, sign, key in [(radii, 1, "low"), (np.r_[0., radii[:-1]], -1, "high")]:
            cost = sign*np.maximum(0, r**2-d**2) / r**3
            fit = linprog(cost, A_ub=np.vstack([mat, -mat]),
                          b_ub=np.r_[high, -low], method="highs")
            assert fit.success
            assert isclose(sign*fit.fun, 1e6*row[key], abs_tol=1e-10)
    radius = sqrt(20*4**202*1.6309682414/(4*pi))*1.616255e-35
    whole = panel["minimum_information_at_last_ring"]*(44.08*3.085677581491367e19/radius)**2
    assert isclose(whole, panel["with_whole_screen_budget"], rel_tol=1e-10)
    # Independent conversion directly from measured orbital units.
    mu = 22.12 * 3.085677581491367e19 * (151**2-40.92**2-0.5*91.56**2)/299792.458**2
    norm = 9*pi/log(2)*(mu/1.616255e-35)**2
    assert isclose(norm, panel["minimum_information_at_twice_radius"], rel_tol=1e-10)
