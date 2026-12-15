"""Compare optical mark integrals to direct proper shell integrals."""

import json
from math import isclose, log

import numpy as np
from scipy.integrate import quad

from . import rim_balance as r


def test_source_and_controls():
    receipt = json.loads(r.OUT.read_bytes())
    actual = r.report()
    assert (
        receipt["manifest"]
        == actual["manifest"]
        == json.loads(r.SOURCE.read_bytes())["manifest_sha256"]
    )
    for arm, (g, b) in actual["unresolved_nats_per_dial"].items():
        np.testing.assert_allclose(
            [g, b], receipt["unresolved_nats_per_dial"][arm], atol=1e-15, rtol=0
        )
        if arm == "opposite":
            assert isclose(g, 3 * log(3) / 10 * 900029 / 121529856) and g == -b
        else:
            assert (g == 0) == (arm == "BFA_only")
            assert (b == 0) == (arm == "GHI_only")

    for label, row in receipt["controls"].items():
        a, b, c = row["coefficients"]
        response = actual["controls"][label]
        assert response.pop("coefficients") == (a, b, c)
        for key, value in response.items():
            assert isclose(value, row[key], abs_tol=1e-14, rel_tol=0)
        # Direct volume in units of 4π/3 via shell quadrature.
        vol = quad(lambda x: 3 * x * x * r.lapse_cube(x * x, a, b, c), 0, 1)[0]
        assert isclose(vol, 1 + b + c * 8 / 105)
        assert isclose(12 * response["sampled"], vol)
        assert isclose(4 * response["inward"], (1 + a) ** (2 / 3))
        if c == 0:
            assert isclose(response["unweighted_per_hit"], 1 + (a + 5 * b) / 6)
        else:
            assert r.lapse_cube(0, a, b, c) == r.lapse_cube(1, a, b, c) == 1 and vol > 1


def test_flux_weight_and_blind_finite_clocks():
    # A uniform impact parameter instead of a Lambert launch doubles
    # the observed rate even on the blank. A common normalization
    # of launches does not fix the angular law.
    blank = r.launch(0, 0, 0)["inward"]
    assert isclose(quad(lambda b: 0.5, 0, 1)[0], 2 * blank)
    # Invisible to any chosen finite set of clock shells, incl. both rims.
    for radii in [[0, 1], [0, 0.25, 0.5, 0.75, 1]]:

        def bump(x):
            return np.prod([(x * x - y * y) ** 2 for y in radii])

        assert all(bump(x) == 0 for x in radii)
        assert quad(lambda x: 3 * x * x * bump(x), 0, 1)[0] > 0


def test_recrossings_of_an_optical_shell():
    # Enter the shell at radius 1. If the line leaves the shell via its
    # inner radius, it re-enters on the return leg. Integrate over b.
    inner = 0.6

    def cube(x):
        return r.lapse_cube(x * x, 0.2, 0, 0)

    def inward(b):
        return cube(1) ** (2 / 3) + (b < inner) * cube(inner) ** (2 / 3)

    result = quad(lambda b: b / 2 * inward(b), 0, 1, points=[inner])[0]
    assert isclose(4 * result, cube(1) ** (2 / 3) + inner**2 * cube(inner) ** (2 / 3))
    assert result > r.launch(0.2, 0, 0)["inward"]


def test_ratio_needs_an_independent_control():
    def slope(beta_g, beta_b):
        def ratio(d):
            g = r.launch(d, beta_g * d, 0)
            b = r.launch(-d, beta_b * d, 0)
            return np.log([g[k] / b[k] for k in ("inward", "sampled")])

        return (ratio(0.0001) - ratio(-0.0001)) / 0.0002

    np.testing.assert_allclose(slope(1, -1), [4 / 3, 2], atol=1e-7)
    # Vanishing volume ratio derivative, with or without volume drift.
    for common in (0, 1):
        np.testing.assert_allclose(slope(common, common), [4 / 3, 0], atol=1e-7)
