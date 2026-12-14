"""Independent checks of age matching, volume, receiver clocks and the periodic control."""

from fractions import Fraction as F
import json
from math import asin, ceil, cos, pi, sin, sqrt

import numpy as np
import pytest
from scipy.integrate import quad

from . import moving_balls as m
from ...runner import check

DATA = json.loads(m.OUT.read_bytes())


def test_inputs_and_ages():
    check(m.read(), DATA)
    assert DATA["measured_expansion"] is None
    assert {p["sender"] for p in DATA["reciprocal_tags"]} == {481, 291}
    for p in DATA["reciprocal_tags"]:
        assert min(p["full_match"]) > 0.418
    # All five live. Matching triples at launch alone fails to imply recurrence.
    (ref, full, other), (a, b) = m.live_prompt.echo.refs.model()
    f = b @ a

    def error(r):
        return np.linalg.norm(f @ r @ f.conj().T - r)

    assert max(error(r) for r in [ref, 0.99 * ref + 0.01 * full, full]) < 1e-12
    assert error(other) > 0.001


def test_growth_floor():
    b = DATA["bounds"]
    assert b["initial_abs_H_over_root_curvature_above"] < sqrt(1 / 0.87313 - 1)
    assert b["continuing_H_times_flat_radius_per_root_beta_above"] < sqrt(
        (0.98 / 0.87313 - 1) * 3 * 0.128
    )
    assert b["redshift_per_root_beta_above"] < sqrt(
        (0.98 / 0.87313 - 1) * (1 - 0.872**3)
    )
    n = DATA["sends"][-1]
    assert 0.197 * sqrt(b["if_comoving_null_beta_below"]) > 9 / n
    assert (
        0.21 * n * sqrt(b["if_fixed_volume_resurvey_and_flat_echo_beta_below"]) / 2.5
        > 0.021
    )
    # A deliberately unstable endpoint invalidates the certified margins.
    with pytest.raises(AssertionError):
        m.certificates(F(".87313"), F(".209"), F(".240"), F(".694"), F(".686"), n)


def test_periodic_clock():
    data = DATA["periodic_control"]
    K, L, e = data["spatial_curvature"], data["flat_radius_ticks"], data["oscillation"]
    # Both areas from the analytic closed-space volume integral.
    a = m.balls.inputs()[0]
    for t, kappa in [(1, K), (0.01, data["weak_curvature"])]:
        angle = asin(sqrt(kappa / (1 + t * a)))
        assert abs(1 - 1.5 * (angle - sin(angle) * cos(angle)) / kappa**1.5) < 1e-12
    assert abs((2 * pi * L * e) ** 2 + K - 100 * data["weak_curvature"]) < 1e-12
    # Independent proper path and test of the null integral over shifted starts.
    length = L * data["angle"] / sqrt(K)
    flight = data["direct_ticks"]
    for start in (0, 1, 8):
        elapsed = quad(lambda t: 1 / (1 + e * sin(2 * pi * t)), start, start + flight)[
            0
        ]
        assert abs(elapsed - length) < 1e-10
        assert ceil(start + flight) - start == 2
    assert (2 * pi * L) ** 2 * e / (1 - e) > K / (1 - e) ** 2
