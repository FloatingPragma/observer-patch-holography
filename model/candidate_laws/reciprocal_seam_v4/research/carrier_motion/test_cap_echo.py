"""Check the independent reader, the rate ambiguity and the angular inversion."""

from math import sqrt

import numpy as np
from scipy.integrate import quad

from . import bearings, cap_echo
from .test_motion import same, saved


def test_radial_echo_and_lapse_control():
    record = cap_echo.report()
    same(record, saved("capecho"))
    for r in record["predictions"]:
        assert r["measured_echo"] is None
        x = r["radius_from_share"]
        for a, label in [(0, "echo_from_share"), (1, "rival_from_share")]:
            t, _ = quad(lambda v, a=a: 2 * (1 + a * v * v) / (1 - v * v), 0, x)
            assert abs(t - r[label]) < 1e-10
        assert r["rival_from_share"] > r["echo_from_share"]
    assert abs(record["half_screen"][1] - record["half_screen"][0]) > 0.34


def test_two_way_echo_with_a_different_local_clock():
    # Static worldlines embedded in the unit de Sitter hyperboloid.
    # Null separation means ambient Lorentz product one.
    direction = np.vstack((np.eye(3), [1, 2, 3], [-3, 1, 1]))
    direction /= np.linalg.norm(direction, axis=1)[:, None]
    radii = np.arange(1, 6) / 6
    rates = np.sqrt(1 - radii**2)
    outgoing = np.column_stack((rates, radii[:, None] * direction))
    times = np.empty((5, 5))
    gram = np.empty((5, 5))
    for i, q in enumerate(rates):
        for j, p in enumerate(rates):
            a = outgoing[i, 1:] @ outgoing[j, 1:]
            t = np.arccosh(max(1.0, (1 - a) / (outgoing[i, 0] * outgoing[j, 0])))
            times[i, j] = 2 * q * t
            gram[i, j] = cap_echo.bearing(q, p, times[i, j])
    np.testing.assert_allclose(gram, direction @ direction.T, atol=1e-13)
    inv = np.linalg.inv(gram[:3, :3])
    assert abs(gram[3, :3] @ inv @ gram[:3, 4] - gram[3, 4]) < 1e-12
    assert np.linalg.matrix_rank(gram, tol=1e-10) == 3
    assert abs(times[1, 4] - times[4, 1]) > 0.1
    # Pretending all clocks run at the rate of the centre fails.
    assert abs(cap_echo.bearing(rates[4], rates[1], times[1, 4]) - gram[4, 1]) > 0.1


def test_opposite_ranges():
    r = bearings.trial()
    same(r, saved("bearings"))
    assert r["held_out"] == 11774
    assert r["max_frame_error"] < 1e-9


def test_directional_unit_control():
    c = sqrt(3) / 2
    n = np.array(
        [[0, 1, 0], [0, 0, 1], [c, 0.5, 0], [c, -0.5, 0], [c, 0, 0.5], [c, 0, -0.5]]
    )
    # Same projected displacements but different distances in the two fits.
    x = np.array([0, 1.0, 1.0])
    h = np.eye(3)
    h[1, 2] = h[2, 1] = 0.5
    l = np.linalg.cholesky(h)
    np.testing.assert_allclose(np.linalg.norm(n @ l, axis=1), 1)
    np.testing.assert_allclose((n @ l) @ np.linalg.solve(l, x), n @ x)
    assert abs(np.linalg.norm(np.linalg.solve(l, x)) - np.linalg.norm(x)) > 0.2
    assert abs(np.linalg.norm((x / sqrt(2)) @ l) - 1) > 0.2
