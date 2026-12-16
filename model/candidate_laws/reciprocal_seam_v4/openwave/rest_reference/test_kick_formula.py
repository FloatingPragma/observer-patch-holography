"""An independent four-seat calculation of 1235's immediate kick response."""

from math import copysign, cos, hypot, pi, sin, sqrt

import numpy as np

from . import directional_kick as kick


def formula(f, branch):
    """After a common phase the first pair gate has diagonal C ± ih and hop iS."""
    g, d = pi / 4, (2 * f + 3) / 72
    w = hypot(g, d)
    c, h, s = cos(w), d * sin(w) / w, g * sin(w) / w
    big_h = hypot(c, s)
    t = branch * s**2 * abs(h) / big_h
    sigma = copysign(1, t * h)
    # (a,b) has eigenvalue -sigma H for [[C,S],[S,-C]]. In units of
    # twice the eight-seat amplitude, r=-sigma H+ih, middle inputs are
    # (i r b,-r a) and right output -r²a. Up to common phases their input
    # derivatives in x,y,z are (0,iS b), (0,-i r a), (-S a,0).
    # Differentiate right gain with ab=-sigma S/(2H), 2a²=1-sigma C/H.
    a = sqrt((1 - sigma * c / big_h) / 2)
    b = -sigma * s / (2 * big_h * a)
    mat = np.eye(3)
    mat[1, 0] = -2 * big_h * (big_h + sigma * c)
    mat[1, 2] = -2 * big_h * (big_h - sigma * c)
    gate = np.array([[c + 1j * h, 1j * s], [1j * s, c - 1j * h]])
    return t * mat, np.array([a, -1j * b, -a, 1j * b]) / sqrt(2), gate


def cropped_current(v, gate, theta, q):
    # Remove seats 0,1,6,7 entirely. The two outside cuts fire first.
    # At the middle cut the second visit sees only these four inputs.
    # Endpoint wait phases after that first visit cannot affect any cut.
    xyz = np.array([[0, 1, 0], [0, 1, -1], [0, 2, -1], [-1, 2, -1]])
    start = v * np.exp(1j * theta * (xyz @ q))
    end = np.kron(np.eye(2), gate) @ start
    end[1:3] = gate[::-1, ::-1] @ end[1:3]
    # Two cells in this normalized trial replace four in the full trial.
    return 2 * np.cumsum(abs(start) ** 2 - abs(end) ** 2)[:3]


def test_response_reversal_and_local_support():
    report = kick.report()
    panels = {p["f"]: p for p in report["panels"]}
    assert set(panels) == {-3, -2, -1, 0}
    steps = np.array([[0, 0, -1], [0, 1, 0], [-1, 0, 0]])
    np.testing.assert_array_equal(np.diff(report["slots"][2:6], axis=0), steps)
    for f, panel in panels.items():
        for i, run in enumerate(panel["branches"]):
            expected, v, gate = formula(f, (-1) ** i)
            actual = np.array(run["response"])
            np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-11)
            t = expected[0, 0]
            shear = actual / t - np.eye(3)
            np.testing.assert_allclose(shear @ shear, 0, rtol=0, atol=3e-8)
            assert abs(np.linalg.det(actual) / t**3 - 1) < 2e-8
            assert abs(actual[1, 0] - actual[0, 1]) > 0.0036
            mirror = panels[-3 - f]["branches"][i]["response"]
            np.testing.assert_allclose(mirror, actual[::-1, ::-1], atol=2e-11, rtol=0)
            for trial in run["axes"] + run["controls"] + [run["quarter_turn"]]:
                q = np.array(trial["kick"])
                for obs in trial["stops"]:
                    local = cropped_current(v, gate, obs["sign"] * trial["angle"], q)
                    np.testing.assert_allclose(
                        local, obs["current"], rtol=0, atol=2e-11
                    )
                # The central phases take just two adjacent values, so
                # the normalized odd difference is the derivative exactly.
                np.testing.assert_allclose(
                    steps.T @ trial["odd"], expected @ q, rtol=0, atol=2e-11
                )
