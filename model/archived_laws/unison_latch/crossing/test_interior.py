"""Independent endpoint, Einstein equation and light-return checks."""

import json
from math import acos, asin, cos, sin, sqrt

import mpmath as mp
import pytest
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

from . import interior


def test_clock_bounds_and_flat_control():
    actual = interior.report()
    old = json.loads(interior.OUTPUT.read_text())
    assert old["inputs_sha256"] == actual["inputs_sha256"]
    assert actual["duration_intervals"] == old["duration_intervals"]
    ruler = json.loads((interior.HERE / "ruler.json").read_text())
    read = json.loads((interior.HERE / "read.json").read_text())
    lo, hi = actual["compactness_floor_range"]
    optical = actual["compactness_floor_no_hands"]
    assert [lo, hi] == pytest.approx(old["compactness_floor_range"], abs=1e-11, rel=0)
    assert optical == pytest.approx(old["compactness_floor_no_hands"], abs=1e-11, rel=0)
    assert read["conditional_compactness"] < optical < 0.98 < lo < hi
    mean = sum(v[0] for v in read["durations"].values()) / 2
    peak2 = mean**2 + ruler["lower"]["chord"] ** 2
    assert 1 - 1 / peak2 == pytest.approx(
        read["conditional_compactness"], abs=1e-12, rel=0
    )
    assert sqrt(1 - mean**2) == pytest.approx(
        read["unit_lapse_max_chord"], abs=1e-12, rel=0
    )
    assert interior.threshold(ruler["lower"], [0, 0]) > 0.97544
    assert interior.threshold({"radius": 1, "chord": 0.7}, [0.5, 0.5]) == 0
    for before, after in zip(
        old["unit_duration_examples"], actual["unit_duration_examples"], strict=True
    ):
        for name in before:
            assert after[name] == pytest.approx(before[name], rel=0, abs=1e-10)

    # Independently invert the hyperboloid inner product at each box corner.
    # Keep the unequal durations separate, without setting either wall offset.
    with mp.workdps(50):
        for edge, index, C in (
            ("lower", 0, lo),
            ("upper", 1, hi),
            ("lower", 0, optical),
        ):
            R = mp.mpf(ruler[edge]["radius"])
            durations = [read["durations"][a][index] for a in ("8", "18")]
            if C == optical:
                durations = [0, 0]

            def total(c):
                H = mp.sqrt(c) / R
                return (
                    mp.sqrt(1 - c)
                    / H
                    * sum(
                        mp.acosh((mp.cosh(H * d) - c * mp.sqrt(5) / 3) / (1 - c))
                        for d in durations
                    )
                )

            assert total(mp.mpf(C) - mp.mpf("1e-10")) > 2
            assert total(mp.mpf(C) + mp.mpf("1e-10")) < 2


@pytest.mark.parametrize("index", [0, 1])
def test_geodesics_and_predictions(index):
    # Reconstruct the metric from compactness and wall pressure alone.
    row = json.loads(interior.OUTPUT.read_text())["unit_duration_examples"][index]
    R = json.loads((interior.HERE / "ruler.json").read_text())["lengths_per_period"][
        "radius"
    ]
    H = sqrt(row["compactness"]) / R
    wall = asin(H * R)
    A = 1.5 * (1 + row["wall_pressure_over_density"])
    B = (1 - A) / cos(wall)
    theta = acos(sqrt(5) / 3)
    predicted = row["predicted"]

    def lapse(chi):
        return A + B * cos(chi)

    assert lapse(0) == pytest.approx(predicted["centre_ticks_per_wall_tick"], abs=1e-10)
    diameter = 2 * quad(lambda c: 1 / (H * lapse(c)), 0, wall)[0]
    assert diameter == pytest.approx(predicted["antipodal_null"], abs=1e-10, rel=0)

    def integrate(turn, J, mass2):
        # Evolve the second-order radial equation from rest at the midpoint.
        E = lapse(turn) * sqrt(mass2 + (J * H / sin(turn)) ** 2)

        def dynamics(_, y):
            chi, speed, _, _ = y
            N = lapse(chi)
            accel = H**2 * B * sin(chi) * E**2 / N**3
            accel += H**4 * J**2 * cos(chi) / sin(chi) ** 3
            return [speed, accel, E / N**2, J * H**2 / sin(chi) ** 2]

        def arrival(_, y):
            return y[0] - wall

        arrival.terminal = True
        sol = solve_ivp(
            dynamics,
            (0, 3),
            [turn, 0, 0, 0],
            events=arrival,
            method="DOP853",
            rtol=1e-12,
            atol=1e-13,
        )
        assert sol.status == 1
        return 2 * sol.t[-1], 2 * sol.y[2, -1], 2 * sol.y[3, -1]

    passage = integrate(asin(H * row["turning_radius"]), row["angular_momentum"], 1)
    assert passage == pytest.approx([1, 1, theta], abs=1e-10, rel=0)
    # Shoot a null ray to the same bearing without using the optical formula.
    turn = brentq(lambda c: integrate(c, 1, 0)[2] - theta, 0.6 * wall, 0.99 * wall)
    echo = 2 * integrate(turn, 1, 0)[1]
    assert echo == pytest.approx(predicted["echo_8_18_8"], rel=0, abs=1e-10)
    assert (echo < 1.81) == (index == 0)


def test_isotropic_pressure_and_regularity():
    R = json.loads((interior.HERE / "ruler.json").read_text())["lengths_per_period"][
        "radius"
    ]
    for row in json.loads(interior.OUTPUT.read_text())["unit_duration_examples"]:
        H, A, B, wall = interior.profile(R, row["k"], row["q"])
        assert 0 < H * R < 1 and A + B * cos(wall) == pytest.approx(1)
        with mp.workdps(35):

            def f(r):
                return 1 - (H * r) ** 2

            def n(r):
                return A + B * mp.sqrt(f(r))

            for r in map(mp.mpf, ("0.01", "1", R)):
                df, dn, ddn = mp.diff(f, r), mp.diff(n, r), mp.diff(n, r, 2)
                rho = (1 - f(r)) / r**2 - df / r
                pr = 2 * f(r) * dn / (r * n(r)) + (f(r) - 1) / r**2
                pt = f(r) * (ddn + dn / r) / n(r) + df * (dn / n(r) + 1 / r) / 2
                assert abs(rho - 3 * H**2) < 1e-14
                assert abs(pr - pt) < 1e-24
                assert abs((rho + pr) / rho - 2 * A / (3 * n(r))) < 1e-24
    with pytest.raises(ValueError, match="areal radius"):
        interior.profile(2.03, 3.9, 0.2)
