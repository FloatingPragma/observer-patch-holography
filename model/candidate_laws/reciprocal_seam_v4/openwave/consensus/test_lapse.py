"""Cross-check the delay comparison without using the delay polynomial as a solver."""

from itertools import combinations
import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.linalg import expm, schur

from ...runner import check
from . import lapse as m

RESULT = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
PANELS = json.loads((m.ROOT / "slice202/long_13952.json").read_bytes())["panels"]


def direct(s):
    eye = np.eye(len(s.words))
    u = np.column_stack([s.evolve(2, v) for v in eye])
    generators = [s._generator(layer) for layer in s.layers]

    def step(t):
        return expm(-1j * t * generators[1]) @ expm(-1j * t * generators[0])

    np.testing.assert_allclose(u, step(1), atol=1e-13, rtol=0)
    a = 1e-5
    deriv = 1j * u.conj().T @ (step(1 + a) - step(1 - a)) / (4 * a)
    t, v = schur(u, output="complex")
    lam = np.diag(t)
    assert min(abs(x - y) for x, y in combinations(lam, 2)) > 1e-3
    d = np.diag(v.conj().T @ deriv @ v)
    return u, (v * d.real) @ v.conj().T, lam, d.real


def test_measurements_and_limits():
    check(m.read(), RESULT)
    assert sum(v["count"] for v in RESULT["groups"].values()) == 164592
    below = []
    for key, r in RESULT["panels"].items():
        if r["below_all_lifts"]:
            below.append(key)
        assert r["any_log_distance_lower"] > 0.12857
        assert (
            abs(r["home_record"] - r["home_from_duration_only"]) - r["home_radius"]
            > 0.0297
        )
        assert len(r["yes"]) == 36 and r["operator_radius"] < 0.000061
        c = r["closure"]
        assert c["minimum_spacing"] > 0.47 and c["least_overlap"] > 0.75
        assert abs(c["home"] - r["home_record"]) < 0.000002
        assert abs(c["sharp_9"] - r["held_sharp_9"]) < 0.000005
        assert c["home_radius"] < 0.0021 and c["sharp_9_radius"] < 0.0124
    assert set(PANELS) - set(below) == {"panel_06", "panel_07"}


def test_derivative_and_per_input_time_average():
    # Rotate the time origin one visit. The same conserved comparison must
    # follow, even though the instantaneous cost changes.
    for k, t in PANELS.items():
        s, _ = m.launch_floor.setup(t)
        w = RESULT["panels"][k]["weights"]
        p, u, _ = m.filtered(s, w)
        op, ref, angles, energies = direct(s)
        np.testing.assert_allclose(p, ref, atol=5e-10, rtol=0)
        np.testing.assert_allclose(u, op, atol=1e-13, rtol=0)
        c, _ = m.closure(s, p, 1e-12)
        np.testing.assert_allclose(c, u, atol=1e-12, rtol=0)
        raw = (np.angle(angles) + 2 * energies) % (2 * pi)
        z = np.sort(raw)
        radius = pi - max(np.diff(np.append(z, z[0] + 2 * pi))) / 2
        assert radius >= RESULT["panels"][k]["any_log_distance_lower"]
        a = expm(-1j * s._generator(s.layers[0]))
        s.layers = s.layers[::-1]
        other = m.filtered(s, w)[0]
        np.testing.assert_allclose(other, a @ p @ a.conj().T, atol=2e-13, rtol=0)


def test_reconstruct_only_from_counts():
    # Neither supplied sweep spectrum nor delay frequencies enter the decoder.
    for key, t in PANELS.items():
        s, _ = m.launch_floor.setup(t)
        row = RESULT["panels"][key]
        data = iter(np.array(row["yes"]) * row["scale"] / RESULT["runs_per_setting"])
        diag = [next(data) for _ in range(6)]
        estimate = np.diag(diag).astype(complex)
        for i, j in combinations(range(6), 2):
            mid = (diag[i] + diag[j]) / 2
            estimate[i, j] = next(data) - mid + 1j * (mid - next(data))
            estimate[j, i] = estimate[i, j].conjugate()
        gate, _ = m.closure(s, estimate, row["operator_radius"])
        actual, conserved, _, _ = direct(s)
        assert np.linalg.norm(estimate - conserved, 2) < row["operator_radius"]
        for n in (1, 9):
            error = np.linalg.norm(
                np.linalg.matrix_power(gate, n) - np.linalg.matrix_power(actual, n), 2
            )
            assert (
                error
                < row["closure"]["home_radius" if n == 1 else "sharp_9_radius"] / 2
            )


def test_signed_meter_needs_full_history_and_branch():
    # A common phase price moves the two moments by the same phase per
    # visit and cannot affect a single home probability.
    s, _ = m.launch_floor.setup(PANELS["panel_00"])
    w = RESULT["panels"]["panel_00"]["weights"]
    p, u, _ = m.filtered(s, w)
    s.electric += 0.17
    moved, _, _ = m.filtered(s, w)
    c, _ = m.closure(s, moved, 1e-12)
    np.testing.assert_allclose(moved - p, 0.17 * np.eye(6), atol=1e-13, rtol=0)
    np.testing.assert_allclose(c, np.exp(-0.34j) * u, atol=2e-13, rtol=0)
    four, order = m.locality.sector(False)
    q, _, d = m.filtered(four, RESULT["two_lowers"]["weights"])
    i, j = order[1], order[4]
    assert abs(d[i, j]) < 1e-13 and abs(q[i, j]) > 0.087
    assert set(m.locality.PAIRS[1]) ^ set(m.locality.PAIRS[4]) == set(range(4))
    assert (
        abs(
            RESULT["two_lowers"]["trials"][0]["price"]
            - RESULT["two_lowers"]["trials"][1]["price"]
        )
        > 0.174
    )


def test_marker_order_and_phase_controls():
    for group in RESULT["markers"].values():
        x, y, z = [t["price"] for t in group["trials"]]
        assert y - max(x, z) > 0.148
    s, idx = m.steady.arm(0)[0]
    p, _, _ = m.filtered(s, RESULT["markers"]["0"]["weights"])
    np.testing.assert_allclose(
        np.diag(p)[idx], 5 / 108 + pi / 2 * np.array([2, 3, 2]) / 7, rtol=0, atol=2e-14
    )
    # Incoherent fair exchange has the same one-step sharp transfer as v4.
    # It mixes the three sites. The mean over late stops forgets the launch.
    a, b = [(np.eye(3) + np.eye(3)[r]) / 2 for r in s.swaps]
    np.testing.assert_allclose(
        np.linalg.matrix_power(b @ a, 32), np.ones((3, 3)) / 3, rtol=0, atol=2e-13
    )
