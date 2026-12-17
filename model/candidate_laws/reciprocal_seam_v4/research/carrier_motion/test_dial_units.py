from fractions import Fraction
from math import pi

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from . import dial_space as b
from . import dial_units as u


def test_registered_current_and_units():
    result = u.compare()
    saved = b.load("dial_units")
    assert result["source"] == saved["source"]
    assert result["field_work"] == saved["field_work"]
    assert result["transport"]["inputs_sha256"] == saved["transport"]["inputs_sha256"]
    np.testing.assert_allclose(
        result["transport"]["interval"],
        saved["transport"]["interval"],
        atol=1e-13,
        rtol=0,
    )
    curr = result["transport"]
    assert curr["interval"][0] < 2 < curr["interval"][1]
    assert all(0.485 < x["weakened_ratio"] < 0.486 for x in curr["channels"])
    ext = result["external"]
    assert ext["impedance_ohm"] * ext[
        "conductance_quantum_siemens"
    ] / 4 == pytest.approx(ext["alpha"], rel=2e-10)
    assert (
        result["bound_all_waits"]
        == 1 / 12
        < ext["required_phase_interval_if_using_count_bounds_and_central_alpha"][0]
    )
    assert result["largest_measured_ratio"] == pytest.approx(0.04660112787685)
    times = result["timing_control"]
    assert abs(times["early"] / (4 * pi * ext["alpha"]) - 1) < 0.00023
    assert times["early"] - times["centred"] == pytest.approx(1 / 12)
    assert abs(times["centred"]) < 0.009 and times["late"] < 0


def test_two_echo_samples_equal_the_full_difference_energy():
    _, C, A, modes, _ = u.d.window()
    C = csr_matrix(C, dtype=float)
    mesh = b.load("dial_window")
    names = mesh["sites"]
    pairs = {key: nbrs for key, *nbrs in mesh["rows"]}
    costs = u.work()[1]
    start = np.zeros((C.shape[0], len(costs)))
    for j, key in enumerate(costs):
        i, k = map(u.d.NAMES.index, key)
        edge, sign = modes[3 * i + pairs[names[i]].index(names[k])]
        start[edge, j] = sign
    x = start.copy()
    field = np.zeros((len(A), len(costs)))
    area = np.asarray(A)[:, None]
    for n in range(12):
        field -= C.T @ x / (3 * area)
        x += C @ field / 3

        def norm(e, field=field):
            return (e**2 - e * (C @ field) / 3).sum(0) + (area * field**2).sum(0)

        np.testing.assert_allclose(norm(x), 1, rtol=0, atol=4e-15)
        np.testing.assert_allclose(
            norm(x - start) / 2,
            [float(Fraction(rows[n])) for rows in costs.values()],
            rtol=0,
            atol=4e-15,
        )


def test_opposed_traces_with_unequal_gains_and_open_load():
    g, h = 2 + 4j, -3 + 2j
    for load in (0, 0.5, 1):
        z = 4 * load * b.load("dial_units")["external"]["alpha"]
        # Solve for reflection and transmission with an incident amplitude of one.
        R, T = np.linalg.solve([[1, -1], [1, 1 + z]], [-1, 1])
        A, B = 0.13 + 0.4j, 9 - 0.7j
        outcome = u.travelling_ratio((A * g * R, A * h * T), (B * h * R, B * g * T))
        assert outcome == pytest.approx((z / 2) ** 2, abs=1e-15)
    with pytest.raises(ValueError):
        u.travelling_ratio((1, 0), (1, 1))


def test_switching_two_channels_rejects_fixed_mismatch_and_leakage():
    # In units of vacuum admittance the two end admittances multiply
    # to one. Solve current and voltage continuity in both directions.
    ext = b.load("dial_units")["external"]
    f = ext["four_switch_settings"]
    alpha = ext["alpha"]
    y1, y2 = [2 * alpha * beta for beta in f["full_beta"]]
    a, b_gain = 0.27 - 2j, -0.2 + 0.48j
    for left, offset in [(1, 0), (0.5, 0.2 + 0.3j), (1.3, 0.04 - 0.6j)]:
        right = 1 / left

        def receive(load, left=left, right=right):
            traces = []
            for L, R, u1, u2 in [(left, right, a, b_gain), (right, left, b_gain, a)]:
                r, t = np.linalg.solve([[1, -1], [L, R + load]], [-1, L])
                traces.append((r * u1, t * u2))
            return traces

        observed = {
            name: receive(offset + y1 * int(name[0]) + y2 * int(name[1]))
            for name in ["00", "01", "10", "11"]
        }
        predicted = f["target_mixed_difference"]
        assert abs(u.crossed(observed) - predicted) < 1e-15
        assert (
            f["interval_at_central_alpha"][0]
            < predicted
            < f["interval_at_central_alpha"][1]
        )
        # Leave bank two disconnected, then let its opening change the
        # background only on the double connection. These controls differ.
        disconnected = {key: observed[key[0] + "0"] for key in observed}
        assert abs(u.crossed(disconnected)) < 1e-15
        observed["11"] = receive(offset + y1 + 1.25 * y2)
        assert abs(u.crossed(observed) - predicted) > 1e-5


def test_area_reference_against_independently_rounded_nist_lengths():
    # CODATA 2022, Planck length and electron reduced Compton wavelength.
    x = u.compare()["external"]["gravity"]
    assert x["G_m_e_squared_over_hbar_c"] == pytest.approx(
        (1.616255e-35 / 3.8615926744e-13) ** 2, rel=2e-6, abs=0
    )
    assert x["area_per_bit_in_reduced_electron_compton_squares"] == pytest.approx(
        4.85705e-45, rel=2e-6, abs=0
    )


def test_one_external_scale():
    x = b.load("dial_units")["external"]
    assert x["c_m_per_s"] == 299792458
    r = x["equivalent_ratios"]
    assert r["velocity"] == x["atomic_unit_of_velocity_m_per_s"] / x["c_m_per_s"]
    assert r["length"] == x["electron_reduced_compton_m"] / x["bohr_radius_m"]
    assert r["electrical"] == x["impedance_ohm"] * x["conductance_quantum_siemens"] / 4
    assert all(abs(v - x["alpha"]) < x["standard_uncertainty"] for v in r.values())
