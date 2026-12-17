"""Independent checks from port pulses, terminal counts and the free visits."""

import json
from fractions import Fraction as F
from itertools import combinations
from math import sqrt

import numpy as np

from ... import charts
from . import arrival_geometry as ag
from . import arrival_source as arrivals
from . import colour_aperture as ca
from . import filter_ranges as fr
from . import kinematic_bounds as kb
from . import kinematic_inference as ki
from . import kinematic_source as ks
from . import reply_pulse as rp
from .registration import HERE


def saved(stem):
    return json.loads((HERE / (stem + ".json")).read_bytes())


def test_ports_and_polarity():
    b, s, ids, grid, meta = ca.header()
    table = rp.certified(b, ids)
    assert abs(table[:, :, 43] - grid).max() <= 1
    assert grid.min() == 1157
    assert 1157 - ca.ERROR - 1 > ca.THRESHOLD > ca.ERROR
    assert meta["priority"] == [25, 40, 12, 11, 9, 10]
    basis, scale = ca.frame()
    p, q = charts.booked_generators()[:2, :3, :3]
    t = np.trace(p @ q).real
    assert abs(t - (1 + 1 / sqrt(5)) ** 2 / 4) < 1e-12
    assert np.isclose(scale, 2 * sqrt(t * (1 - t))) and scale > 1 / sqrt(2)
    assert np.linalg.norm(np.stack([p, q]) @ basis[:, 2]) < 1e-12
    rng = np.random.default_rng(3764)
    for _ in range(128):
        u = rng.normal(size=2) + 1j * rng.normal(size=2)
        u /= np.linalg.norm(u)
        a = ca.analyzer(u)
        assert np.allclose(a @ a.conj().T, np.eye(2))
        assert abs(abs((a @ u)[0]) - 1) < 1e-12 and abs((a @ u)[1]) < 1e-12
    # Removing all tag rotations on a localized launch gives the same
    # polarization in every contact. Its two responses are proportional.
    amp = ca.free(s, 4, 2, 10)
    assert np.allclose(abs(amp) ** 2 @ np.ones(7), 1)


def test_transfer_exact_and_control():
    # Compute the same propagation as a product of whole seven by seven
    # contact matrices. Changing the private colours leaves it unchanged.
    visits = [[(0, 1), (4, 5)], [(5, 6), (3, 4)], [(2, 3)], [(1, 2)]]
    m = np.eye(7, dtype=complex)
    first, second = ag.calibration(4, 24), ag.calibration(0, 24)
    for n in range(25):
        if n >= 3:
            for a, rec in ((0, second), (4, first)):
                x, y = m[:, a : a + 2].T
                row = np.stack(
                    [
                        abs(x) ** 2,
                        abs(y) ** 2,
                        (x * y.conj()).real,
                        (x * y.conj()).imag,
                    ],
                    axis=1,
                )
                np.testing.assert_allclose(row, rec[n - 3] / 2**n, atol=1e-12, rtol=0)
        for i, j in visits[n % 4]:
            s = np.eye(7)
            s[[i, j]] = s[[j, i]]
            m = ((np.eye(7) + 1j * s) / (1 + 1j)) @ m
    for g in [[3, 5], [2, 6]]:
        assert np.array_equal(first[0, g].sum(axis=0), [3, 3, 0, 1])
        assert np.array_equal(second[0, g].sum(axis=0), [0] * 4)
        assert np.array_equal(second[4, g].sum(axis=0), [16, 16, 0, 16])
    assert np.array_equal(
        first[[1, 2, 7], 4], [[4, 4, 0, -4], [0, 16, 0, 0], [80, 80, -64, -48]]
    )
    # Orthogonal tags erase both interference columns of every local
    # colour-blind reading, while keeping the two diagonal columns.
    _, design = ki.presence(ki.coefficients(), 4)
    assert np.linalg.matrix_rank(design) == 6
    assert np.linalg.matrix_rank(design[:, [0, 3]]) == 2


def test_maximum_common_filter():
    rng = np.random.default_rng(10453)
    for _ in range(53):
        m = rng.normal(size=(2, 2, 2)) + 1j * rng.normal(size=(2, 2, 2))
        k = m @ m.conj().transpose(0, 2, 1)
        a, b = k
        # Independent fidelity formula from singular values of m0* m1.
        f = np.linalg.svd(m[0].conj().T @ m[1], compute_uv=False).sum()
        g = a[1, 1].real * b[1, 1].real
        expected = (a.trace().real * b.trace().real - f * f) / g
        assert abs(fr.squared(fr.positions(k))[0, 1] - expected) < 1e-10

        def read(u, k=k, g=g):
            mat = ca.analyzer(u)
            p, q = np.diagonal(mat @ k @ mat.conj().T, axis1=1, axis2=2).real
            return (sqrt(p[0] * q[1]) - sqrt(p[1] * q[0])) ** 2 / g

        assert abs(read(ca.maximize(a, b)) - expected) < 1e-10
        for axis in ca.PROJECT:
            assert read(axis) <= expected + 1e-10
        assert fr.squared(fr.positions(np.stack([a, a])))[0, 1] == 0


def test_receiver_replay():
    for generator, stem in [
        (ca, "colour_aperture"),
        (arrivals, "arrival_source"),
        (ks, "kinematic_source"),
    ]:
        fresh = generator.run()
        old = saved(stem)
        assert fresh["manifest_sha256"] == old["manifest_sha256"]
        if generator is ca:
            for mode in ("free", "pilot", "sharp"):
                for team, t in zip(
                    fresh[mode]["teams"], old[mode]["teams"], strict=True
                ):
                    assert team["training"] == t["training"]
                    assert team.get("unknown") == t.get("unknown")
                    # A near degeneracy of the two estimated readings
                    # does not require a reproducible singular vector.
                    for a, b in zip(
                        team.get("pairs", []), t.get("pairs", []), strict=True
                    ):
                        assert a[:2] == b[:2]
                        np.testing.assert_allclose(a[2:], b[2:], rtol=0, atol=2)
        elif generator is arrivals:
            assert fresh["observers"] == old["observers"]
        else:
            assert fresh["records"] == old["records"]


def test_fresh_colour_prediction_and_bare_motion():
    actual = fr.run()
    assert actual["simultaneous_risk"] < 5e-12
    for t in actual["pilot"]:
        lo, hi = t["enclosures"]["four_five"]["response_at_optimum"]
        assert 0.88 < lo < 0.933167 < hi < 0.962
        assert lo > 0.683207
        direct = next(
            r[3] for r in t["observed_and_optimal_responses"] if r[:2] == [4, 5]
        )
        assert abs(direct - 0.933167) < 0.001
    for t in actual["free"]:
        assert t["enclosures"]["reference_determinant"][1] < -0.21
        assert t["unknown"]["max_probability_error"] < 0.002
    assert actual["matched"]["held_max"] < 0.0161
    assert actual["matched"]["second_launch_max"] < 0.01
    assert actual["matched"]["velocity_max"] < 0.013
    assert actual["setting_count"] == 390
    assert actual["matched"]["withheld_stops"] == [3, 4, 8, 9, 10]
    np.testing.assert_allclose(
        actual["matched"]["rotation_rows"],
        saved("filter_ranges")["matched"]["rotation_rows"],
        atol=1e-8,
        rtol=0,
    )


def test_one_pair_forward_backward():
    out = ag.run()
    assert max(out["blind_E_max_errors"]) < 0.0015
    assert out["E_held_max"] < 0.0004
    assert out["held_position_error"] < 0.015 and out["held_velocity_error"] < 0.012
    assert out["uncorrected_position_error"] > 2.6
    for t in out["boxes_DF_CG_E"]:
        assert t["reference_determinant"][1] < -0.01
        assert t["blind_heights"][0][1] < t["blind_heights"][1][0]
        assert t["fifth_chance"][0][0] > 0.286 and t["fifth_chance"][1][1] < 0.216
    assert out["simultaneous_risk"] < 4e-12
    np.testing.assert_allclose(
        out["DF_blind"], saved("arrival_geometry")["DF_blind"], rtol=0, atol=1e-8
    )
    # At fixed centre the balanced phase parameter t is the same.
    phase = [complex(v[2]) * v[1] / (2 * (1 - v[0])) for v in arrivals.PANELS[4:]]
    np.testing.assert_allclose(phase, [0.375 + 0.5j] * 2)
    for group in out["blind_E_predictions"]:
        np.testing.assert_allclose(
            np.array(group)[:, 2], [0.3, 0.2], rtol=0, atol=0.001
        )


def test_two_launches_six_observables():
    data = ki.run()
    assert max(data["velocity_discrepancy"]) < 0.004
    assert data["E_held_count"] == 144 and data["G_held_count"] == 198
    assert all(max(row.values()) < 0.0032 for row in data["independent_predictions"])
    for x in data["determinant_enclosures"]:
        assert x["initial"][0] < 0 < x["initial"][1]
        assert x["finish_at_same_start"][0] < 0 < x["finish_at_same_start"][1]
    q = data["independent_E_bound"]
    assert q["risk_all_E_G"] < 5e-12
    assert (
        q["position_determinant"][0] > 0.13 and q["displacement_determinant"][0] > 0.002
    )
    table = ki.coefficients()
    base, design = ki.presence(table, 4)
    ap = ki.aperture(table, 0)
    six = design[np.array(ki.E_WRITES) - 3]
    assert abs(np.linalg.det(six) - 5 / 2**24) < 1e-17
    assert np.linalg.matrix_rank(six) == 6
    for idx in combinations(range(6), 5):
        assert np.linalg.matrix_rank(six[list(idx)]) == 5
    inverse = kb.inverse(six)
    exact = np.vectorize(F, otypes=[object])(six)
    assert np.array_equal(inverse @ exact, np.eye(6))
    assert max(abs(inverse).sum(axis=1)) == F(1317, 8)
    _, cost = kb.best_rows(design, ap)
    assert abs(cost - q["max_absolute_row_sum"]) < 1e-9
    raw = saved("kinematic_source")
    assert kb.bound(raw, base, design, ap) == q
    fits = np.array(
        [[i, t.real, t.imag, j, r.real, r.imag] for (i, t), (j, r) in ks.CASES]
    )
    assert (
        max(
            abs(
                np.array([row["E"] for row in raw["records"]]) / raw["presence_copies"]
                - (base + fits @ design.T)
            ).ravel()
        )
        < 0.0007
    )
    for bank in (0, 1):
        m = ki.aperture(table, bank)
        path = ki.forward(fits, m[[0, 4]])
        np.testing.assert_allclose(ki.infer(path, m), fits, rtol=0, atol=1e-12)
        np.testing.assert_allclose(
            path[:4, 0], np.broadcast_to(path[0, 0], (4, 3)), rtol=0, atol=1e-12
        )
        assert np.linalg.det(path[1:4, 1] - path[0, 1]) > 0.003
    np.testing.assert_allclose(
        data["shared_positions_DF_CG_E"],
        saved("kinematic_inference")["shared_positions_DF_CG_E"],
        rtol=0,
        atol=1e-8,
    )
