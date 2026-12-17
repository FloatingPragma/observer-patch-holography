"""Read the AB rotation using one disjoint receiver under the split proposal."""

import json
from math import pi, sqrt

import numpy as np
import pytest
from scipy.linalg import expm_frechet

from . import q_exposure as q


def test_replay_and_conditional_bounds():
    saved = json.loads(q.OUT.read_text())
    assert saved["manifest"] == q.strip.MANIFEST
    assert saved["electric_sd_supplied"] == 3
    b = q.bounds()
    assert b["hop_floor"] > 0.49439 and b["phase_floor"] > 0.06994
    assert b["angle_error"] < 0.000200
    for key, value in b.items():
        assert saved["conditional_bounds"][key] == pytest.approx(value, abs=1e-12)
    means = dict(zip(q.strip.q.NAMES, (-161, -77, 239, 323), strict=True))
    for case, row in zip(q.incident(), saved["nominal"], strict=True):
        name, drive, jump, x, *_ = case
        assert x == q.F(means[name], 162) + drive
        assert abs(x + q.F(jump, 2)) <= 1 + q.F(247, 162)
        now = q.trial(case, order=32)
        assert b["hop_floor"] <= now["hop"] <= 0.5
        assert -np.sign(jump) * now["phase"] >= b["phase_floor"]
        for key, value in now.items():
            if key in ("word", "ab", "drive", "jump"):
                assert row[key] == value
            else:
                np.testing.assert_allclose(row[key], value, atol=1e-12, rtol=0)
        assert now["inferred"] == pytest.approx(pi / 4, abs=1e-13)


def test_field_derivative_without_residence_quadrature():
    # A derivative of the actual translated electric generator. In the
    # parallel representation i U* d_x U = 2 chi (x I + J T).
    for jump in (-4, 4):
        for x in (-20.0, 0.3, 8.0):
            for turn in (-0.71, pi / 4, 5 * pi / 4):
                e = np.diag([x, x + jump])
                h = (e @ e) / 108 + turn * np.array([[1, -1], [-1, 1]])
                u, du = expm_frechet(-1j * h, -1j * e / 54)
                t = (54j * u.conj().T @ du - e[0, 0] * np.eye(2)) / jump
                # Half difference on the +/-i launches is minus Im T_01.
                p = abs(u[1, 0]) ** 2
                assert -2 * turn * t[0, 1].imag == pytest.approx(p, abs=1e-13)


def test_shift_gain_and_phase_controls():
    for case in list(q.incident())[1::3]:
        nominal = q.trial(case)
        for turn in (pi / 4, -0.4, 5 * pi / 4):
            z = q.trial(
                case,
                gain=-1.3,
                bias=4.7,
                electric=1.9,
                magnetic=0.6,
                turn=turn,
                sd=6,
                order=36,
            )
            assert z["inferred"] == pytest.approx(turn, abs=1e-12)
            a, b = z["M_to_10"]
            assert a[0] - a[1] == pytest.approx(b[0] - b[1], abs=1e-13)
        # A kick of pi/J after preparing the phase flips its sign.
        late = q.trial(case, angle=-pi)
        assert late["hop"] == pytest.approx(nominal["hop"], abs=1e-13)
        assert late["inferred"] == pytest.approx(-pi / 4, abs=1e-13)
    with pytest.raises(ValueError):
        q.infer(4, 0, 0, 1 / 9)


def test_sharp_hop_and_sharp_dwell_can_agree():
    # Same two observations from two different turns, even for smooth
    # mixtures of finite-width electric inputs of the same mean.
    target = [1, 1 / 16, 3 / 64]
    for turn, exact in [
        (pi / 4, [1 / 4, 5 / 12, 1 / 3]),
        (pi / 3, [27 / 192, 17 / 192, 148 / 192]),
    ]:
        for sd in (0, 3):
            columns = []
            for omega in (pi / 2, pi, 2 * pi):
                offset = 27 * sqrt(omega**2 - turn**2)
                arms = [
                    q.populations(-2 + sign * offset, 4, turn, sd, order=36)
                    for sign in (-1, 1)
                ]
                p, t = np.mean(arms, axis=0)
                columns.append([1, p[0], t[0]])
                assert turn * (t[1] - t[2]) == pytest.approx(p[0], abs=3e-13)
            mat = np.array(columns).T
            fit = np.linalg.solve(mat, target)
            assert min(fit) > 0.07
            np.testing.assert_allclose(mat @ fit, target, rtol=0, atol=1e-13)
            if sd == 0:
                np.testing.assert_allclose(fit, exact, rtol=0, atol=1e-12)


def test_transfer_between_records_needs_an_equal_rate_assumption():
    case = next(q.incident())
    common = q.trial(case, turn=pi / 8, electric=0.5, magnetic=0.5)
    slower_exchange = q.trial(case, turn=pi / 8)
    equal_product = q.trial(case, turn=pi / 8, electric=1, magnetic=0.25)
    assert common["inferred"] == pytest.approx(slower_exchange["inferred"], abs=1e-13)
    assert common["calibration"] == pytest.approx(
        slower_exchange["calibration"] / 4, abs=1e-13
    )
    assert common["calibration"] == pytest.approx(
        equal_product["calibration"], abs=1e-13
    )
    # The two inferred scales need not fix the sharp hop itself.
    assert abs(common["hop"] - equal_product["hop"]) > 1e-5
