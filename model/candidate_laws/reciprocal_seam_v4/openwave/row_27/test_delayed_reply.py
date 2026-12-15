"""Check the late choice, timing envelope and its boundary independently."""

from fractions import Fraction as F
import json

import numpy as np
import pytest

from . import delayed_reply as a


def test_private_replies_and_closed_form():
    data = a.report()
    assert json.loads(a.OUT.read_bytes()) == json.loads(json.dumps(data, default=str))
    assert len(data["trials"]) == 9
    for row in data["trials"]:
        phase = row["phase"]
        d = F(row["k"] - 2, 6)
        u = d * phase
        z = d + 2 * u
        assert row["relay"] == dict(
            H6_G7=F(1, 9),
            D6_D11=[F(1, 24) - u / 16, F(1, 16) + 11 * z / 2048],
            D6_D11_scrambled=[0, F(1, 24) + 5 * z / 1024],
        )
        assert row["observed"] == dict(
            F1=(2 + 3 * u) / 12,
            F2=F(1, 6),
            B1=(1024 - 93 * z) / 36864,
            B2=(16384 + 197 * z) / 589824,
            C1=(2048 - 248 * phase + 4932 * u - 1023 * z) / 147456,
            C2=(110592 + 9545 * z) / 9437184,
        )
    assert data["after_contact_control_k2_phase1"] == dict(
        F1=F(1, 6), F2=F(1, 6), B1=0, B2=0, C1=0, C2=0
    )


def test_local_boundary_at_gh():
    # G may carry an arbitrary operator, even a block of a correlated input.
    # H reset to Y minus blank *after* GH leaves no block in G. Before
    # GH the map on blocks has nonzero output on the uniform input.
    swap = np.eye(9).reshape(3, 3, 3, 3).swapaxes(0, 1).reshape(9, 9)
    u = (np.eye(9) + 1j * swap) / (1 + 1j)
    blank = np.eye(3) / 3
    tag = np.diag([1, 0, 0]) - blank

    def marginal(op):
        return op.reshape(3, 3, 3, 3).trace(axis1=1, axis2=3)

    for x in np.eye(9).reshape(9, 3, 3):
        prior = u @ np.kron(x, blank) @ u.conj().T
        late = np.kron(marginal(prior), tag)
        assert np.max(np.abs(marginal(late))) < 1e-14
    early = u @ np.kron(blank, tag) @ u.conj().T
    assert np.max(np.abs(marginal(early) - tag / 2)) < 1e-14


def test_independent_path_lower_limits():
    # Every D-to-H crossing needs DG then GH. The reverse order needs
    # GH then the next DG. The other edges are on branches of the tree.
    for s in range(5):
        dg = s + 1 + (-s) % 5
        gh = s + 1 + (1 - s) % 5
        assert a.latencies("D", "H")[s] == dg + 1 - s
        assert a.latencies("H", "D")[s] == gh + 4 - s
    assert min(a.latencies("D", "H")) + F(3, 2) == F(7, 2)
    assert min(a.latencies("H", "D")) - F(3, 2) == F(7, 2)


def test_clock_offset_and_rate():
    for alpha in (F(1, 4), F(7, 8), F(1), F(9, 8), F(3, 2)):
        f, r = a.slacks(alpha, F(4, 3))
        # Dual certificate uses only three legs.
        assert (f[0] + 4 * f[1]) / 5 + r[0] == 7
        expected = min(11 - 4 * alpha, 16 - 9 * alpha, 6 + alpha) / 2
        assert a.ceiling(alpha) == expected <= F(7, 2)
        # Choose the offset that actually realizes this upper bound.
        f, r = a.slacks(alpha, 0)
        f, r = a.slacks(alpha, (min(r) - min(f)) / 2)
        assert min(f) == min(r) == expected
    assert a.slacks(1, F(3, 2)) == ([F(7, 2)] * 2, [F(7, 2)] * 2)
    # A single exchange is compatible with L=5 at this slower rate.
    f, r = a.slacks(F(1, 4), F(9, 2))
    assert f[0] == r[0] == 5 and f[1] < 5
    with pytest.raises(ValueError):
        a.slacks(0, 0)


def test_relay_interpolation():
    # H and G match only within their respective families, offsets arbitrary.
    for a_h, a_g in ((1, 1), (F(11, 10), F(9, 10)), (F(7, 8), F(11, 9))):
        h2, h7, h6 = (a_h * i + F(1, 5) for i in (2, 7, 6))
        g5, g10, g7 = (a_g * i - F(2, 5) for i in (5, 10, 7))
        assert (h2 + 4 * (h7 - 5)) / 5 + (g7 - h6) + (
            3 * (6 - g5) + 2 * (11 - g10)
        ) / 5 == 4
    # In the equal-rate, zero-offset case every required leg is at equality.
    assert a.slacks(1, 0)[0] == [2, 2]
    assert 7 - 6 == 6 - 5 == 11 - 10 == 1
