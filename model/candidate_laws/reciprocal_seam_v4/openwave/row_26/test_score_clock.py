"""Exact dyadic identities and independent replay of a local coincidence."""

import json
import numpy as np
from . import score_clock as m
from .score_envelope import upper_bounds


def test_exact_action_on_inventory():
    # Integer real and imaginary parts. Operate only with sums, differences and i.
    u, x, y = m.launches()
    v = np.stack([u, x, y], axis=1).astype(complex)
    assert np.array_equal(v.T @ v, np.diag([20, 10, 10]))

    def twice_p(v, j):
        return v - v.reshape((3,) * 5 + (-1,)).swapaxes(j, j + 1).reshape(v.shape)

    def twice_turn(v, j, adj=False):
        return 2 * v - (1 - 1j if adj else 1 + 1j) * twice_p(v, j)

    flight = v
    for k in [0, 2, 1, 3]:
        flight = twice_turn(flight, k)
    assert np.array_equal(flight, 16 * v * [1, -1, -1])

    score8 = 8 * (twice_p(v, 0) + twice_p(v, 3))
    for a, b in [(0, 1), (2, 1), (2, 3)]:
        score8 += 4 * twice_p(v, a) + 2 * twice_turn(
            twice_p(twice_turn(v, a), b), a, True
        )
    assert np.array_equal(score8, 8 * v @ np.array([[0, 0, 0], [0, 7, 1], [0, 1, 6]]))
    for j in (0, 1):
        assert np.array_equal(twice_p(v, j) + twice_p(v, j + 2), 2 * v * [0, 1, 1])


def test_measured_slope_and_coincidence():
    data = m.read()
    assert data == json.loads(m.OUT.read_bytes())
    assert data["chart"]["holders"] == [291, 290, 481, 483, 480]
    assert data["stress"] is None and data["proper_time"] is None
    rows = data["trials"]
    for key, counts in [("fringe", [0, 1, 2, 1, 0]), ("reverse", [2, 1, 0, 1, 2])]:
        assert np.allclose(
            [r["coincidence"] / m.UNIT for r in rows[key]],
            np.array(counts) / 15,
            rtol=0,
            atol=1e-10,
        )
    assert np.max(abs(np.array(data["dephased"]) / m.UNIT - 1 / 15)) < 1e-10
    s = m.r.f.st.src.o.patch.prepare()[0]
    for name, q in {
        "even": 0,
        "x": 7,
        "y": 6,
        "sum": 7.5,
        "fringe": 7 / 3,
        "reverse": 7 / 3,
    }.items():
        for i, row in enumerate(rows[name]):
            if i % 2:
                assert row["shell"] is None and row["odds"] is None
                continue
            assert (
                abs(np.array(row["odds"]) @ [2, 1, 2, 1, 2, 1, 2, 2] / m.UNIT - q)
                < 1e-9
            )
            change = (row["shell"] - rows["even"][i]["shell"]) / m.UNIT
            assert abs(change - 3 * s * q / 19) < 1e-10


def test_finite_gain_bound():
    from scipy.linalg import expm

    small, large = upper_bounds()
    assert 0.12124221 < small < 0.121243 and 0.13288691 < large < 0.132888
    h = np.array([[7, 1], [1, 6]])
    for a in (0.42980987, 2.89021660, -2.89021660):
        z = expm(-1j * a * h)[0, 0]
        assert abs(1 - z) ** 2 / 30 < (small if abs(a) < 0.8 else large)
