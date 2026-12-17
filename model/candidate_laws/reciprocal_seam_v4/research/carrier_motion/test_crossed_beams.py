"""Independent optical propagation, launch controls and discrete modular tests."""

import numpy as np
from scipy.integrate import solve_ivp

from . import crossed_beams as c
from . import modular_writes as mw
from .test_motion import same, saved


def test_records_and_controls():
    same(c.make(), saved("crossed_beams"))
    writes = mw.make()
    same(writes, saved("modular_writes"))
    for row in writes["panels"].values():
        r = row["detectors"]
        assert len(r["sixth"]["held_ratios"]) == 27
        assert r["sixth"]["worst_relative_error"] < 0.001182
        assert r["sixth"]["relative_gain_error"] < 0.00000172
        assert r["immediate"]["worst_relative_error"] > 0.112
        assert r["constant"]["worst_relative_error"] > 2.4


def test_commuting_scales_force_translations_and_leave_a_period():
    y = np.array([0.1, -0.1, 0.2])
    b = np.array([-0.1, 0.05, 0])
    d = np.array([0.15, 0, 0.1])
    r, q = 1.3, 1.7

    def move(a, base, x):
        return a * (x + base) - base

    for n in range(12):
        s = r**n
        z = (r - 1) * (q - 1) * (b - d) / (r * q * s)
        np.testing.assert_allclose(
            move(r, b, move(q, d, move(s, b, y + z))),
            move(q, d, move(r, b, move(s, b, y))),
            atol=1e-13,
        )

    def H(t):
        return t * (1 + 0.01 * np.sin(2 * np.pi * np.log(t) / np.log(r)))

    u = np.geomspace(1, 17, 1024)
    assert max(abs(H(r * u) - r * H(u))) < 1e-12
    assert max(abs(H(q * u) - q * H(u))) > 0.01
    assert (
        min(np.diff(np.diff(H(u)) / np.diff(u)))
        < 0
        < max(np.diff(np.diff(H(u)) / np.diff(u)))
    )


def propagate(ts, sign, eps):
    # Two columns. Vary launch offset, derivative and trace-free tidal
    # field independently. The endpoints can slide to first order.
    def jacobi(l, v):
        t = -1 / l
        shear = np.array([[np.cos(l), np.sin(l)], [np.sin(l), -np.cos(l)]]) * 0.03
        tide = eps * ((1 - sign) ** 2 * t**6 * np.eye(2) / 2 + shear)
        d, b = v.reshape(2, 2, 2)
        return np.stack([b, -tide @ d]).ravel()

    init = np.stack(
        [np.eye(2) * (1 + eps * ts[0] ** 2), eps * np.eye(2) * sign * ts[0]]
    )
    times = -1 / ts + eps * np.arange(3) * 0.06
    sol = solve_ivp(
        jacobi,
        (times[0], times[-1]),
        init.ravel(),
        method="DOP853",
        t_eval=times,
        rtol=3e-13,
        atol=2e-15,
    )
    assert sol.success
    return np.log(np.linalg.det(sol.y.T[:, :4].reshape(3, 2, 2)))


def test_jacobi_matrix():
    rec = saved("crossed_beams")
    t = np.array(rec["times"])

    def readout(eps):
        a = np.stack([propagate(col, 1, eps) for col in t.T], axis=1)
        b = np.stack([propagate(row, -1, eps) for row in t])
        return c.combination(t, a, b)

    def derivative(e):
        return (readout(e) - readout(-e)) / (2 * e)

    b = (4 * derivative(0.0005) - derivative(0.001)) / 3
    assert abs(b - rec["predicted_contrast"]) < 4e-10
    assert abs(b / rec["volume_difference"] - 3 / 64) < 5e-8
    # Vary grid scale and tilt the centre. Values per coupling.
    for f in [1 / 9, 1 / 16, 1 / 24]:
        a = 0.47
        t, _ = c.grid(a, a * f)
        g = np.stack([c.parallel(v, lambda u: 4 * u * u) for v in t])
        assert abs(c.combination(t, 0, g) - 24 * (a * f) ** 4) < 1e-14


def test_minimal_crossing():
    # Each shared endpoint has a common unknown area gain. Eliminate
    # these first, then require offset and affine drift on all six rays.
    t = np.array(saved("crossed_beams")["times"])
    eye = np.eye(9).reshape(3, 3, 9)
    rows = []
    for f in [np.ones_like(t), 1 / t]:
        for axis in [0, 1]:
            rows.extend((eye * f[:, :, None]).sum(axis=axis))
    m = np.array(rows)
    assert np.linalg.matrix_rank(m) == 8
    assert np.max(abs(m @ np.array(saved("crossed_beams")["weights"]).ravel())) < 1e-13
    for i in range(9):
        assert np.linalg.matrix_rank(np.delete(m, i, axis=1)) == 8
