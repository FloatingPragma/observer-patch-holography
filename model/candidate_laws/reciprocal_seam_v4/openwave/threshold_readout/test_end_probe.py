"""Calibrate the pulse independently and bound the first half-power crossing."""

from itertools import pairwise
import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from ...runner import check
from . import end_probe as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_pulse_and_exterior():
    check(m.read(), DATA)
    links = m.waves.wiring(False)
    for (a, b), path in zip(m.INTER, DATA["return_paths"], strict=True):
        assert (path[0], path[-1]) == (b, a)
        for i, j in pairwise(path):
            assert links[i, j] == links[j, i] > 0
            assert (i, j) not in m.EDGES and (j, i) not in m.EDGES
    # Every lower movement across the guide preserves the same exterior.
    # Compare the complete pulsed first count with an unpulsed one by columns.
    for row in DATA["panels"]:
        s, ix, _, _ = m.guide(links, row["f"])
        base = np.column_stack([s.evolve(1, np.eye(10)[j])[ix] for j in ix])
        for shift in (m.HELD, (12,) * 4, (-1,) * 4):
            paid = m.pulse(s, ix, shift)
            relative = base.conj().T @ paid
            expected = np.exp(-1j * np.r_[0, np.cumsum(shift)][m.CELLS] / 18)
            np.testing.assert_allclose(
                relative, np.diag(expected * relative[0, 0]), rtol=0, atol=4e-14
            )
            assert abs(abs(relative[0, 0]) - 1) < 3e-14


def test_readings_and_controls():
    k = np.arange(13) / 9
    for row in DATA["panels"]:
        profile = row["cell_probabilities"]
        y = 1 - 2 * np.array(row["mode_odd"])
        expected = abs(np.exp(-1j * np.outer(k, np.arange(5))) @ profile) ** 2
        np.testing.assert_allclose(y, expected, atol=5e-14, rtol=0)
        for pair in np.array(row["adjacent_odd"]).T:
            np.testing.assert_allclose(1 - 4 * pair, np.cos(k), atol=7e-14, rtol=0)
        assert max(abs(np.array(row["point_odd"]))) < 1e-25
        np.testing.assert_allclose(
            row["mode_odd"], row["sign_flip_odd"], atol=1e-14, rtol=0
        )
        same, other = row["sweep_odd_vs_launch"]
        assert same < 1e-25 and other > 0.16
        assert abs(row["held_measured_odd"] - row["held_predicted_odd"]) < 1e-13
        if row["f"] == 0:
            assert min(y[:6]) > 0.53 and y[6] < 0.41
        else:
            assert min(y[:12]) > 0.5187 and y[12] < 0.4816
    right, _, left = DATA["panels"]
    np.testing.assert_allclose(
        right["cell_probabilities"], left["cell_probabilities"][::-1], atol=1e-13
    )
    np.testing.assert_allclose(right["mode_odd"], left["mode_odd"], atol=1e-13)
    assert right["held_measured_odd"] - left["held_measured_odd"] > 0.0302


def test_box_control():
    # A repeated schedule only, with ten cells instead of the native five.
    matrix = m.end.stiffness(m.end.boundary(1 / 24), 10)
    profile = (abs(np.linalg.eigh(matrix)[1][:, 0]) ** 2).reshape(10, 2).sum(axis=1)
    y = abs(np.exp(-1j * np.outer(np.arange(4) / 9, np.arange(10))) @ profile) ** 2
    assert min(y[:3]) > 0.70 and y[3] < 0.5


def test_half_power_every_length():
    # Evaluate the wall matrices from scratch, including the conjugated right end.
    iv = MPIntervalContext()
    iv.dps = 40

    def conj(value):
        return iv.mpc(value.real, -value.imag)

    g, d = iv.pi / 4, iv.mpf(51) / 216
    w = iv.sqrt(g * g + d * d)
    b = iv.mpc(iv.cos(w), d * iv.sin(w) / w)
    t = iv.mpc(0, g * iv.sin(w) / w)
    p = abs(t) ** 2
    lft = iv.mpc(iv.cos(g + d), iv.sin(g + d)) - b
    rgt = iv.mpc(iv.cos(g - d), iv.sin(g - d)) - conj(b)
    x, z = p - 2 * (lft * b).real, -lft * t
    y, u = p - 2 * (rgt * conj(b)).real, -conj(rgt * t)
    assert x * p > abs(z) ** 2 and p * y < abs(u) ** 2
    chi = (iv.sqrt((p - y) ** 2 + 4 * abs(u) ** 2) - p - y) / 2
    alpha = p / (p + chi)
    q = alpha**2
    assert iv.mpf(".32290") < q < iv.mpf(".32291")
    # R v = -chi v. Only the remote wall contributes to the residual.
    v, r = -u, p + chi
    sq = abs((x - chi * alpha) * v + z * r) ** 2
    sq += abs(conj(z) * v + (p - chi * alpha) * r) ** 2
    ratio = iv.sqrt(sq / (abs(v) ** 2 + r**2)) / (chi * (1 - alpha))
    for n in (5, 6):
        err = ratio * alpha ** (n - 1) * iv.sqrt((1 - q) / (1 - q**n))
        assert err < iv.mpf(".004802" if n == 5 else ".00273")

        def magnitude(step):
            return (1 - q) / iv.sqrt(
                (1 - q) ** 2 + 4 * q * iv.sin(iv.mpf(step) / 18) ** 2
            )

        low = magnitude(11) - 2 * err
        factor = (1 + q**n) / (1 - q**n)
        if n == 5:
            # Keep the exact remote reflection at the last probe for five cells.
            phase = iv.mpf(12 * n) / 9
            factor = iv.sqrt(1 + q ** (2 * n) - 2 * q**n * iv.cos(phase)) / (1 - q**n)
        high = magnitude(12) * factor + 2 * err
        assert low > 0 and low**2 > iv.mpf(".5050" if n == 5 else ".5109")
        assert high**2 < iv.mpf(".4951" if n == 5 else ".4913")
