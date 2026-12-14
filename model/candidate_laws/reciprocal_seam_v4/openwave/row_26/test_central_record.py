"""Replay the two source preparations and the independent terminal comparison."""

from fractions import Fraction as R
from itertools import pairwise, product
import json
import numpy as np

from ...dynamics import Sector
from ..row_27 import echo_depth
from . import central_record as c
from . import six_radii as s

DATA = json.loads(c.OUT.read_bytes())


def native(edges, field, start):
    path = list(s.PATH)
    sector = Sector(
        edges,
        {i: 1 + int(i == path[start]) for i in set(sum((list(e) for e in edges), []))},
        field,
    )
    idx = [path.index(sector.owners[word.index(2)]) for word in sector.words]
    gate = np.column_stack(
        [sector.evolve(len(sector.layers), x) for x in np.eye(len(idx))]
    )
    out = np.eye(6, dtype=complex)
    out[np.ix_(idx, idx)] = gate
    return out


def test_native_pulse_settings():
    chart = DATA["chart"]
    order = np.argsort(chart["priorities"])
    pairs = list(pairwise(s.PATH))
    init = native([pairs[2]], [3], 2)
    f = native([pairs[j] for j in order], [chart["field"][j] for j in order], 2)
    # Use actual ±pi/6 pulse counts. Each draw has the same number
    # of slots per site in either arm. Event probabilities include all draws.
    for i in (0, 1):
        v = init @ s.EYE[2 + i]
        np.testing.assert_allclose(abs(v) ** 2, [0, 0, 0.5, 0.5, 0, 0], atol=1e-14)
        v[2] *= np.exp(1j * np.pi / 6) ** 3
        v = f @ v
        out = np.zeros((6, 6), complex)
        for k, b, m in product(range(12), range(2), range(3)):
            a = 6 * int(k < 5)
            clocks = np.array([6 * b, 0, a, a, 0, 6 * b])
            u = f @ (v * np.exp(1j * np.pi / 6 * clocks))
            z = m * np.array([0, 1, 2, 2, 1, 0])
            ticks = 4 * ((z + 1) % 3 - 1)
            u *= np.exp(1j * np.pi / 6 * ticks)
            out += np.outer(u, u.conj()) / 72
        target = c.pulse_table(i + 2)[0]
        np.testing.assert_allclose(out, target, atol=1e-14, rtol=0)
        for layer in (s.A, s.B):
            np.testing.assert_allclose(layer @ out @ layer.conj().T, out, atol=1e-14)
        assert np.allclose(c.pulse_table(i + 2, True)[0], s.EYE / 6)


def test_end_reading_and_clock():
    for i, label in enumerate(("even", "odd")):
        arm = DATA["sectors"][label]
        rho = c.pulse_table(i + 2)[0]
        assert np.allclose(np.diag(rho), 1 / 6)
        seen = c.modes.local(rho)
        assert abs(sum(seen["q"]) - float(R(arm["stationary_score"]))) < 1e-14
        assert abs(seen["pressure"] - 1 / 6) < 1e-14
        assert (
            abs(seen["recovered"] / np.pi - float(R(arm["stationary_phase_per_pi"])))
            < 1e-14
        )
        assert (
            abs(3 - 4 * seen["repeat"][2] - float(R(arm["central_odd_rate"]))) < 1e-14
        )
        for count in range(1, 6):
            lo, _, hi = echo_depth.local(rho - s.EYE / 6, 0, count, reference=1 / 6)
            expected = 0 if count < 5 else float(R(arm["held_288_signed_five"]))
            assert abs(hi - lo - expected) < 1e-14
    f = R(6, 729)
    assert (2 * R(DATA["odd_command_for_weak_comparison"]) - 1) * f == R(1, 128)


def test_controlled_return():
    # Read the full space with and without remembering the side.
    hit = np.diag([0, 0, 1, 1, 0, 0])
    flip = np.diag([1, 1, -1, 1, 1, 1])
    for i, label in enumerate(("even", "odd")):
        w = c.BASES[i][:, 2]
        assert np.array_equal(flip @ w, -c.BASES[1 - i][:, 2])
        for sweeps in (1, 4):
            u = np.linalg.matrix_power(s.B @ s.A, sweeps)
            y = hit @ u @ w
            p = R(float(np.vdot(y, y).real)) / 2
            expected = (
                DATA["sectors"][label]["return_rate"]
                if sweeps == 4
                else DATA["one_sweep_return"][i]
            )
            assert p == R(expected)
            assert np.array_equal(y, w * y[2])
        for side in (2, 3):
            z = flip @ s.EYE[side]
            assert (z @ (s.EYE - c.J) @ z) / 2 == 0.5
    # One-sweep monitoring has the same no branches and only a phase on yes.
    a, b = c.FOLDS
    assert np.array_equal(c.NO @ a, c.NO @ b)
    assert np.array_equal(-1j * c.YES @ a, c.YES @ b)


def test_all_attempts():
    assert c.read() == DATA
    # Independently replay the unread channels, without real embedding or
    # dropping the cross blocks. Check every matrix unit at power 64.
    hit = np.diag([0, 0, 1, 1, 0, 0])
    u = np.linalg.matrix_power(s.B @ s.A, 4)
    for n, (i, j) in enumerate(((0, 0), (0, 1), (1, 1))):
        w, z = c.BASES[i], c.BASES[j]
        x = np.array([np.outer(r, t) / 2 for r in w.T for t in z.T])
        for _ in range(64):
            y = u @ x @ u.conj().T
            x = hit @ y @ hit + (s.EYE - hit) @ y @ (s.EYE - hit)
        if i == j:
            x[::4] -= w @ w.T / 6
        sq = np.sum(abs(x) ** 2)
        assert abs(sq - float(c.mixing(i, j))) < 1e-16
        assert sq <= DATA["squared_block_norm_upper_1e14"][n] * 1e-14
