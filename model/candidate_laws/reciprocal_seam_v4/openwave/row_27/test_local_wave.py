"""Independent transfer column, local sign reports and the four current predictions."""

import json
import numpy as np

from ..row_26.history_check import compare
from . import local_wave as w, cell_current

d = w.d
DATA = json.loads(w.OUT.read_bytes())


def test_first_contact():
    compare(w.read(), DATA)
    assert DATA["chart"] == d.s.chart()
    near = np.array(DATA["initial_colour_hits"])
    # Receiver's own initial colour 1, or ignoring the initial record.
    np.testing.assert_allclose(
        near[0, :, 1, :, 0] * 12, [[3, 3], [1, 1]], atol=1e-13, rtol=0
    )
    np.testing.assert_allclose(
        w.amplitude(near.sum(0), 1), [0.5, 0.5], atol=1e-14, rtol=0
    )
    # Reversing the turn conjugates the local Y answer while leaving
    # the unconditioned transmission indistinguishable.
    for orientation in (-1, 1):
        a = (1 - orientation * 1j) / 2
        b = a.conjugate()
        unit = np.eye(3)
        for sign in (1, -1):
            v = (unit[0] + sign * unit[1]) / np.sqrt(2)
            outputs = []
            for x in unit:
                z = a * np.outer(v, x) + b * np.outer(x, v)
                y = z.T @ z.conj()
                outputs.append(2 * y[1, 0])
            assert abs(outputs[0] - sign * b) < 1e-14
            assert abs(np.mean(outputs) - sign / 2) < 1e-14


def test_three_held_counts():
    # Check the local pulse against the native columns after removing
    # the common electric phase using the uniform colour amplitude.
    gates = d.visits(DATA["chart"])
    measured = np.array(DATA["impulse"]) @ [1, 1j]
    a, b = np.array(DATA["calibration"]) @ [1, 1j]
    for u, row in zip(gates, measured, strict=True):
        phase = (u @ np.ones(6))[0]
        np.testing.assert_allclose(row, u[:, 2] / phase, atol=1e-14, rtol=0)
    assert abs(measured[1, 0] - b * b) < 1e-14
    assert abs(measured[2, 2]) < 1e-14
    assert abs(a**3 + a * b * b) < 1e-14
    # Marking the two paths separately would give a nonzero intensity.
    assert abs(abs(a**3) ** 2 + abs(a * b * b) ** 2 - 0.25) < 1e-14
    for row in DATA["pitches"]:
        k = row["k"]
        v = np.mean(cell_current.tomography(gates, k)["positive"])
        np.testing.assert_allclose(row["signed_currents"], [-v, v], atol=1e-10, rtol=0)


def test_terminal_and_unconditional_on_each_source():
    # Independent positive ensemble for the five remaining colours after
    # the local reset. Rebuild full probabilities with all colour outcomes.
    ids = 3 ** np.arange(5, -1, -1)
    vacuum = np.flatnonzero(w.wall.WORDS[w.SENDER] == 0)
    for name, rho in d.s.launches():
        env = np.eye(243) / 243
        keep = np.arange(6) != w.SENDER
        marker = 3 ** np.arange(4, -1, -1)
        env[np.ix_(marker, marker)] += d.T * (rho - d.s.EYE / 6)[np.ix_(keep, keep)]
        assert abs(env.trace() - 1) < 1e-14
        factors = np.linalg.cholesky(env)
        data = (
            np.array(DATA["terminal_hits"])
            + np.array(DATA["terminal_offsets"][name])[None, :, :, None, None]
        )
        observed = np.array(DATA["direct_288_count_two"][name])
        assert abs(w.amplitude(observed, 1) - (0.25 - d.T * rho[0, 1] / 2)) < 1e-14
        for t, sign in enumerate(w.SIGNS):
            x = np.zeros((729, 243), complex)
            x[vacuum] = factors / np.sqrt(2)
            x[vacuum + ids[2]] = sign * factors / np.sqrt(2)
            for count, layer in enumerate((w.wall.A, w.wall.B, w.wall.A)):
                x = w.wall.turn(x, layer)
                for j, phase in enumerate((1, -1j)):
                    for i, det in enumerate(w.SIGNS):
                        z = x[0] + det * phase * x[ids]
                        rate = np.sum(abs(z) ** 2, axis=1) / 2
                        np.testing.assert_allclose(
                            data[t, count, :, j, i], rate, atol=1e-14, rtol=0
                        )
                        if count in (0, 1):
                            direct = (
                                np.sum(abs(x[:243] + det * phase * x[243:486]) ** 2) / 2
                            )
                            expected = 1 / 3 if count == 0 else observed[t, j, i]
                            assert abs(direct - expected) < 1e-14
