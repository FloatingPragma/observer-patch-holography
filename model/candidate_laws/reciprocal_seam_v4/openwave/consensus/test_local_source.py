"""A different Fourier mesh, direct derivatives, held observer and zero controls."""

import json
from math import pi
import numpy as np

from . import local_source as s


def test_observers():
    assert np.linalg.matrix_rank(s.DESIGN) == 10
    np.testing.assert_allclose(
        s.HELD @ np.linalg.inv(s.DESIGN),
        [0, -2.7, 2.7, -2.7, 2.7, 0, 0, 1, 0, 0],
        atol=1e-13,
        rtol=0,
    )
    np.testing.assert_allclose(
        np.diag(s.COVECTORS @ s.ETA @ s.COVECTORS.T), 0, atol=1e-14
    )
    for u in s.OBS:
        k = s.local_rows(u)
        np.testing.assert_allclose(
            k @ s.ETA @ k.T, s.COVECTORS @ s.ETA @ s.COVECTORS.T, atol=1e-13
        )
        f = s.COS.sum()
        df = s.SIN @ k
        c = -s.COS @ (k[:, 0] ** 2)
        g = df[1:] @ df[1:]
        t = (df[0] ** 2 + g) / 2 - (f * c + g) / 3
        assert abs(t - u @ s.local_stress(1 / 6) @ u) < 1e-13
    assert abs(np.trace(s.ETA @ s.local_stress(1 / 6))) < 1e-13


def test_constant_zero_and_nonzero_rim():
    r = 1 / 8
    raw = s.slopes(np.zeros((4, 4)), r)
    m = np.array([2.0, 4.0, 8.0])
    expected = 4 * pi**2 * r**2 * s.COS.sum() ** 2 * (1 - 1 / m) / 3
    np.testing.assert_allclose(expected, raw, rtol=1e-12, atol=0)
    assert min(raw) > 0 and abs(s.interpret(raw, r)) < 1e-12


def test_shrinking_balls_and_reverse():
    table = json.loads(s.OUT.read_text())
    ref = s.report()
    for record, live in zip(table["registered"], ref["registered"], strict=True):
        np.testing.assert_allclose(
            record["slopes"], live["slopes"], atol=1e-15, rtol=1e-12
        )
        np.testing.assert_allclose(
            record["components"], live["components"], atol=1e-8, rtol=0
        )
    for d in (table, ref):
        assert abs(d["canonical_rest"] - 0.3165) < 1e-12
        assert abs(d["extrapolated"][0] + 0.087) < 1e-7
        assert abs(d["forecast"] - d["reverse_target"]) < 5e-7
        assert max(abs(np.array(d["extrapolated"]) - d["derivative_only"])) < 6e-8
        panels = d["registered"]
        assert panels[0]["reverse_prediction"] - panels[0]["reverse_reading"] > 0.9
        assert panels[-1]["held_width"] < 1e-13
        error = [abs(x["reverse_prediction"] - d["reverse_target"]) for x in panels]
        assert np.all((np.array(error[:-1]) / error[1:]) > 3.6)
    p = ref["registered"][-1]
    q = s.packet(s.RADII[-1], 512, 16384)
    np.testing.assert_allclose(q["components"], p["components"], atol=1e-8, rtol=0)
