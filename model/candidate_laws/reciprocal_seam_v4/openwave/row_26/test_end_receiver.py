"""Check 291's inversion against exact ratios and a nonstationary release."""

import json

import numpy as np

from . import end_receiver as m
from .history_check import compare


def test_replay_and_source():
    data = m.read()
    compare(data, json.loads(m.OUT.read_bytes()), ("received", "reverse", "inferred"))
    assert (
        data["proper_area"]
        is data["proper_interval"]
        is data["gravitational_strength"]
        is None
    )
    for name, raw, outer, inner, gain in [
        ("reference", [0, -1 / 360, 61 / 480], 1 / 3, 1 / 3, 1 / 360),
        ("opposite", [0, 1 / 360, 59 / 480], 1 / 3, 1 / 3, -1 / 360),
        ("flat", [0, 0, 1 / 8], 1 / 3, 1 / 3, 0),
        ("high", [-1 / 30, -1 / 30, 13 / 80], 0.4, 0.4, -1 / 60),
        ("X", [-2 / 15, -1 / 12, 7 / 32], 0.6, 0.4, -1 / 60),
        ("Y", [-1 / 30, -1 / 12, 7 / 32], 0.4, 0.6, -1 / 15),
        ("coherent", [0, -1 / 12, 7 / 32], 1 / 3, 2 / 3, -1 / 12),
        ("erased", [-1 / 12, -1 / 12, 7 / 32], 0.5, 0.5, -1 / 24),
    ]:
        row = data["cases"][name]
        assert row["received"] == m.clock.c.pack(raw)
        assert row["inferred"] == m.clock.c.pack([outer, inner, gain])
    c = data["cases"]["coherent"]
    assert c["reverse"] == m.clock.c.pack(19 / 64)
    assert m.infer(0, -1 / 12, 19 / 64)[1] > 1


def test_transient_and_telescoping():
    (p, q, g, gain, o, i), _ = m.endpoint()
    u, v = m.terms()
    # Check the end terms by direct propagation, outside stationarity.
    _, (a, b) = m.clock.c.m.t.src.inputs()
    cycle = b @ a
    state = np.eye(243, dtype=complex)[:, 9]
    start = state.copy()
    total = np.zeros(2)

    def mean(mat, s):
        return np.vdot(s, mat @ s).real

    for step in range(7):
        x, y, z, loop, outer, inner = [mean(t, state) for t in (p, q, g, gain, o, i)]
        got = m.infer(x, y, z)
        assert abs(outer - got[0]) < 1e-13
        if step == 0:
            assert abs(inner - got[1]) > 0.1
        total += [inner - got[1], loop - got[2] + (inner - got[1]) / 2]
        state = cycle @ state
        for j, m1 in enumerate([u / 112, v / 224]):
            assert abs(total[j] - (mean(m1, start) - mean(m1, state))) < 1e-12
