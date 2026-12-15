"""Independent one-leg, latency, bearing and finite-bin controls."""

import json
from math import ceil, sqrt

import numpy as np
import sympy as sp

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from ...cell import port_service
from . import angular_triangle as a


def test_signed_legs_and_replay():
    saved = json.loads(a.OUT.read_bytes())
    assert saved == a.report()
    ports, d, lap, _ = a.chart()
    j = ports.T * d * ports
    assert j[0, 1] == sp.Rational(1, 6) and j[1, 2] == -sp.Rational(1, 3)
    assert j[0, 2] == 0
    second = 2 * j - ports.T * d * lap * d * ports / 3
    assert second[0, 2] == second[2, 0] == sp.Rational(1, 54)
    assert j[0, 0] - j[1, 0] == sp.Rational(1, 3)  # reverse P2
    for name, legs, waits in (
        ("H8_V3_P8", [1, 1, 2], [0, 0, 0]),
        ("extra_V_wait", [1, 1, 2], [0, 1, 0]),
        ("H8_V3_P2", [1, 1, 1], [0, 0, 0]),
    ):
        records = saved[name]
        z = [sp.Rational(1, 6), -sp.Rational(1, 3), second[0, 2]]
        if legs[2] == 1:
            z[1:] = [sp.Rational(1, 3), -sp.Rational(1, 3)]
        for i, src in enumerate("HVP"):
            assert records[src]["both"] == [
                sum(legs) + sum(waits) - waits[i],
                str(2 * sp.prod(z)),
            ]
            j = (i + 1) % 3
            dest = "HVP"[j]
            assert records[src][dest] == [2 * legs[i] + waits[j], str(z[i] ** 2)]
            assert records[dest][src] == [2 * legs[i] + waits[i], str(z[i] ** 2)]


def test_calibration_without_sender_delays():
    saved = json.loads(a.OUT.read_bytes())
    hv, vp, hp, v, p, *waits = sp.symbols("hv vp hp v p wH wV wP")
    rates = [1, v, p]
    d = sp.Matrix([[0, hv, hp], [hv, 0, vp], [hp, vp, 0]])
    for name, wait in (("H8_V3_P8", 0), ("extra_V_wait", 1)):
        eqs = []
        for i, src in enumerate("HVP"):
            row = saved[name][src]
            for j, dest in enumerate("HVP"):
                if i != j:
                    eqs.append(rates[i] * row[dest][0] - 2 * d[i, j] - waits[j])
            eqs.append(rates[i] * row["both"][0] - hv - vp - hp - sum(waits) + waits[i])
        assert sp.linsolve(eqs, hv, vp, hp, v, p, *waits) == {
            (1, 1, 2, 1, 1, 0, wait, 0)
        }


def test_conditional_bearing_and_unresolved_clocks():
    slow, _ = oriented_cell_frames()
    v, h = slow[:, 1], slow[:, 10]
    assert sp.simplify(v.dot(h) / v.dot(v) + 1 / sp.sqrt(5)) == 0
    assert sp.expand(v.dot(v) - h.dot(h)) == 0
    p = np.asarray(port_service())[:, :3, :3]
    assert abs(np.trace(p[1] @ (p[10] - p[10].conj())) + 1 / sqrt(5)) < 1e-13
    length = sqrt(2 + 2 / sqrt(5))
    assert 1.701 < length < 1.702
    assert (ceil(length), ceil(2 * length), ceil(2 + length)) == (2, 4, 4)
