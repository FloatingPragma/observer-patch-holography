"""End padding, source update, impulse calibration and moving-pair controls."""

import json
from math import atan, pi
from pathlib import Path

import numpy as np
import sympy as sp

from ...runner import check
from . import packet_kick as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_same_signal():
    check(m.read(), DATA)
    trial = DATA["trials"][0]
    rows = np.array(trial["stops"])
    assert rows[:, 3].min() > 0.99816 and rows[:, 4].min() > 0.995
    assert DATA["changed_pair_close"] < 0.74
    assert abs(rows[0, 1] + 0.25) > 0.18
    block = rows[19:]
    for j, key in enumerate(("drift_radius", "phase_radius"), 1):
        assert np.max(abs(block[:, j] + 0.25)) + trial[key] < 0.0082
    assert np.max(abs(rows[:, 1:3] - rows[:, 5:7])) < 1e-10
    primary = rows[m.PRIMARY - 1]
    assert (
        abs(primary[1] - primary[2])
        > trial["drift_radius"] + trial["phase_radius"] + 0.0014
    )


def test_controls_and_detector():
    for t in DATA["trials"]:
        k = t["k"]
        assert max(abs(np.array(t["measured_k"]) - [k, -k])) < 1e-12
        assert t["k_error"] < 6e-7
        row = next(r for r in t["stops"] if r[0] == m.PRIMARY)
        assert abs(row[1] + 0.25) + t["drift_radius"] < 0.001
        assert abs(row[2] + 0.25) + t["phase_radius"] < 0.004
        data = t["banks"][str(m.PRIMARY)]
        z = []
        for r in data["clocks"]:
            z.append(m.meter.decode(r["sizes"], r["scores"]))
            # The recorded arm label kills the coherent score.
            single = np.average(r["scores"], axis=0, weights=r["sizes"])
            assert abs(m.meter.decode([2] * 4, [single] * 4)) < 1e-12
        assert (
            max(abs(np.array(m.infer(m.PRIMARY, k, data["centres"], z)) - row[1:3]))
            < 1e-12
        )
        moved = np.array(z) * np.exp(0.63j)
        assert abs(row[2] - m.infer(m.PRIMARY, k, data["centres"], moved)[1]) < 1e-12


def test_layer_against_direct_gate():
    for n in (6, 7, 12):
        for parity in (0, 1):
            x, y = m.p.coordinates(2, n)
            eye = np.eye(len(x), dtype=complex)
            for a in range(parity, n - 1, 2):
                seq = np.arange(n)
                seq[a : a + 2] = [a + 1, a]
                i, j = np.minimum(seq[x], seq[y]), np.maximum(seq[x], seq[y])
                eye = (eye + 1j * eye[j * (j - 1) // 2 + i]) / (1 + 1j)
            np.testing.assert_allclose(
                m.layer(n, parity).toarray(), eye, atol=1e-14, rtol=0
            )


def test_dispersion_sign():
    k = sp.symbols("k", real=True)
    e = 2 * sp.atan(sp.Rational(1, 2)) + 2 * sp.asin(sp.cos(k / 2) / sp.sqrt(5))
    assert e.diff(k, 2).subs(k, 0) == -sp.Rational(1, 4)
    assert abs(float(e.subs(k, 0)) - 4 * atan(0.5)) < 1e-14
    for d in (0, 0.03, 0.06, -0.12):
        t = 0.5 - 2.5 * np.tan(d / 2) / (2 + np.sqrt(4 + 5 * np.tan(d / 2) ** 2))
        cell, _, sweep = m.p.study.phases(2, t)
        assert abs(cell - np.exp(1j * d)) < 1e-12
        assert abs(sweep - np.exp(-1j * float(e.subs(k, d)))) < 1e-12
        assert abs(np.angle(sweep)) < pi
