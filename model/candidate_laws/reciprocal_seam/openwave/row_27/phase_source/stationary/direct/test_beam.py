"""Direct evolution without source Green functions, plus timing and tilt controls."""

import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.direct import (
    beam as b,
)

DATA = json.loads((b.HERE / "readings.json").read_text())


def test_full_pulse():
    # Reconstruct every interaction on an independent periodic recurrence.
    # The next periodic copy lies outside the backward cone.
    R = 12
    n = 6 * R
    size = 128
    src = DATA["source"]
    shift = np.array([-R // 2 - R, R])
    ports = np.array([-R, 2 * R]) + np.arange(-1, 2)[:, None] * b.U[0]
    free = np.zeros((size, size), complex)
    points = np.arange(-R // 2, R // 2 + 1)
    free[np.ix_(points, points)] = b.incoming(R)
    prev = np.zeros_like(free)
    out = np.zeros_like(free)
    past = out.copy()
    blank = np.zeros((n + 1, 3), complex)
    signal = blank.copy()

    def lap(v):
        return 6 * v - sum(np.roll(v, tuple(z), axis=(0, 1)) for z in b.U)

    for t in range(1, n + 1):
        magnetic = lap(free)
        blank[t] = magnetic[tuple(ports.T)]
        signal[t] = out[tuple(ports.T)]
        nxt = 2 * out - past - b.H**2 * lap(out)
        for orientation, u in enumerate(b.U):
            for label, v in enumerate((0 * u, b.U[(orientation + 1) % 6])):
                i = tuple(shift + v)
                j = tuple(shift + v + u)
                drive = b.H * 16 * src["bonds"][label] * (free[i] - free[j]) / (6 * 18)
                nxt[i] += drive
                nxt[j] -= drive
        past, out = out, nxt
        prev, free = free, 2 * free - prev - b.H**2 * magnetic
    actual = b.detector(blank, signal, R)
    expected = DATA["rows"][0]["records"][0]
    for key in actual:
        np.testing.assert_allclose(actual[key], expected[key], atol=1e-15)


def test_tilt_and_gain():
    n = np.arange(73)
    z = np.exp(-0.1 * (n - 60) ** 2 - 0.4j * n)
    base = np.ones((73, 3)) * z[:, None]
    for angle in (-1e-10, 1e-10):
        shift = base * (1e-8 + 1j * b.WAVE * angle * np.array([-1, 0, 1]))
        out = b.detector(base, shift, 12)
        np.testing.assert_allclose(out["tilt"], angle, atol=1e-22)
        assert abs(out["delay"]) < 1e-20


def test_inside_graph_cone():
    assert len(DATA["rows"]) == 8
    for row in DATA["rows"]:
        R = row["radius"]
        assert 3 * R + 4 <= 4 * R
        empty, left, right, centre = row["records"]
        assert empty["offset"] == R and centre["offset"] == 0
        assert empty["max_pilot"] > 1e-5
        assert empty["relative"] < centre["relative"] / 100
        assert min(left["relative"], right["relative"]) > 0.01
        assert left["tilt"] * right["tilt"] < 0
        assert 4.7 * R < empty["centroid"] < 5 * R
    assert DATA["rows"][-1]["records"][0]["relative"] < 3e-9


def test_motion_bound():
    # Weighted expectation on a single up-to-three-neighbour exchange block.
    x = np.array([0.0, -1, 1]) / 2
    mu = 1
    allow = 1.5 * np.expm1(mu / np.sqrt(3))
    assert allow / 4 < mu / 2
    for dx in x:
        weight = np.diag([1, np.exp(mu * dx)])
        swap = np.array([[0, 1], [1, 0]])
        term = 1j * (swap @ weight - weight @ swap) / 2
        assert np.min(np.linalg.eigvalsh(allow * weight / 3 - term)) >= 0
