"""Independent charge, holonomy, timing and propagation checks."""

import json
from collections import Counter
from itertools import pairwise

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.held import (
    lens as l,
)

P = l.hold
DATA = json.loads((l.HERE / "readings.json").read_text())


def test_both_ring_orders():
    # The same charged tag that maintains the field is used and returned.
    for site in ((0, 0), (3, 0)):
        r = P.ring(site)
        arc = list(pairwise(r[1:] + r[:1]))
        loop = [(r[0], r[1])] + arc + arc[-2::-1]
        outside = next(v for v in P.neighbours(r[1]) if v not in r)
        d = [(r[1], outside)]
        access = P.route(r[1])
        for parked in (0, 1):
            for w in (1, 2, -2):
                stock = P.STAR.copy()
                change = Counter()
                tours = (loop if w > 0 else loop[::-1]) * abs(w)
                for a, b in access + d * parked + tours + d * parked + access[::-1]:
                    step = P.swap_term(stock.get(a, 4), stock.get(b, 4))
                    stock[a], stock[b] = step.left, step.right
                    change[P.edge(a, b)] += (1 if a < b else -1) * step.flux
                assert {i: t for i, t in stock.items() if t != 4} == P.STAR
                assert change == Counter(P.boundary({site: w * (1 - parked)}))


def test_splitter_phase():
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair.meter import (
        meter,
    )

    frames = meter.frames()
    red = frames[0][0]
    color, weak = meter.pulse_pair(frames, 0, np.pi / 2, 3)
    assert np.linalg.norm(color @ red - red) < 1e-12
    assert np.linalg.norm(weak + 1j * np.eye(2)) < 1e-12


def test_gate():
    # Dressed order basis. The outward electric write disappears on restoration.
    S = np.array([[0, 1], [1, 0]])
    half = (np.eye(2) + 1j * S) / np.sqrt(2)
    prep = np.diag([1, -1j]) @ half
    for w in (-2, 1, 2):

        def exit_vector(phi):
            route = np.diag([np.exp(-1j * w * phi), 1])
            x = route @ prep
            return (x.conj().T @ half @ x)[:, 0]

        for phi in (0.0, 0.17, 1.0, -1.0):
            y = exit_vector(phi)
            assert abs(np.vdot(y, y) - 1) < 1e-14
            assert abs(abs(y[1]) ** 2 - np.sin(w * phi) ** 2 / 2) < 1e-14
            diff = (exit_vector(phi + 1e-6) - exit_vector(phi - 1e-6)) / 2e-6
            assert abs(1j * np.vdot(y, diff) - w * np.sin(w * phi) / 2) < 2e-10
    # Gaussian blank, no pilot. Sum over every magnetic quadrature.
    z, weight = np.polynomial.hermite.hermgauss(48)
    v = -2 * np.log(l.visibility())
    for mean, target in zip([0, 1, -1 / 6], DATA["switched_probability"], strict=True):
        values = [abs(exit_vector(mean + t * np.sqrt(2 * v))[1]) ** 2 for t in z]
        assert abs(weight @ values / np.sqrt(np.pi) - target) < 1e-13


def test_displaced_controls():
    raw = l.signal(l.END)
    for site in ((0, 0), (3, 0)):
        faces = np.array([site])
        F = np.array([P.lap(P.UNIT).get(site, 0)])
        a = l.induce(raw, faces, F)
        assert np.array_equal(a, l.induce(raw, faces, -F))
        assert np.array_equal(a, l.induce(raw, faces, F, -2))
        assert np.array_equal(-a, l.induce(raw, faces, F, handed=-1))
        assert not np.any(l.induce(raw, faces, F, 0))
        contrast = max(abs(a - l.induce(raw, faces, 0 * F)))
        if site == (0, 0):
            assert contrast > 0.01
        else:
            assert max(abs(a)) > 0.01 and contrast == 0


def test_end_to_end():
    # Replay the full c2 chart. Replace the one random appointment by its
    # expected incremental stream. Evaluate its phase on the no-gate incident
    # field without feeding the scattered mean back into the same encounter.
    size = l.PERIOD
    z = np.zeros((size, size))
    z[:, l.ROW] = 1
    b = np.zeros_like(z)
    raw = l.signal(l.END)
    xy = tuple(np.moveaxis(l.STATIONS, -1, 0))
    for sign in (0, 1):
        z0 = z.copy()
        b0 = b.copy()
        values = []
        for t in range(l.END + 1):
            values.append(b0[xy])
            phase = 2 * sign
            incident = raw[t, 0] / 9
            current = (
                l.visibility() ** 4
                * (np.sin(phase + incident) - np.sin(phase - incident))
                / 2
            )
            z0[0, 0] += current / l.SLOTS
            b0 -= (6 * z0 - sum(np.roll(z0, tuple(d), axis=(0, 1)) for d in P.U)) / 3
            z0 += b0 / 3
        values = np.array(values)
        data = l.smooth(values, 280)
        n = np.arange(len(data))
        t = n @ (data[:, :, 1] ** 2) / (data[:, :, 1] ** 2).sum(axis=0)
        ref = DATA["bands"]["280"]
        target = np.array(ref["count"]) + sign * np.array(ref["delay"])
        np.testing.assert_allclose(t, target, rtol=0, atol=1e-9)
        slope = (data[:, :, 2] - data[:, :, 0]) / 2
        probe = np.gradient(l.smooth(raw[:, 2], 280))
        angle = -l.C * (probe @ slope) / (probe @ probe)
        goals = np.array(ref["angle_held"]) - (1 - sign) * np.array(ref["angle_change"])
        np.testing.assert_allclose(angle, goals, rtol=0, atol=1e-11)
        aims = np.array(ref["bearing_held"]) - (1 - sign) * np.array(
            ref["bearing_change"]
        )
        np.testing.assert_allclose(l.bearing(data), aims, rtol=0, atol=1e-11)


def test_time_and_angle():
    pulse = np.sin(np.arange(120) * np.pi / 119) ** 6
    trial = np.tile(pulse[:, None, None], (1, 1, 3))
    change = np.roll(trial, 1, axis=0) - trial
    assert abs(l.observe(trial, change, pulse)["delay"][0] - 1) < 1e-12
    for angle in (-1e-7, 1e-7):
        shift = -angle * np.gradient(pulse)[:, None, None] * np.arange(-1, 2) / l.C
        assert abs(l.observe(trial, shift, pulse)["angle_change"][0] - angle) < 1e-16
    for width in ("260", "280"):
        a = DATA["bands"][width]
        assert a["delay"][3] > 1e-5 and a["delay_vs_free"][3] > 3e-6
        assert a["angle_change"][3] < -1e-6 and a["angle_held"][3] < -3e-7
        np.testing.assert_allclose(
            a["angle_change"], -np.array(a["angle_change"])[::-1], atol=1e-14
        )
    assert DATA["bands"]["140"]["delay"][3] < 0
    assert DATA["one_turn"]["angle_held"][3] > 0
