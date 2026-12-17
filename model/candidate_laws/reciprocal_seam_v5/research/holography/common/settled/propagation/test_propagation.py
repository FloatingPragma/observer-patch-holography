"""Reconstruct the local effects on native words, independently exercise the controls."""

import json
from math import log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from . import experiment as e
from . import local as t


def test_report_and_bank():
    doc = json.loads((e.HERE / "readings.json").read_text())
    received = json.loads(json.dumps(e.run()))
    assert doc == received
    group = doc["second_AC"]
    for h in "AC":
        q = group[h]
        gain = 0
        estimate = 0
        for n, w in zip(q["counts"], q["weights"], strict=True):
            assert sum(n) == group["shots_per_setting"]
            estimate += np.dot(w, n) / sum(n)
            gain += max(abs(x) for x in w) ** 2
        assert abs(estimate - q["estimated"]) < 1e-14
        assert sqrt(2 * gain * log(4e6) / e.SHOTS) == q["bound"]
        assert abs(q["exact"] - estimate) < q["bound"]


def test_all_coherent_inputs_and_controls():
    _, g, alpha = t.calibrate()
    setups = [e.panel(k) for k in range(4)]
    for c in e.field_sites.cases():
        for color in range(1, 4) if c["tag_charge"] == 1 else [1]:
            setups.append(e.path(c, color)[0])
    for f in setups:
        native = t.pulses(f)
        predicted = list(e.generators(f, g, alpha))
        silent = list(e.generators(f, g, alpha, "neutral"))
        for u, v, w in zip(native, predicted, silent, strict=True):
            assert np.linalg.norm(u - v) < 2e-13
            assert np.linalg.norm(abs(u) ** 2 - abs(w) ** 2) < 1e-13
            if len(f.words) < 20:
                assert np.linalg.norm(u - w) < 2e-13
        for k in range(len(f.edges)):
            K, J, _, _ = t.scopes(f, k, g, alpha)
            assert np.max(abs(K.imag)) < 1e-12
            assert np.max(abs(J.real)) < 1e-12
            # Compare the sign to a short-step difference on the exact generator.
            delta = 1e-5
            unitary = expm(-1j * delta * f._generator((k,)))
            j = f.owners.index(f.edges[k][1])
            Q = np.diag([t.law.Q[w[j]] for w in f.words])
            diff = (unitary.conj().T @ Q @ unitary - unitary @ Q @ unitary.conj().T) / (
                2 * delta
            )
            assert np.max(abs(diff - J)) < 1e-9


def test_neutral_phase_blindness_and_third_home():
    plus = np.array([1.0, 1.0]) / sqrt(2)
    minus = np.array([1.0, -1.0]) / sqrt(2)
    for pulse in t.pair(4, 0):
        assert abs(t.observe(pulse, plus) - t.observe(pulse, minus)) < 1e-13
    for order in (True, False):
        assert abs(t.observe(t.triple(order), plus) + 0.5) < 1e-14
        assert abs(t.observe(t.triple(order), minus) - 0.5) < 1e-14
        assert (
            np.linalg.matrix_rank(
                np.array([np.eye(2), *t.pair(4, 0)[:2], t.triple(order)]).reshape(4, -1)
            )
            == 4
        )


def test_guarded_BD_clearance_on_full_sector():
    # Coherences in BD survive moving A's pilot to C and asking C. Verify on
    # both columns, including the external electric phase, without the decoder.
    f = e.panel(0)
    A, B, C, D, _ = (f.owners.index(h) for h in e.fork.HOMES)
    source = [
        i
        for i, w in enumerate(f.words)
        if w[A] == 5 and w[B] + w[D] == 4 and w[C] == 0 and w[B] != 5 and w[D] != 5
    ]
    assert len(source) == 2
    gate = expm(-1j * f._generator((3,)))
    out = [f.swaps[3, i] for i in source]
    transfer = gate[np.ix_(out, source)]
    assert np.max(abs(transfer - np.eye(2) * transfer[0, 0])) < 1e-14
    assert abs(abs(transfer[0, 0]) ** 2 - t.clearing()) < 1e-14
    u = expm(-1j * f._generator((1,)))
    v = expm(-1j * f._generator((2,)))
    sensor = np.diag([int(w[B] == 4) - int(w[D] == 4) for w in f.words])
    z = v @ u
    read = (z.conj().T @ sensor @ z)[np.ix_(out, out)]
    assert abs(read[0, 1].real + 0.5) < 1e-14


def test_calibration_uses_actual_named_pair():
    f, _ = e.path(e.field_sites.cases()[1])
    a, b = 1573534086, 1573534092
    k = f.edges.index((a, b))
    u = expm(-1j * f._generator((k,)))
    p, g, alpha = t.calibrate()
    for n, expected in enumerate(p, 1):
        assert (
            abs(abs(np.linalg.matrix_power(u, n)[f.swaps[k, 0], 0]) ** 2 - expected)
            < 1e-14
        )
    assert abs(g - pi / 4) < 1e-14 and abs(alpha - 1 / 108) < 1e-14


def test_phase_on_whole_fork():
    from . import phase

    out = phase.run()
    assert json.loads(json.dumps(out)) == json.loads(
        (e.HERE / "phase.json").read_text()
    )
    f = e.panel(3)
    for angle in [0, 0.33, pi / 4, -pi / 3, pi]:
        y = f.launch()
        obs = []
        for s in range(6):
            layer = f.layers[s % 3]
            H = f._generator(layer)
            for k in layer:
                u, v = (f.owners.index(x) for x in f.edges[k])
                H += np.diag(
                    [(angle - pi / 4) * int({w[u], w[v]} == {0, 4}) for w in f.words]
                )
            y = expm(-1j * H) @ y
            for spot in {4: [1], 5: [2, 3]}.get(s, []):
                h = f.owners.index(e.fork.HOMES[spot])
                obs.append(
                    sum(
                        abs(a) ** 2
                        for w, a in zip(f.words, y, strict=True)
                        if w[h] == 5
                    )
                )
        coeff = np.array(out["coefficients"])
        assert max(abs(coeff @ [1, np.cos(angle), np.sin(angle)] - obs)) < 1e-13
    assert abs(out["estimated_angle"] - pi / 4) < out["angle_bound"]
    assert abs(out["forecast_D"] - out["D_measurement"]) < out["D_tolerance"]
    assert abs(out["D_measurement"] - out["zero_offset"][2]) > 0.024
    assert abs(out["D_measurement"] - out["sharp"][2]) > 0.22
