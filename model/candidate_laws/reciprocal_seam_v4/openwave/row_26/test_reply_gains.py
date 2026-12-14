"""Normalize the first replies using a matched direct and local calibration."""

from fractions import Fraction as Q
import json

import numpy as np

from . import first_replies as r


def test_calibrators():
    # Order coordinates as sender then receiver, for either direction.
    settings = list(r.v.settings())
    assert len(settings) == 12
    gate = np.eye(9) - (1 + 1j) * r.st.src.o.patch.a.ODD
    local = 0
    target = np.zeros((3, 3), complex)
    pair = np.zeros((9, 9), complex)
    u = np.kron(np.eye(3), gate) @ np.kron(gate, np.eye(3))
    for x in settings:
        delta = x - r.v.MIXED
        local += np.trace(delta @ x) / 8
        for turn, effect, dimension in [(gate, target, 3), (u, pair, 9)]:
            read = turn.conj().T @ np.kron(np.eye(dimension), x) @ turn
            effect += (
                np.einsum(
                    "ij,jkil->kl", delta, read.reshape(3, dimension, 3, dimension)
                )
                / 8
            )
    assert abs(local - 1) < 1e-13
    assert np.max(abs(target - np.eye(3) / 2)) < 1e-13
    # All holders the same colour. Idle turns leave this launch fixed.
    for j in (0, 4, 8):
        assert abs(pair[j, j] - 1 / 8) < 1e-13


def signed(rates, unit):
    return Q(3 * (rates[1] - rates[0]), 2 * unit)


def triangle(rates, n, path, trial):
    # The two direct legs meet at the same intermediate local count.
    step = 1 if (path + n) % 2 == 0 else -1
    j = path + 1
    i, k = j - step, j + step
    values = []
    for (a, t, b, u), rate in zip(
        [
            (i, n, k, n + 2),
            (j, n + 1, j, n + 1),
            (i, n, j, n + 1),
            (j, n + 1, k, n + 2),
        ],
        rates,
        strict=True,
    ):
        # Independent positive gains on every timed end and trial.
        send = Q(5 + (a + 3 * t + trial) % 6, 10)
        receive = Q(7 + (2 * b + u + 2 * trial) % 4, 10)
        channel = Q(8 + (a + 2 * b + t + u) % 3, 10)
        values.append(send * receive * channel * rate)
    return values


def ratio(values):
    two, local, first, second = values
    return two * local / (4 * first * second)


def test_raw_with_unknown_gains():
    data = json.loads(r.OUT.read_text())
    unit = data["scale"]
    checked = 0
    for trial, (name, d) in enumerate(data["cases"].items(), 1):
        tables = d["blank_tag"] + data["travel"].get(name, {}).get("later_probes", [])
        converted = []
        for n, answers in enumerate(tables):
            row = []
            for j, response in enumerate(answers):
                # Direct link index is the left site. Sender=1 for right-to-left.
                side = (j + n) % 2
                first, second = (
                    signed(d["direct"][k][side], unit) for k in (j + side, j + 1 - side)
                )
                raw = signed(response, unit)
                experiment = triangle([raw, 1, first, second], n, j, trial)
                standard = triangle([Q(1, 8), 1, Q(1, 2), Q(1, 2)], n, j, 0)
                response = ratio(experiment) / (8 * ratio(standard))
                assert abs(response - raw) < Q(4, 10**10)
                row.append(response)
                checked += 1
            converted.append(row)
        mean = (
            sum(
                converted[n][j] * int(r.WEIGHTS[n, j])
                for n in range(3)
                for j in range(3)
            )
            / 39
        )
        assert abs(mean - Q(d["contrast"], unit)) < Q(4, 10**10)
        assert abs(13 * (8 * mean - 1) / 3 - Q(d["total"], unit)) < Q(2, 10**8)
    assert checked == 171


def test_mismatch_controls_and_precision():
    # Same two-hop and direct observations without a local arm.
    low = [
        Q(1, 8) * Q(1, 2) * Q(1, 2),
        Q(1, 2) * Q(1, 2),
        Q(1, 2) * Q(1, 2) * Q(1, 2),
        Q(1, 2) * Q(1, 2) * Q(1, 2),
    ]
    high = [
        Q(1, 4) * Q(1, 4) * Q(1, 2),
        Q(1, 2) * 1,
        Q(1, 2) * Q(1, 4) * 1,
        Q(1, 2) * Q(1, 2) * Q(1, 2),
    ]
    assert low[0] == high[0] and low[2:] == high[2:]
    assert ratio(low) == Q(1, 8) and ratio(high) == Q(1, 4)
    # Uncalibrated drift specific to the long channel exactly imitates a change.
    drift = low.copy()
    drift[0] *= Q(9, 10)
    assert ratio(drift) == Q(9, 10) * ratio(low)
    err = Q(1, 10000)
    factor = ((1 + err) / (1 - err)) ** 4 - 1
    assert 13 * Q(8, 3) * Q(1, 2) * factor < Q(14, 1000)
