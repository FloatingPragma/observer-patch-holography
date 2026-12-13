"""First charged response line on the four-holder, equal-price release."""

from math import acos, asin, comb, cos, pi, sqrt
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh, expm

from ...research.free_records.box import cli
from ..probe_scale import response

PERIOD = 12
N = np.arange(PERIOD)
BALANCE = np.array([1, 0, -1])
PULSE = np.eye(3, dtype=int)


def setup(u):
    # With a lower at holder 2, the prefix charges in path order are -3,-2,-1.
    s = response.guide([5, 1, 1, 1], np.arange(-3, 0) + u)
    assert s.layers == ((0,), (1, 2))
    at = response.position(s, 5)
    fields = np.asarray(s.fluxes)[:, np.argsort(response.ORDER)]
    assert np.array_equal(
        fields, np.arange(1, 4) + u - 4 * (at[:, None] < np.arange(1, 4))
    )
    return s, fields, at


def predict(p):
    # Independently measured one-count sharp exchange, short forward branch.
    g = asin(sqrt(p))
    theta = acos(cos(g) ** 2)
    assert 0 < 2 * g - theta < 2 * g + theta < pi
    frequencies = np.array([2 * g - theta, 2 * g, 2 * g + theta])
    assert np.max(abs(frequencies - pi * np.array([1, 3, 5]) / 6)) < 1e-13
    # Rows are the weights of the three calibrated link profiles.
    r = (1 + sqrt(2 / 3)) / 2
    weights = np.array([[r, 0, 1 - r], [0, 1, 0], [1 - r, 0, r]])
    return dict(
        first_transfer=p,
        gap_per_sweep=frequencies.tolist(),
        relative_weights=weights.tolist(),
        response=(np.sin(np.outer(N, frequencies)) @ weights.T).tolist(),
    )


def sine_rows(rows):
    return np.sin(np.outer(np.arange(1, 6), N) * pi / 6) @ rows / 6


def polarize(s, fields, at, q):
    # Six phase preparations. Charge at every holder suffices to infer link means.
    launch = np.ones(4) / 2
    probabilities = []
    for h in PULSE:
        phases = fields @ h * pi / 8
        probabilities.append(
            [
                [
                    (
                        abs(
                            s.evolve(2 * int(n), launch * np.exp(1j * sign * phases))[
                                np.argsort(at)
                            ]
                        )
                        ** 2
                    ).tolist()
                    for n in N
                ]
                for sign in (1, -1)
            ]
        )
    pos = np.asarray(probabilities)
    np.testing.assert_allclose(pos[:, :, 0, :], 0.25, atol=2e-14, rtol=0)
    # count, receiving cut, preparation cut
    electric = (pos[:, 0] - pos[:, 1]) @ fields[np.argsort(at)]
    signal = electric.transpose(1, 2, 0)
    raw = np.diagonal(q.T @ signal @ q, axis1=1, axis2=2)
    sources = fields @ q
    variance = sources.var(axis=0)
    normalized = raw / variance
    return dict(
        charge_probabilities=probabilities,
        variance=variance.tolist(),
        normalized=normalized.tolist(),
        sine=sine_rows(normalized).tolist(),
    )


def recover_sharp(ret):
    # At most six nonzero cosine lines in a four-word sharp return.
    y = np.array([2 * ret[j] - ret[abs(j - 1)] - ret[j + 1] for j in range(12)])
    moments = np.array(
        [
            sum(comb(k, j) * y[abs(k - 2 * j)] for j in range(k + 1)) / 2**k
            for k in range(12)
        ]
    )
    indices = np.add.outer(np.arange(6), np.arange(6))
    gram = moments[indices]
    angles = np.arccos(eigvalsh(moments[indices + 1], gram)[::-1])
    return angles, float(np.linalg.cond(gram))


def held(g):
    # Use only the first spatial impulse from the earlier price calibration, on 2–5.
    training = json.loads(Path(response.__file__).with_suffix(".json").read_bytes())[
        "registered"
    ]["training"][0]

    def gap(side):
        m, p, o = training[side][0]
        return -g * (m - 2 * o) / p

    chi = (gap("plus") - gap("minus")) / 16
    # In path order, the extra middle circulation adds a ±4χ step.
    x = np.array([-1, 1, 1, -1])
    v = np.ones(4) / 2
    eye = np.eye(4)

    def turn(j):
        u = eye[j] - eye[j + 1]
        return np.outer(u, u) * g

    delta = 4 * chi * np.diag([-1, -1, 1, 1])
    sweep = expm(-1j * (turn(0) + turn(2) + delta)) @ expm(-1j * (turn(1) + delta))
    lam, t = np.linalg.eig(sweep)
    angles = -np.angle(lam)
    order = np.argsort(angles)
    angles, t = angles[order], t[:, order]
    assert angles[-1] - angles[0] < pi
    gaps = np.array(sorted(angles[j] - angles[i] for i, j in combinations(range(4), 2)))
    assert np.min(np.diff(gaps)) > 0.018
    assert abs(gaps[0] - (angles[1] - angles[0])) < 1e-14
    sharp = 2 * abs(t[0, 0] * t[0, 1]) ** 2
    a, b = t.conj().T @ v, t.conj().T @ (x * v)
    C = (t.conj().T @ (x[:, None] * t)) * np.outer(a.conj(), b)
    line = C[0, 1] - C[1, 0].conjugate()
    # 13 real coefficients: DC, six sine terms, six cosine terms.
    arg = np.outer(np.arange(13), gaps)
    weights = np.linalg.inv(np.column_stack([np.ones(13), np.sin(arg), np.cos(arg)]))[
        [1, 7]
    ]
    s, _, at = setup(BALANCE + PULSE[1])
    middle = np.isin(at, [1, 2])
    launches = [(v + 1j * sign * x[at] * v) / sqrt(2) for sign in (1, -1)]
    reports = []
    for n in range(13):
        values = [float((abs(s.evolve(2 * n, z)[middle]) ** 2).sum()) for z in launches]
        reports.append([float(abs(s.evolve(2 * n)[0]) ** 2), *values])
    ret, plus, minus = np.array(reports).T
    recovered, condition = recover_sharp(ret)
    np.testing.assert_allclose(recovered, gaps, atol=1e-8, rtol=0)
    measured = weights @ np.column_stack([ret, plus - minus])
    predicted = np.array([[0, line.real], [sharp, -line.imag]])
    np.testing.assert_allclose(measured, predicted, atol=2e-13, rtol=0)
    return dict(
        chi=chi,
        gaps=gaps.tolist(),
        sharp_and_middle=reports,
        recovered_gaps=recovered.round(7).tolist(),
        moment_condition_rounded=int(round(condition / 10000) * 10000),
        first_sine_cosine=measured.tolist(),
        predicted=predicted.tolist(),
        weight_one_norm=np.sum(abs(weights), axis=1).tolist(),
    )


def read(mounted=False):
    chart = response.wiring(mounted)
    neutral, q = response.ruler()
    s, fields, at = setup(BALANCE)
    assert np.all(abs(fields) == 2)
    start = np.array(at == 1, complex)
    p = float(abs(s.evolve(1, start)[at == 2][0]) ** 2)
    forecast = predict(p)
    # Independent sharp return at 2, no coherent pulse.
    end = [float(abs(s.evolve(2 * int(n))[0]) ** 2) for n in N]
    cosine = np.cos(np.outer(np.arange(1, 6), N) * pi / 6) @ end / 6
    assert abs(cosine[0] - (1 + 1 / sqrt(3)) / 8) < 1e-13
    polarized = polarize(s, fields, at, q)
    readings = np.array(polarized["normalized"])
    np.testing.assert_allclose(readings, forecast["response"], atol=1e-13, rtol=0)
    np.testing.assert_allclose(
        np.array(polarized["sine"])[[0, 2, 4]].T,
        forecast["relative_weights"],
        atol=1e-13,
        rtol=0,
    )
    # Independent delays after readiness, sampled only beyond the last release.
    delayed = {}
    for span in (5, 6):
        values = (readings + np.roll(readings, span, axis=0)) / 2
        amplitude = abs(np.fft.rfft(values, axis=0)[1]) / 6
        assert (
            abs(amplitude[0] - forecast["relative_weights"][0][0] * cos(span * pi / 12))
            < 1e-13
        )
        delayed[str(span)] = amplitude.tolist()
    # Control: step the middle bypass circulation by +1 to detune its first visit.
    off, _, address = setup(BALANCE + PULSE[1])
    transfer = float(
        abs(off.evolve(1, np.array(address == 1, complex))[address == 2][0]) ** 2
    )
    swap = np.eye(4) - np.eye(4)[off.swaps[0]]
    transfer_double = float(
        abs(
            (expm(-1j * (pi / 4 * swap + 2 * np.diag(off.electric))) @ (address == 1))[
                address == 2
            ][0]
        )
        ** 2
    )
    return dict(
        chart=chart,
        circulation=BALANCE.tolist(),
        neutral=neutral,
        prediction=forecast,
        detuned=held(asin(sqrt(p))),
        sharp_return=end,
        sharp_cosine=cosine.tolist(),
        held=polarized,
        delayed_first=delayed,
        middle_shift=dict(transfer=transfer, doubled_price_control=transfer_double),
    )


if __name__ == "__main__":
    cli(read, __file__)
