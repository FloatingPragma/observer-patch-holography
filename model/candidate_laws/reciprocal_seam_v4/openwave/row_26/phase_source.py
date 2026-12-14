"""Recover the positive six-holder sweep phase from stationary local records."""

import json
from math import acos, pi, sqrt
from pathlib import Path

import numpy as np
from . import six_radii as s

OUT = Path(__file__).with_suffix(".json")
F = s.B @ s.A
Q = 2 * s.EYE - (1 - 1j) * F - (1 + 1j) * F.conj().T
ALPHA = 3 * pi - 2 * sqrt(15) * acos(1 / 4)
BETA = 3 * sqrt(7) * acos(3 / 4) - sqrt(15) * acos(1 / 4)
# Order by increasing Q, keeping the coherent sign of each prepared mode.
NAMES = ("uniform", "A_low", "B_low", "alternating", "A_high", "B_high")
PHASE = np.array(
    [
        0,
        pi / 2 - acos(0.25),
        pi / 2 - acos(0.75),
        pi / 2,
        pi / 2 + acos(0.25),
        pi / 2 + acos(0.75),
    ]
)


def modes():
    _, v = np.linalg.eigh(Q)
    return v * (v[0].conj() / abs(v[0]))


def fringe(v, operator):
    # Four preparations use the uniform reference. Keep each answer.
    z = [1, 1j, -1, -1j]
    data = []
    for phase in z:
        w = (np.ones(6) / sqrt(6) + phase * v) / sqrt(2)
        hits = []
        for _ in range(3):
            hits.append(abs(w[0]) ** 2)
            w = operator @ w
        data.append(hits)
    return np.array(data).T


def local(rho):
    q, flux, pressure, _, _ = s.scores(rho)
    after = s.A @ rho @ s.A.conj().T
    other, flow, stress, _, _ = s.scores(after, 0)
    odd = np.array(
        [np.trace(p @ (rho if j % 2 else after)).real for j, p in enumerate(s.P)]
    )
    assert np.allclose(q, other) and np.allclose([flow, flux], 0)
    assert np.allclose((pressure + stress) / 2, odd[0])
    x, y = np.diag(rho).real[:2]
    price = pi / 2 * sum(odd) + ALPHA * (x - 1 / 6) + BETA * (y - 1 / 6)
    return dict(
        q=q.tolist(),
        repeat=((3 - odd) / 4).tolist(),
        pressure=float(odd[0]),
        at_288=float(x),
        at_291=float(y),
        recovered=float(price),
    )


def round_check(rho, data):
    # All six measure in the same +/- basis on the two occupied colours.
    signs = 1 - 2 * ((np.arange(64)[:, None] >> np.arange(6)) % 2)
    prob = np.diag(signs @ rho @ signs.T).real / 64
    assert abs(prob.sum() - 1) < 1e-12 and min(prob) > -1e-12
    moment = prob @ (signs.sum(1) ** 2)
    contact = sum(3 - 4 * r for r in data["repeat"])
    expected = 28 - 72 * data["at_288"] - 12 * contact
    assert abs(moment - expected) < 1e-11
    return float(moment)


def controls():
    # Reverse the A and B pair cancellations while preserving active rates.
    k, h = sqrt(15), sqrt(7)
    weights = np.array([0, (5 + k) / k, -(7 + h) / h, 0, -(5 - k) / k, (7 - h) / h])
    for sign in (1, -1):
        positive = np.maximum(sign * weights, 0)
        yield positive / positive.sum()


def read():
    v = modes()

    def evaluate(rho):
        levels = np.diag(v.conj().T @ rho @ v).real
        data = local(rho)
        assert np.allclose(data["recovered"], levels @ PHASE, atol=1e-12, rtol=0)
        return dict(
            **data, phase=float(levels @ PHASE), held_moment=round_check(rho, data)
        )

    by_mode = {}
    full = np.eye(6)[[2, 0, 4, 1, 5, 3]]
    for name, w in zip(NAMES, v.T, strict=True):
        item = evaluate(np.outer(w, w.conj()))
        if name != "uniform":
            item.update(hits=fringe(w, F).tolist(), full_swap=fringe(w, full).tolist())
        by_mode[name] = item
    matched = [evaluate((v * p) @ v.conj().T) for p in controls()]
    stationary = {name: evaluate(rho) for name, rho in s.launches()}
    return dict(
        chart=s.chart(),
        coefficients=[ALPHA, BETA],
        per_mode=by_mode,
        stationary=stationary,
        matched=matched,
        matched_difference=matched[0]["phase"] - matched[1]["phase"],
        physical_duration=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
