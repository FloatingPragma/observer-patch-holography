"""Without the waits even all raw counts and local marginals can miss the price."""

import json

import numpy as np
from scipy.linalg import expm

from . import remote_work as lab


def test_identical_six_stops_before_delays_separate_afterwards():
    data = json.loads(lab.OUT.read_bytes())
    guide, h, _, factors = lab.source.basis()
    a, b, c = map(lambda z: expm(-1j * z), h)
    eye = np.eye(12)
    sweep = c @ b @ a
    frames = [eye, a, b @ a]
    costs = np.array([u.conj().T @ g @ u for g, u in zip(h, frames, strict=True)])
    words = np.array(guide.words)
    assert guide.owners == (917, 919, 925, 950)
    waits = lab.delays(factors)

    def average(rho):
        out = np.zeros((12, 12), complex)
        for p in waits:
            out += p * rho
            rho = sweep @ rho @ sweep.conj().T
        return out

    def spot(u, i, k):
        return u.conj().T @ np.diag(words[:, i] == k) @ u

    local = [spot(u, i, k) for u in frames for i in range(4) for k in (1, 4)]
    ports = []
    for sign in (-1, 1):
        u = np.diag(np.where(words[:, 2] == 4, 1j * sign, 1))
        for t in range(20):
            u = (a, b, c)[t % 3] @ u
            if (t + 1) % 3 == 2:
                ports.extend(spot(u, 3, k) for k in (1, 4))
    # Project the long-run price off all 48 measured effects and identity.
    span = np.array([eye, *local, *ports[:12], *ports[14:26]])

    def flat(x):
        return np.r_[x.real.ravel(), x.imag.ravel()]

    price = average(costs.mean(axis=0))
    coef = np.linalg.lstsq(
        np.array([flat(x) for x in span]).T, flat(price), rcond=1e-12
    )[0]
    diff = price - np.einsum("i,ijk->jk", coef, span)
    diff = (diff + diff.conj().T) / 2
    # Spectral norm bounds both extreme eigenvalues. Identity in the span fixes trace.
    diff /= np.linalg.norm(diff, ord=2)
    pair = np.stack([(eye + s * diff) / 12 for s in (1, -1)])
    assert np.min(np.linalg.eigvalsh(pair)) > -1e-12
    assert np.max(abs(np.trace(pair, axis1=1, axis2=2) - 1)) < 1e-12
    assert np.linalg.norm(sweep @ diff - diff @ sweep) > 0.1

    def read(effects, inputs):
        return np.einsum("ijk,lkj->li", effects, inputs).real

    def results(inputs):
        raw = read(ports, inputs).reshape(2, 2, 14)
        rates = raw[:, 1] - raw[:, 0]
        decoder = np.array(data["decoder"]) / data["unit"]
        pred = np.c_[np.ones(2), rates[:, :12]] @ decoder.T
        visits = read(costs, inputs)
        return pred, np.c_[visits.mean(1), visits[:, 2] - visits[:, 0], rates[:, 12:]]

    assert np.max(abs(np.diff(read(span, pair), axis=0))) < 1e-12
    pred, before = results(pair)
    assert np.max(abs(pred[0] - pred[1])) < 1e-12
    assert -0.03957 < before[0, -1] - before[1, -1] < -0.03956
    stationary = np.stack([average(x) for x in pair])
    assert np.max(abs(sweep @ stationary @ sweep.conj().T - stationary)) < 1e-12
    pred, after = results(stationary)
    assert np.max(abs(pred - after)) < 1e-8
    assert np.max(abs(after[:, 0] - read([price], pair).ravel())) < 1e-12
    assert 0.35156 < after[0, 0] - after[1, 0] < 0.35158
    assert abs(after[0, -1] - after[1, -1]) > 0.001
