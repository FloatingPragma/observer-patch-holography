"""Determine the full six-holder sweep action by continuing its registered visits."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import bridge_response as bridge
from . import local_join as j


def sectors(s):
    """Split the existing six-holder inventory by conserved neutral swaps and reversal."""
    neutral = np.zeros((90, 90))
    for i, word in enumerate(s.words):
        for a, b in combinations([k for k, label in enumerate(word) if label != 5], 2):
            y = list(word)
            y[a], y[b] = y[b], y[a]
            neutral[s.words.index(tuple(y)), i] += 1
    flip = np.eye(90)[[s.words.index(w[::-1]) for w in s.words]]
    code = 3 * neutral + flip
    values, vectors = np.linalg.eigh(code)
    keys = np.rint(values).astype(int)
    np.testing.assert_allclose(keys, values, atol=1e-12, rtol=0)
    h = np.stack([s._generator(g) for g in s.layers])
    np.testing.assert_allclose(code @ h, h @ code, atol=1e-13, rtol=0)
    for key in np.unique(keys):
        v = vectors[:, keys == key]
        block = v.T @ h @ v
        assert abs(h @ v - v @ block).max() < 1e-12
        yield int(key), v, block


def follow(h):
    """Cover (0,1] without tracking eigenvectors across a phase cut."""
    n = h.shape[1]
    slopes = np.linalg.eigvalsh(h.sum(axis=0))
    assert np.diff(slopes).min() > 0.038
    rates, basis = np.linalg.eigh(h)
    assert np.sum(np.max(abs(rates), axis=1)) < 9
    # Up to 0.0001 the linear approximation has separated normal disks.
    t = 0.0001
    checked = 0
    while True:
        blocks = (basis * np.exp(-1j * t * rates)[:, None, :]) @ basis.transpose(
            0, 2, 1
        )
        u = blocks[2] @ blocks[1] @ blocks[0]
        z, y = np.linalg.eig(u)
        assert np.max(np.linalg.norm(u @ y - y * z, axis=0)) < 1e-12
        gap = np.min(abs(z[:, None] - z) + np.eye(n))
        assert gap > 3e-6
        checked += 1
        if t == 1:
            break
        t = min(1.0, t + gap / 21)
    q = (-np.angle(z)) % (2 * np.pi)
    turns = int(round((np.trace(h.sum(axis=0)) - sum(q)) / (2 * np.pi)))
    assert 0 <= turns < n
    q[np.argsort(q)[:turns]] += 2 * np.pi
    assert abs(q.sum() - slopes.sum()) < 1e-10 and np.ptp(q) < 2 * np.pi
    a = (y * q) @ y.conj().T
    assert np.linalg.norm(expm(-1j * a) - u) < 1e-10
    return a, dict(size=n, turns=turns, lines=np.sort(q).round(8).tolist()), checked


def source(s):
    price = np.zeros((90, 90), complex)
    summary = {}
    for key, v, h in sectors(s):
        a, info, steps = follow(h)
        assert steps < 10000
        price += v @ a @ v.T
        summary[str(key)] = info
    return price, summary


def read(mounted=False):
    raw = Path(j.__file__).with_suffix(".json").read_bytes()
    bank = json.loads(raw)
    route = j.f.e.m.route(12, mounted)
    assert bank["manifest"] == j.f.e.m.source(mounted)[0]["manifest_sha256"]
    for key, n in [("holders", 6), ("priorities", 5)]:
        assert bank[key] == route[key][:n]
    s, a, v, words = j.setup()
    k, q, steps, wait, _ = j.controls(s, a, v)
    price, summary = source(s)
    u = steps[2] @ steps[1] @ steps[0]
    np.testing.assert_allclose(expm(-1j * price), u, atol=1e-10, rtol=0)
    matrix, m = j.span(s, v, words, steps)
    launches = j.witness(matrix, k)
    joined = v.T @ price @ v
    delta = joined - k
    evals, evec = np.linalg.eigh(delta)
    w0 = v.T @ wait @ steps[1] @ steps[0] @ v
    times = ((1,), (1, 64, 2048))
    ports = [bridge.response(u, v, w0, price, k, counts=t) for t in times]
    for port in ports:
        assert port["residual"] < 1e-8
    shots = []
    # Include the very same two launch mixtures and the extremal work controls.
    for rho in (*launches, *[np.outer(x, x.conj()) for x in evec[:, [0, -1]].T]):
        w = np.diag(m.conj().T @ v @ rho @ v.T @ m).real
        stationary = np.diag(m.conj().T @ price @ m).real
        mean = np.trace(rho @ joined).real
        assert abs(w @ stationary - mean) < 1e-10
        rates = []
        for port in ports:
            p = np.trace(rho @ port["effect"]).real
            cost = 4 * port["scale"] * (p - 0.5)
            assert abs(cost - np.trace(rho @ delta)) < 1e-8
            rates.append(round(float(p), 10))
        shots.append(
            dict(
                isolated_yes=round(float(np.trace(rho @ k).real / 8), 9),
                joined_yes=round(float(mean / 8), 9),
                bridge_yes=rates,
                difference=round(float(np.trace(rho @ delta).real), 8),
            )
        )
    return dict(
        holders=bank["holders"],
        priorities=bank["priorities"],
        manifest=bank["manifest"],
        local_join_sha256=sha256(raw).hexdigest(),
        sectors=summary,
        shots=shots,
        delays=list(map(list, times)),
        scales=[r["scale"] for r in ports],
        isolated_minimum=round(float(2 * q.min()), 8),
        joined_minimum=round(float(np.linalg.eigvalsh(price)[0]), 8),
        control_width=round(float(evals[-1] - evals[0]), 8),
    )


if __name__ == "__main__":
    j.f.e.cli(read, __file__)
