"""A single end comparison per stationary marker line on a tree sweep."""

from cmath import exp, phase
from itertools import product
from math import asin, cos, hypot, log, sin, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE
from ...research.free_records.box import cli
from ..consensus import steady
from . import staggered

N = 2**46
SEED = 2026121395
# 59 single lines and five mixtures, three binary rates each, five held returns.
EPS = sqrt(log(2 * 197 / 0.01) / (2 * N)) + 1e-10
PAD = 1e-10
WAIT = 3


def paths(links):
    for label in (0, 1, -3):
        sector, idx = steady.arm(label)[0]
        yield f"marker_{label}", sector, idx
    for f in (0, -1):
        sector, position, _ = staggered.book(links, f)
        yield f"path_{f}", sector, np.argsort(position).tolist()


def layers(sector):
    return [expm(-1j * sector._generator(layer)) for layer in sector.layers]


def contact(sector, idx):
    i, j = idx[:2]
    [(k, edge)] = [
        (k, e)
        for k, layer in enumerate(sector.layers)
        for e in layer
        if sector.swaps[e, i] != i
    ]
    assert sector.swaps[edge, i] == j
    return k, edge, float((sector.electric[j] - sector.electric[i]) / 2)


def numerator(p, q, odd, d, g=RATE):
    """p times the inferred multiplier after removing the common end price."""
    w = hypot(g, d)
    c, s = cos(w), sin(w) / w
    if abs(c * g * s) < 1e-9:
        raise ValueError("Need a resolved interrupted exchange")
    x = (p + q) / 2 - odd
    y = s * (g * (q - p) + 2 * d * x) / (2 * c)
    return exp(-1j * (g + d)) * (c * p - g * s * y + 1j * s * (d * p + g * x))


def infer(counts, d):
    if len(counts) != 3 or min(counts) < 0 or max(counts) > N:
        raise ValueError("Require three complete binary banks")
    p, q, odd = [n / N for n in counts]
    z = numerator(p, q, odd, d)
    radius = (
        EPS * max(abs(numerator(*signs, d)) for signs in product((-1, 1), repeat=3))
        + PAD
    )
    if p <= EPS or abs(z) <= radius:
        raise ValueError("Unresolved endpoint")
    return dict(
        angle=phase(z),
        error=asin(radius / abs(z)) + PAD,
        modulus=[max(0, abs(z) - radius) / (p + EPS), (abs(z) + radius) / (p - EPS)],
    )


def observations(vectors, sector, idx, edge):
    """One column per launch. Observe only the endpoint and its neighbour."""
    i, j = idx[:2]
    odd = (vectors - vectors[sector.swaps[edge]]) / 2
    return np.stack(
        (abs(vectors[i]) ** 2, abs(vectors[j]) ** 2, np.sum(abs(odd) ** 2, axis=0)),
        axis=1,
    )


def sample(rng, p):
    return int(rng.binomial(N, round(float(p), 10)))


def bank(rng, row, d):
    counts = [sample(rng, a) for a in row]
    return dict(yes=counts, **infer(counts, d))


def held(rng, lines, modes, sweep, i):
    """Use the training banks to select a phase-sensitive pair before the test."""
    p = np.array([row["yes"][0] / N for row in lines])
    angles = np.array([row["angle"] for row in lines])
    a = np.sqrt(p) * np.exp(1j * WAIT * angles)
    signal = abs(np.imag(a.conj()[:, None] * a[None, :]))
    j, k = map(int, np.unravel_index(np.argmax(np.triu(signal, 1)), signal.shape))
    amp = (a[j] + 1j * a[k]) / sqrt(2)
    delta = (
        sum(
            EPS / (sqrt(p[h]) + sqrt(p[h] - EPS))
            + sqrt(p[h]) * WAIT * lines[h]["error"]
            for h in (j, k)
        )
        / sqrt(2)
        + PAD
    )
    anchor = modes[i, [j, k]]
    launch = modes[:, [j, k]] @ (np.array([1, 1j]) * abs(anchor) / anchor) / sqrt(2)
    y = np.linalg.matrix_power(sweep, WAIT) @ launch
    return dict(
        pair=[j, k],
        predicted=[
            float(max(0, abs(amp) - delta) ** 2),
            float((abs(amp) + delta) ** 2),
        ],
        yes=sample(rng, abs(y[i]) ** 2),
        marked=float((p[j] + p[k]) / 2),
        reversed_sign=float(abs(a[j] - 1j * a[k]) ** 2 / 2),
    )


def experiment(sector, idx, rng):
    gates = layers(sector)
    sweep = np.linalg.multi_dot(gates[::-1])
    k, edge, d = contact(sector, idx)
    e, v = np.linalg.eig(sweep)
    pre = v
    for gate in gates[:k]:
        pre = gate @ pre
    rates = observations(pre, sector, idx, edge)
    # Reproducible labels, independent of the eigenphase convention.
    labels = [tuple(np.round(r, 6)) for r in rates]
    assert len(set(labels)) == len(e)
    order = sorted(range(len(e)), key=labels.__getitem__)
    e, v = e[order], v[:, order]
    lines = [bank(rng, rates[j], d) for j in order]
    mixed = bank(rng, rates.mean(axis=0), d)
    origin = len(gates) * sector.electric[idx[0]]
    for row, z in zip(lines, e, strict=True):
        error = abs(phase(z * np.exp(1j * (origin - row["angle"]))))
        assert error <= row["error"]
    return dict(
        sites=len(e),
        visits=len(gates),
        edge=list(sector.edges[edge]),
        count=k + 1,
        detuning=d,
        lines=lines,
        mixture=mixed,
        held=held(rng, lines, v, sweep, idx[0]),
    )


def read(mounted=False):
    info, links = staggered.wiring(mounted)
    rng = np.random.default_rng(SEED)
    return dict(
        release=info["release"],
        manifest_sha256=info["manifest_sha256"],
        seed=SEED,
        trials=N,
        radius=EPS,
        banks=["end", "neighbour", "odd"],
        held_sweeps=WAIT,
        arms={k: experiment(s, i, rng) for k, s, i in paths(links)},
        common_stock_price=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
