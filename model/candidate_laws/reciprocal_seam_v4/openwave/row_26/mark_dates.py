"""From fixed-stop colour reports to the weighted energy of unlabelled launches."""

from functools import cache
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from . import mark_crossing as c

marks = c.dark.marks
OUT = Path(__file__).with_suffix(".json")
N = 960
SIZE = 404
TAP = 200
STOPS = (360, 408)
# Width and pairs of (shift in sweeps, real amplitude).
CASES = (
    (1 / 80, ((-30, 1),)),
    (1 / 80, ((0, 1),)),
    (1 / 80, ((30, 1),)),
    (1 / 160, ((0, 1),)),
    (1 / 80, ((0, 1), (6, 0.75))),
    (1 / 80, ((0, 1), (6, -0.75))),
)


def hermitian(x):
    return (x + x.conj().T) / 2


def forms(size):
    """Two open matchings. All data have a blank collar."""
    x = np.arange(size)
    z = np.eye(size)
    step = np.diag(np.ones(size - 1), k=1)
    even = c.A * z + c.C * z[x ^ 1]
    swap = x.copy()
    swap[1:-1] = ((swap[1:-1] - 1) ^ 1) + 1
    odd = c.A * z + c.C * z[swap]
    F = odd @ even
    Q = hermitian((step - step.T) @ odd.conj().T / c.A)
    cell = x // 2 - (size - 4) // 4
    L = (cell[:, None] + cell[None, :]) * Q / 2
    return even, F, Q, L


def parts(x):
    """One weighted score per detector setting on the one-mark sector."""
    i, j = np.indices(x.shape)
    yield np.diag(np.diag(x))
    yield x.real - np.diag(np.diag(x.real))
    for d in (1, 2):
        yield 1j * x.imag * (abs(i - j) == d)


@cache
def panels():
    _, F, _, L = forms(SIZE)
    return [
        [csr_matrix(x) for x in parts(y)] for y in (hermitian(F), hermitian(-1j * F), L)
    ]


def readings(packet):
    """Each entry averages a product of scores measured on the same copy."""
    R, S, L = panels()
    p = 1 / (1 + np.vdot(packet, packet).real)
    left = [x @ packet for x in R]
    right = [(x @ packet.T).T for x in R]

    def mixed(i, x):
        return [
            float(p * np.vdot(left[i], (x @ packet.T).T).real),
            float(p * np.vdot(right[i], x @ packet).real),
        ]

    out = [
        dict(settings=[i, j], sine=mixed(i, S[j]), moment=mixed(i, L[j]))
        for i in (1, 3)
        for j in (0, 1, 2)
    ]
    return dict(blank=float(p), products=out)


def recover(data, stop):
    p = data["blank"]
    price = -N * sum(sum(pair["sine"]) for pair in data["products"]) / p
    correction = sum(sum(pair["moment"]) for pair in data["products"]) / (2 * p)
    label = marks.ORIGIN + stop / N
    return dict(
        price=price,
        correction=correction,
        energy=label * price + correction,
        date=label + correction / price if price else None,
    )


def source(width, pieces):
    idx = np.arange(318, 403)
    g = np.zeros(len(idx))
    for offset, weight in pieces:
        stamps, values = marks.shape(width, N, offset / N)
        g[stamps - idx[0]] += weight * values
    return idx, g


def signs(idx, g):
    dates = np.arange(idx[0] - 1, idx[-1] + 2)
    p, mean = marks.launch(idx, g, dates, marks.blank())
    power = marks.read(N, p, marks.probabilities(p, mean)["agree"])
    return [float(pi / N * (power @ (marks.ORIGIN + dates / N) ** k)) for k in (0, 1)]


@cache
def evolution(stop):
    v = np.zeros((SIZE, 2), complex)
    v[TAP : TAP + 4] = marks.guide.PILOTS
    history = {stop: v}
    for k in range(1, 91):
        for sign in (-1, 1):
            history[stop + sign * k] = c.dark.mark_echo.sweep(
                history[stop + sign * (k - 1)], reverse=sign > 0
            )
    return history


def run(width, pieces):
    idx, g = source(width, pieces)
    trials = []
    for stop in STOPS:
        states = np.stack([evolution(stop)[j] for j in idx], axis=1)
        packet = sqrt(pi) * (states[:, :, 0] * g) @ states[:, :, 1].T
        assert not np.any(packet[np.r_[:4, SIZE - 4 : SIZE]]) and not np.any(
            packet[:, np.r_[:4, SIZE - 4 : SIZE]]
        )
        data = readings(packet)
        trials.append(dict(stop=stop, records=data, **recover(data, stop)))
    return dict(width=width, settings=pieces, appointments=trials, signs=signs(idx, g))


def report():
    return dict(
        scope="Simulated fixed-stop sign products on E,D paths. Unit load, supplied tap origin and sweep calibration.",
        N=N,
        trials=[run(*case) for case in CASES],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
