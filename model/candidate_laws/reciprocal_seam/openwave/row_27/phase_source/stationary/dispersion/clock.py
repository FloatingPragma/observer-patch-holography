"""Two charge clocks on a pair of neutral, weakly opening components."""

import argparse
import json
from functools import cache
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.stress import (
    charge,
)
from ..medium.autonomous import response


HERE = Path(__file__).resolve().parent
STRENGTH = 4 * np.sqrt(3) / (81 * np.pi)
Q = np.array([-1.0, 0.0, 1.0])
CROSS = np.diag(np.kron(Q, Q))
Z = np.tile(Q, 3)
WAITS = np.arange(7)
PULSES = np.pi * np.array([1 / 2, -1 / 2, 1 / 3, -1 / 3])


@cache
def isolated():
    _, blocks, _, h, u, labels = charge.assembly()
    H = blocks.sum(axis=0)
    np.testing.assert_allclose(h @ u, u @ H, atol=1e-12)
    observations = charge.shots(h, u, labels)
    gaps, weights, cost, *_ = charge.recover(*observations)
    X, Y = gaps
    a = weights[0, 0] / 2
    np.testing.assert_allclose(cost[0], -2 * X * a, atol=1e-12)
    values, v = np.linalg.eigh(H)
    np.testing.assert_allclose(np.diff(values), gaps, atol=1e-12)
    return H - values[0] * np.eye(3), v[:, 0], X, Y, a, values[0]


def controller(rho):
    h = isolated()[0]
    return rho * np.kron(h, np.eye(3)) + np.kron(np.eye(3), h)


def shifts(rho):
    """Second order: along the imaginary axis and real emission terms."""
    _, _, X, Y, a, _ = isolated()
    A = rho * X

    def line(d, z2):
        return 2 * d / (d * d - z2)

    def source(z2):
        return a * line(A, z2)

    def receiver(j, z2):
        return (
            a * line(X, z2),
            (1 - a) * line(Y, z2) - a * line(X, z2),
            -(1 - a) * line(Y, z2),
        )[j]

    imag = np.array(
        [
            -quad(
                lambda u: source(-u * u) * receiver(j, -u * u), 0, np.inf, epsabs=1e-14
            )[0]
            / (2 * np.pi)
            for j in range(3)
        ]
    )
    real = np.array([0, -a * source(X * X), -(1 - a) * source(Y * Y)])
    coeff = np.array(
        [
            -a * a / (A + X),
            a * a / (X - A) - a * (1 - a) / (A + Y),
            a * (1 - a) / (Y - A),
        ]
    )
    np.testing.assert_allclose(imag + real, coeff, atol=1e-13, rtol=0)
    return dict(
        imag=imag.tolist(),
        downward=real.tolist(),
        levels=coeff.tolist(),
        fractional=((coeff[1:] - coeff[0]) / [X, X + Y]).tolist(),
    )


def poles(rho, j):
    H = controller(rho)
    e = np.linalg.eigvalsh(H)
    cost = np.linalg.eigvalsh(H + j * CROSS)
    _, _, X, Y, *_ = isolated()
    selected = np.array([np.argmin(abs(e - w)) for w in (X, X + Y)])
    assert all(np.partition(abs(e - e[t]), 1)[1] > 2 * abs(j) for t in selected)
    return cost[selected] - cost[0], cost[0]


def step(h, t):
    values, u = np.linalg.eigh(h)
    return (u * np.exp(-1j * values * t)) @ u.T


def beats(rho, j, pieces=2000, power=128, length=400):
    """Kick first. Ramp both openings, wait, undo the ramp schedule, read B."""
    h = controller(rho)
    _, v, X, Y, *_ = isolated()
    start = np.kron(v, v)
    ramp = np.eye(9, dtype=complex)
    d = power ** (np.cos(np.pi * (np.arange(pieces) + 0.5) / (2 * pieces)) ** 2)
    for drive in d:
        ramp = step(drive * h + j * CROSS, length / pieces) @ ramp
    gates = [ramp.T @ step(h + j * CROSS, t) @ ramp for t in WAITS]
    exact, energy = poles(rho, j)
    records = []
    for idx, score in enumerate((Z, Z**2)):
        states = np.exp(1j * np.outer(PULSES, score)) * start
        raw = abs(np.array(gates) @ states.T) ** 2
        bins = raw.transpose(0, 2, 1) @ np.eye(3)[Z.astype(int) + 1]
        means = bins @ (Q ** (idx + 1))
        a, b, c, d = means.T
        impulse = 2 * (c - d) / np.sqrt(3) - (a - b) / 2
        middle = impulse[1:3]
        cosine = middle @ (impulse[:2] + impulse[2:4]) / (2 * (middle @ middle))
        gap = np.arccos(cosine)
        withheld = impulse[4:] + impulse[2:-2] - 2 * cosine * impulse[3:-1]
        records.append(
            dict(
                bins=bins.tolist(),
                impulse=impulse.tolist(),
                gap=gap,
                pole=exact[idx],
                fractional=gap / [X, X + Y][idx] - 1,
                withheld=max(abs(withheld)),
            )
        )
    return dict(
        rho=rho,
        j=j,
        pieces=pieces,
        power=power,
        length=length,
        ground=energy,
        lines=records,
    )


def spectrum(j):
    """Position and visibility of both bright lines in the resonant control."""
    c, u = np.linalg.eigh(controller(1) + j * CROSS)
    power = (u.T @ (Z * u[:, 0])) ** 2
    keep = power > 1e-4
    assert sum(keep) == 2
    return dict(j=j, gaps=(c[keep] - c[0]).tolist(), powers=power[keep].tolist())


class Plane:
    """Perform the vertical Fourier integral first, then Gauss panels."""

    def __init__(self, n):
        x, w = np.polynomial.legendre.leggauss(16)
        self.t = np.pi * ((1 + x) / 2 + np.arange(n)[:, None]).ravel() / n
        s = np.sin(self.t / 2)
        d = s * np.sqrt(3 + s * s)
        self.r = np.cos(self.t / 2) / (1 + s * s + d)
        self.weight = np.tile(w, n) / (8 * n * d)

    @cache
    def __getitem__(self, key):
        i, j = key
        return self.weight @ (np.cos(self.t * (i + j / 2)) * self.r ** abs(j) - 1)


def geography(n):
    p = Plane(n)
    _, x, table = response.prior.source()
    np.testing.assert_allclose(
        table @ x @ response.g.B / 3, np.outer(Q, [0, -4 / np.sqrt(3)]), atol=1e-14
    )
    rows = []
    for xy in [[32, 0], [64, 0], [128, 0], [0, 64], [-48, 96], [47, 128]]:
        r = np.array(xy)
        R = np.linalg.norm(r @ response.g.B)
        kernel = np.array(
            [[response.g.potential(p, u, v + 3 * r) for v in x] for u in x]
        )
        v = (table @ kernel @ table.T) * R**2 / (54 * STRENGTH)
        aim = 1 - 2 * ((r @ response.g.B)[1] / R) ** 2
        rows.append(
            dict(
                offset=xy,
                expected=aim,
                measured=Q @ v @ Q / 4,
                error=max(abs(v - np.outer(Q, Q) * aim).ravel()),
            )
        )
    return rows


def run():
    _, _, X, Y, a, W = isolated()
    rows = geography(128)
    fine = geography(256)
    assert (
        max(
            abs(x[k] - y[k])
            for x, y in zip(rows, fine, strict=True)
            for k in ("measured", "error")
        )
        < 1e-7
    )
    return dict(
        horizontal=STRENGTH,
        gaps=[X, Y],
        work=W,
        oscillator=a,
        cross=fine,
        coefficients={str(rho): shifts(rho) for rho in (2, 0.9)},
        clocks=[beats(2, 0), beats(2, 0.04), beats(2, 0.01), beats(0.9, 0.04)],
        resonance=[spectrum(j) for j in (0.04, 0.01)],
    )


def verify(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for key in x:
            verify(x[key], y[key])
    elif isinstance(x, list):
        for a, b in zip(x, y, strict=True):
            verify(a, b)
    else:
        np.testing.assert_allclose(x, y, rtol=2e-10, atol=5e-9)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    data = run()
    if parser.parse_args().verify:
        verify(data, json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified both clocks, neutral prices, resonance and dispersion coefficients."
        )
    else:
        print(json.dumps(data, allow_nan=False, indent=2))
