"""Infer two stationary lines from the contact, then challenge a three-seat launch."""

import json
from math import cos, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from . import transfer_scatter as sc

OUT = Path(__file__).with_suffix(".json")
PULSE = np.exp(-1j * pi / 6)
R = 80


def calibration(f):
    data = json.loads(sc.scale_action.OUT.read_text())
    lower, upper, d = sc.singles(data["controls"]["native"]["records"][f"uniform_{f}"])
    cells, sweep = sc.edge.guide(f)
    meeting, _ = sc.contact(cells, sweep, lower, upper)
    return lower, upper, d, meeting


def match(lower, upper, d, meeting, sign, omega):
    a = (lower[0, 0] * lower[1, 1].conjugate()).real
    p = abs(lower[0, 1]) ** 2
    c = cos(omega)
    poly = [
        p * p - p * c + 0.25,
        -2 * a * p + (a - p) * c + 0.5,
        c * c + a * c + a * a - 0.75,
    ]
    rho = sign * np.exp(-0.5j * (omega + d))
    lam = rho**2

    def spin(g, z, t):
        m = (g * np.array([[1, 1 / z], [z, 1]])) @ g
        v = np.array([m[0, 1], t - m[0, 0]])
        return v / np.linalg.norm(v)

    columns, waves = [], []
    for x in sorted(np.roots(poly), key=lambda x: x.imag):
        z = max(np.roots([1, -2 * x, 1]), key=abs)
        w = -1 / z
        dl = np.linalg.det(lower) ** 2
        a1 = sum(lower.diagonal() ** 2) + 2 * lower[0, 1] ** 2 * x
        a2 = sum(upper.diagonal() ** 2) - 2 * upper[0, 1] ** 2 * x
        t = (lam * a1 - dl * a2) / (lam - dl * np.linalg.det(upper) ** 2 / lam)
        u, v = spin(lower, z, t), spin(upper, w, lam / t)
        h, k = lower @ u, upper @ v
        source = np.array([u[0] * v[1], h[1] * k[0] / z / rho])
        arrival = np.array([h[0] * k[1], rho * u[1] * v[0] / z])
        columns.append(meeting @ source - arrival)
        waves.append((z, w, u, v, h, k))
    return np.column_stack(columns), waves, rho


def pole(gates, sign):
    def det(omega):
        return np.linalg.det(match(*gates, sign, omega)[0]).real

    omega = brentq(det, 0.88, 0.96, xtol=1e-14)
    matrix, waves, rho = match(*gates, sign, omega)
    coeff = np.linalg.svd(matrix)[2][-1].conj()
    assert np.linalg.norm(matrix @ coeff) < 1e-10 and min(abs(t[0]) for t in waves) > 2

    def at(i, j):
        def part(z, w, u, v, h, k):
            if i < j:
                return z ** (i // 2) * w ** (j // 2) * u[i % 2] * v[j % 2]
            return z ** (-i // 2) * w ** (-j // 2) * h[i % 2] * k[j % 2] / rho

        return coeff @ [part(*wave) for wave in waves]

    v = {(i, r): at(i, i + r) for i in (0, 1) for r in range(-R, R + 1) if r}
    norm = sqrt(sum(abs(z) ** 2 for z in v.values()))
    return omega, rho, {key: v0 / norm for key, v0 in v.items()}


def launch(f, lower, upper, meeting):
    sites, base, i = sc.edge.pair.source(f)
    g = sc.edge.Sector(
        base.edges, dict.fromkeys(sites, 0) | {sites[0]: 5, sites[1]: 4}, base.fluxes[i]
    )
    cells = [
        tuple(sites.index(g.owners[word.index(t)]) for t in (5, 4)) for word in g.words
    ]
    answers = []
    for sign in (-1, 1):
        s = sign * PULSE
        v = np.zeros(56, complex)
        v[cells.index((4, 3))] = 1
        v[[cells.index((4, 5)), cells.index((5, 4))]] = s * meeting[0].conj()
        v /= sqrt(2)
        both = cells.index((5, 4))
        rates = []
        for n in range(4):
            p = abs(g.evolve(n, v)) ** 2
            rates.append(
                [p[both], sum(r for r, (x, _) in zip(p, cells, strict=True) if x == 5)]
            )
        # Via (5,3) then (5,4), or via (4,5) twice.
        a = meeting[1, 1] * lower[1, 1] * upper[0, 1] * lower[1, 0] * upper[1, 1]
        b = meeting[1, 0] * lower[0, 0] * upper[1, 1]
        answers.append(dict(sign=sign, rates=rates, forecast=abs(a + s * b) ** 2 / 2))
    return answers


def report():
    prior = json.loads(sc.edge.OUT.read_text())
    data = []
    for f in (-1, 0):
        gates = calibration(f)
        lines = []
        for sign in (-1, 1):
            omega, rho, v = pole(gates, sign)
            weight = abs(v[0, -1]) ** 2
            lines.append(
                dict(
                    sign=sign,
                    omega=omega,
                    sharp=weight,
                    pulse=[weight * (1 + s * (PULSE / rho).real) for s in (-1, 1)],
                )
            )
        # This comparison is held out of the pole search.
        beats = []
        for row in prior["panels"]:
            if row["field"] == f:
                start, _, end = np.array(row["base"]["rates"]) @ sc.Z.conj()
                beats.append(-np.angle(end / start))
        data.append(
            dict(
                field=f,
                lines=lines,
                gap=lines[1]["omega"] - lines[0]["omega"],
                held_gap=beats[0] - beats[1],
                launch=launch(f, gates[0], gates[1], gates[3]),
            )
        )
    return dict(manifest=prior["manifest"], sites=prior["sites"], panels=data)


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
