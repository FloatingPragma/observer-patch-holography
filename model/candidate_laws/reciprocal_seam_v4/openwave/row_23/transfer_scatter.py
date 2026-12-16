"""Charged and neutral on the four matched splits, with a shared-turn phase check."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import scale_action, transfer_edge as edge

OUT = Path(__file__).with_suffix(".json")
Z = np.array([1, 1j, -1, -1j])


def singles(record):
    b, g, common = scale_action.decode(record)
    assert abs(common - g[0]) < 1e-12
    d = 2 * b[0]

    def gate(price):
        return expm(-1j * np.array([[common, -g[0]], [-g[0], common + price]]))

    return gate(d), gate(0), d


def contact(cells, sweep, charged, neutral):
    """Identify the turn relative to two disjoint paths by terminal rates alone."""
    lower, u = charged, neutral
    inputs = [cells.index(c) for c in [(2, 3), (3, 2)]]
    ref = [cells.index(c) for c in [(0, 4), (4, 0)]]
    records = (
        abs(
            (
                sweep[inputs, ref, None, None]
                + sweep[np.ix_(inputs, inputs)][:, :, None] * Z
            )
            / sqrt(2)
        )
        ** 2
    )
    bypass = np.array(
        [
            lower[1, 0] * lower[0, 1] * u[0, 0] * u[1, 0],
            lower[0, 0] * lower[1, 0] * u[1, 0] * u[0, 1],
        ]
    )
    product = bypass.conj() * lower.diagonal() * u.diagonal()[::-1]
    assert min(abs(product)) > 2 / 17
    return (records @ Z.conj()) / (2 * product[:, None]), records.tolist()


def pilot_sweep(cells, lower, u, d, meeting):
    """One predicted sweep in the two labels' parity basis, including end waits."""
    step = np.eye(len(cells), dtype=complex)
    for parity in (0, 1):

        def outputs(i, gate, price):
            j = i + 1 - 2 * ((i - parity) % 2)
            if not 0 <= j < 8:
                return [(i, np.exp(-1j * price * (i % 2)))]
            return [(a, gate[a % 2, i % 2]) for a in (i, j)]

        turn = np.zeros_like(step)
        for j, (x, y) in enumerate(cells):
            if abs(x - y) == 1 and min(x, y) % 2 == parity:
                for a, b in [(x, y), (y, x)]:
                    turn[cells.index((a, b)), j] = meeting[a % 2, x % 2]
            else:
                for a, c in outputs(x, lower, d):
                    for b, h in outputs(y, u, 0):
                        turn[cells.index((a, b)), j] = c * h
        step = turn @ step
    return step


def modes(lower, u, h, lam, k):
    """Free cell factors z, h/z and parities. Small, incident, reflected, large."""
    dl, du = np.linalg.det(lower) ** 2, np.linalg.det(u) ** 2

    def trace(g, z):
        return np.array([g[0, 1] ** 2 * z, sum(g.diagonal() ** 2), g[0, 1] ** 2 / z])

    a, b = trace(lower, 1), trace(u, h)
    t = (lam * a - dl * b) / (lam - dl * du / lam)
    poly = np.convolve(t, t - a)
    poly[2] += dl
    roots = sorted(np.roots(poly[::-1]), key=abs)
    if abs(roots[2] - np.exp(1j * k)) < abs(roots[1] - np.exp(1j * k)):
        roots[1], roots[2] = roots[2], roots[1]
    assert abs(roots[1] - np.exp(1j * k)) < 1e-10 and abs(abs(roots[2]) - 1) < 1e-10
    assert abs(roots[0]) < 0.3 and abs(roots[3]) > 3

    def spin(g, z, val):
        m = (g * np.array([[1, 1 / z], [z, 1]])) @ g
        x = np.array([m[0, 1], val - m[0, 0]])
        x /= np.linalg.norm(x)
        assert max(abs(m @ x - val * x)) < 1e-10
        return x

    for z in roots:
        v = t @ np.array([1 / z, 1, z])
        yield z, h / z, spin(lower, z, v), spin(u, h / z, lam / v)


def solve(waves, lower, u, lam, meeting):
    def defect(j, side):
        z, w, x, y = waves[j]
        xx, yy = lower @ x, u @ y
        i = side
        k = 1 - i
        left = np.eye(2)[:, i]
        right = np.eye(2)[:, k]
        return np.r_[
            (meeting @ left) * x[i] * y[k] - left * xx[i] * yy[k],
            ((meeting @ right) * xx[k] * yy[i] - lam * right * x[k] * y[i])
            / (w if i else z),
        ]

    matrix = np.column_stack([defect(2, 0), defect(3, 0), defect(1, 1), defect(0, 1)])
    r, e, s, d = np.linalg.solve(matrix, -defect(1, 0))
    return np.array([[0, 1, r, e], [d, s, 0, 0]]), matrix


def panel(row, cells, sweep, lower, u, d, meeting):
    trial = row["matched"]
    h = np.exp(1j * (pi - trial["pitch_change"]))
    k = trial["lower_pitch"]
    lam = np.exp(-1j * (row["frequency"] + d))
    waves = list(modes(lower, u, h, lam, k))
    coeff, mat = solve(waves, lower, u, lam, meeting)
    assert np.linalg.norm(coeff) < 2

    def speed(j):
        z, w, _, _ = waves[j]
        p = abs(lower[0, 1]) ** 2
        a = (lower[0, 0] * lower[1, 1].conjugate()).real
        return p * z.imag / sqrt(1 - (a - p * z.real) ** 2) - w.imag / sqrt(
            4 - (1 - w.real) ** 2
        )

    speed_in, speed_out = speed(1), speed(2)
    transmitted = abs(coeff[1, 1]) ** 2
    reflected = -speed_out / speed_in * abs(coeff[0, 2]) ** 2
    assert speed_in > 0 > speed_out and abs(transmitted + reflected - 1) < 1e-10

    def profile(sol):
        def wave(i, j):
            return sum(
                z ** (i // 2) * w ** (j // 2) * x[i % 2] * y[j % 2] * sol[int(i > j)][m]
                for m, (z, w, x, y) in enumerate(waves)
            )

        v = np.array([wave(i, j) for i, j in cells])
        return v / np.linalg.norm(v)

    incoming = profile([[0, 1, 0, 0], [0, 0, 0, 0]])
    full = profile(coeff)
    interior = [j for j, (x, y) in enumerate(cells) if 0 < x < 7 and 0 < y < 7]
    assert (
        max(abs(abs((sweep @ full)[interior]) ** 2 - abs(full[interior]) ** 2)) < 1e-10
    )

    def rates(step):
        one = step @ incoming
        two = step @ one
        ix = cells.index((4, 3))
        return [abs(one[ix]) ** 2, abs(two[ix]) ** 2]

    held = rates(sweep)
    predicted = rates(pilot_sweep(cells, lower, u, d, meeting))
    assert np.allclose(held, predicted, atol=1e-12, rtol=0)
    return dict(
        line=row["line"],
        step=trial["n"],
        lower_pitch=k,
        frequency=row["frequency"],
        relative_speeds=[speed_in, speed_out],
        transmission_amplitude=[coeff[1, 1].real, coeff[1, 1].imag],
        transmit=transmitted,
        reflect=reflected,
        inverse_norm=np.linalg.norm(np.linalg.inv(mat), 2),
        held=held,
        predicted=predicted,
    )


def report():
    splits = json.loads(edge.OUT.read_text())
    price = json.loads(scale_action.OUT.read_text())
    assert (
        splits["manifest"] == price["manifest"] and splits["sites"] == price["holders"]
    )
    panels = []
    for f in (-1, 0):
        cells, sweep = edge.guide(f)
        lower, u, d = singles(price["controls"]["native"]["records"][f"uniform_{f}"])
        for label in ("native", "changed"):
            step = (
                sweep
                if label == "native"
                else pilot_sweep(cells, lower, u, d, -1j * lower)
            )
            meeting, records = contact(cells, step, lower, u)
            tests = [
                panel(row, cells, step, lower, u, d, meeting)
                for row in splits["panels"]
                if row["field"] == f
            ]
            panels.append(
                dict(
                    field=f,
                    comparison=label,
                    fringes=records,
                    relative_turn=[meeting.real.tolist(), meeting.imag.tolist()],
                    tests=tests,
                )
            )
    return dict(manifest=splits["manifest"], sites=splits["sites"], panels=panels)


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
