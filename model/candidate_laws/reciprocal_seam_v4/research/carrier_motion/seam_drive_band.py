"""The same finite repair lotteries in two signed volume filters.

Keep every quartet in the selected band, including terms with negative
frequencies. Each patch contains its own independent binary writes.
"""

import json
from collections import defaultdict
from math import pi, sqrt

import numpy as np

from . import seam_drive as d

AREA = d.CELL**2 * d.sky.V0


def tuples(h, omega):
    bins = defaultdict(list)
    for i, (x, y) in enumerate(h):
        for j, (u, v) in enumerate(h):
            bins[x + u, y + v].append((i, j))
    pairs = np.array(bins[0, 0])
    full = np.array(
        [
            (*ij, *kl)
            for key, items in bins.items()
            for ij in items
            for kl in bins[-key[0], -key[1]]
        ]
    )

    def select(x):
        e = omega[x].sum(axis=1)
        assert np.all((abs(e - 4) < 0.001) | (abs(e - 4) > 0.02))
        return x[abs(e - 4) < 0.01]

    return select(pairs), select(full)


def response(m):
    g, h0, r, rows = d.programme()
    h = np.vstack((h0[r <= 2], -h0[r <= 2]))
    h = np.vstack([h, h])
    direction = np.repeat([1, -1], len(h) // 2)
    cells = d.SIDE * m * m
    a = d.CELL / cells
    tick = a * d.sky.C0 / 3
    w = h * (2 * pi / cells)
    lam = (
        4 * np.sum(np.sin(w / 2) ** 2, axis=1)
        + 4 * np.sin((w[:, 0] - w[:, 1]) / 2) ** 2
    )
    theta = 2 * np.arcsin(np.sqrt(lam) / 6) * direction
    first, second = tuples(h, theta / tick)
    launch = np.rint(rows / (3 * sqrt(a))).astype(int)
    # Array of contributions to the mean, the covariance without conjugation
    # and the fourth cumulant on each zero-sum quartet. j is the type of row.
    pulses = {}
    for j in range(3):
        dt = round(d.DELAY / tick) if j == 2 else 0
        pref = (1 - 1j * np.tan(theta / 2)) / 2 * np.exp(-1j * theta * dt)
        pref *= 1.5 * d.GAIN * a**1.5 / (lam * AREA)
        for copy in range(2):
            c1 = np.zeros(len(h), complex)
            c2 = np.zeros((len(h), len(h)), complex)
            c4 = np.zeros(len(second), complex)
            for k in range(2):
                v = launch[j, :, k]
                n = abs(v)
                origin = g * (m * m)
                origin[:, 1 - k] += 7 * (j + 3 * copy)
                delta = w[:, k, None]
                base = pref * (2j * np.sin(delta[:, 0] / 2))
                rot = w @ origin.T
                c1 += pref * (np.exp(-1j * rot) * d.row_mean(delta, n) @ np.sign(v))
                dw = delta + delta.T
                centre = 64.5 + 3 * (n - 1)
                corr = (
                    2
                    * n
                    * np.cos(dw[:, :, None] * centre)
                    * np.sinc(3 * dw[:, :, None] * n / pi)
                    / np.sinc(3 * dw[:, :, None] / pi)
                )
                phases = np.exp(-1j * (rot[:, None, :] + rot[None, :, :]))
                c2 += np.outer(base, base) * np.sum(corr * phases, axis=2)
                # The positions drop out since the four momenta sum to zero.
                c4 -= 4 * n.sum() * np.prod(base[second], axis=1)
            pulses[j, copy] = (c1, c2, c4)
    return first, second, theta / tick, pulses


def ordered(mean, cov, cum4, second):
    # Cumulants of order three vanish on a fair shifted sign.
    i, j, k, l = second.T
    return (
        mean[i] * mean[j] * mean[k] * mean[l]
        + cov[i, j] * mean[k] * mean[l]
        + cov[i, k] * mean[j] * mean[l]
        + cov[i, l] * mean[j] * mean[k]
        + cov[k, l] * mean[i] * mean[j]
        + cov[j, l] * mean[i] * mean[k]
        + cov[j, k] * mean[i] * mean[l]
        + cov[i, j] * cov[k, l]
        + cov[i, k] * cov[j, l]
        + cov[i, l] * cov[j, k]
        + cum4
    )


def read(data, sign, patch_root, force_mean=False):
    pairs, quartets, omega, pulses = data
    square = np.zeros(len(pairs), complex)
    fourth = np.zeros(len(quartets), complex)
    for x, y, z in d.BLOCKS:
        weight = round(z * patch_root) / patch_root
        pieces = [
            (np.sign(q), pulses[j, k])
            for j, q in enumerate((x, y * sign, y * sign))
            for k in range(abs(q))
        ]
        one = sum(pol * v[0] for pol, v in pieces)
        two = sum(v[1] for pol, v in pieces)
        four = sum(v[2] for pol, v in pieces)
        if force_mean:
            two *= 0
            four *= 0
        i, j = pairs.T
        square += weight * sqrt(2) * (one[i] * one[j] + two[i, j])
        fourth += weight * (4 * pi / sqrt(3)) * ordered(one, two, four, quartets)
    # Fixed unit-frequency reference from the two analytic products on this
    # same finite frequency grid, not the all-momentum continuum amplitudes.
    a0 = 4 * 6 * (np.exp(-2) / (4 * AREA)) ** 2
    b0 = 128 * pi**2 * 90 * (np.exp(-1) / (2 * AREA)) ** 4
    a, b = square.sum(), fourth.sum()

    def at(z):
        ka, kb = (omega[t].sum(axis=1) for t in (pairs, quartets))
        return (np.cos(ka * z) @ square + (np.sin(kb * z) / kb) @ fourth) / a0

    past = at(-pi / 16)
    future = at(pi / 16)
    return {
        "square_relative": [float(a.real / a0), float(a.imag / a0)],
        "fourth_relative": [float(b.real / b0), float(b.imag / b0)],
        "orientation": float((a.conjugate() * b).imag / (a0 * b0)),
        "minus_imaginary": float(past.imag),
        "plus_imaginary": float(future.imag),
        "oriented_difference": float((future - past).imag),
    }


def make():
    tape = json.loads(d.train.RAW.read_bytes())
    assert d.sky.digest(d.sky.cf.MANIFEST) == tape["manifest_sha256"]
    assert d.train.moment(tape["flux_change_thirds"]["positive"]) == (1.5, 2.25)
    cases = []
    for m in (64, 512, 4096, 32768):
        data = response(m)
        assert [len(t) for t in data[:2]] == [6, 1602]
        positive = read(data, 1, m)
        negative = read(data, -1, m)
        control = read(data, 1, m, True)
        cases.append(
            {
                "m": m,
                "positive": positive,
                "negative": negative,
                "using_mean_only": control["orientation"],
            }
        )
    return {
        "manifest_sha256": tape["manifest_sha256"],
        "input_sha256": d.sky.digest(d.train.RAW),
        "scope": "Prepared regular torus. Wick powers of the modes through 2. Zero planar sum, frequency 4 +/- .01. Finite filter, no causal interpretation.",
        "pairs": 6,
        "quartets": 1602,
        "cases": cases,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
