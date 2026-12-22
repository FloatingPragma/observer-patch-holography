"""Fixed angular prediction versus a specified inverse-length frequency law."""

import json
from math import pi, sqrt
import numpy as np
from ...unison_loom import balance
from ...unison_reply import packet
from . import read, runs

MESH = 32768


def series(omega):
    # At the first close F=1. An initial displacement after the drift
    # fixes the half-step phase. This form also covers omega=pi.
    v = np.cos(np.asarray(omega))
    out = [np.ones_like(v), 2 * v - 1]
    for _ in range(2, 25):
        out.append(2 * v * out[-1] - out[-2])
    return np.stack(out, axis=-1)


def profile(data, amplitude, length):
    grid = np.linspace(0, pi, MESH + 1)
    result = np.zeros(len(grid))
    individual = []
    for row, a, d in zip(data, amplitude, length, strict=True):
        norm2 = np.sum((row - a * series(grid / d)) ** 2, axis=1)
        result += norm2
        individual.append(float(grid[norm2.argmin()] / d))
    t = np.arange(25)
    lipschitz = np.linalg.norm(np.outer(amplitude / length, t * (t + 1)))
    allowance = lipschitz * pi / (2 * MESH)
    cost = float(result.min())
    return dict(
        best_grid=float(grid[result.argmin()]),
        minimum_grid=cost,
        allowance=float(allowance),
        lower=max(0, sqrt(cost) - allowance) ** 2,
        individual=individual,
    )


def report():
    rows = [[] for _ in range(6)]
    for (key, n, k, s), (name, (i, t, h)) in zip(
        runs.cases(), runs.load(), strict=True
    ):
        if name != key:
            raise ValueError("key")
        if n < 97 or k == 6:
            continue
        rows[k].append(s * t["close"][:25])
    np.testing.assert_array_equal([len(row) for row in rows], [8] * 6)
    c = balance.loops(i, balance.design(i)[0])
    values, basis = np.linalg.eigh(c @ c.T)
    group = [5 - sqrt(5), 6.0, 5 + sqrt(5)]
    bands = [basis[:, abs(values - x) < 1e-8] for x in group]
    frequency = 2 * np.arcsin(np.sqrt(np.array(group) / 30))
    fitted = []
    mean = []
    lengths = []
    power = []
    for route, block in zip(runs.PATHS[:6], rows, strict=True):
        f = read.path(route, runs.base.PAIRS)
        projected = [b @ (b.T @ f) for b in bands]
        power.append([float(v @ v) for v in projected])
        v = projected[0]
        fitted.append(np.linalg.norm(v))
        mean.append(np.mean(block, axis=0) @ v / fitted[-1])
        lengths.append(len(route) - 1)
        check = (
            f
            - sum(projected)
            + sum(
                np.outer(series(w), p)
                for w, p in zip(frequency, projected, strict=True)
            )
        )
        np.testing.assert_allclose(check, read.prediction(c, f, True), atol=1e-11)
    data = np.array(mean)
    strength = np.array(fitted)
    length = np.array(lengths)
    fixed = float(np.sum((data - np.outer(strength, series(frequency[0]))) ** 2))
    inverse = profile(data, strength, length)
    common = profile(data, strength, np.ones_like(length))
    return dict(
        receipt=packet.digest(runs.BOOK),
        n=sum(map(len, rows)),
        lengths=lengths,
        projected_power=power,
        frequency=frequency.tolist(),
        fixed_rss=fixed,
        fixed_chi2=fixed * 8 / 3,
        df=data.size,
        mesh=MESH,
        inverse=inverse,
        common=common,
        projection=data.tolist(),
        log_gain_lower=float((inverse["lower"] - fixed) * 8 / 6),
        log_loss_upper=float((fixed - common["lower"]) * 8 / 6),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
