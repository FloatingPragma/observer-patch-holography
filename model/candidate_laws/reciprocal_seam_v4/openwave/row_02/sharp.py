"""Recover stationary recoil from sharp starts without launching a stationary mode."""

from hashlib import sha256
from itertools import combinations
import json
from math import ceil, cos, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ..rest_reference import beat
from ...research.free_records.box import cli
from . import recoil as r
from .pair import TRIALS, mean

SIGNS = ("even_phase", "odd_phase")
PAIRS = tuple(combinations(range(3), 2))
SEED = r.SEED + 3
# 12 panels, two signs, six return means and 3 x 4 impulse means per sign.
ERROR = sqrt(2 * log(1024 / .01) / TRIALS) + 1e-9
FREQ = 2.1e-10


def gaps(phases):
    return np.array([phases[j] - phases[i] for i, j in PAIRS])


def waits(line):
    """Convolve three-point positive wait distributions, one per within-sign gap."""
    p = np.ones(1)
    for name in SIGNS:
        for d in gaps(line[name]):
            m = ceil(pi / (2*d))
            h = np.zeros(2*m + 1)
            h[0] = h[-1] = 1
            h[m] = -2*cos(m*d)
            if h[m] < 0:
                raise ValueError("Invalid wait weights")
            p = np.convolve(p, h/h.sum())
    if len(p) > 25 or abs(sum(p) - 1) > 1e-13:
        raise ValueError("Wait outside the declared range")
    return p


def reader(s):
    """Each terminal sign compares the two neutral orders at fixed charge."""
    rows = []
    for sign in (1, -1):
        for i in beat.PATH:
            row = []
            for word in s.words:
                w = [word[k] for k in beat.PATH]
                orientation = 1 if w.index(4) < w.index(0) else sign
                row.append(orientation / sqrt(2) if word[i] == 5 else 0)
            rows.append(row)
    return np.array(rows)


def counts(rng, probs):
    assert min(probs) >= 0 and abs(sum(probs) - 1) < 1e-12
    grid = np.round(probs, 10)
    grid[np.argmax(grid)] += 1 - sum(grid)
    return rng.multinomial(TRIALS, grid).tolist()


def trial(t, line, rng):
    s, x, _, _, _ = r.booking(t)
    u = r.sweep(s)
    response = reader(s)
    v = s.launch()
    returns = [
        counts(rng, abs(response @ np.linalg.matrix_power(u, n) @ v)**2)
        for n in range(1, 7)
    ]
    weights = waits(line)
    # Average probabilities over a classical draw of the pre-pulse delay.
    histories = np.stack([np.linalg.matrix_power(u, n) @ v for n in range(len(weights))])
    impulse = []
    for n in (1, 2, 3):
        analyse = response @ np.linalg.matrix_power(u, n)
        bank = []
        for q in r.KICKS:
            turns = histories * np.exp(1j*q*x)
            p = weights @ (abs(turns @ analyse.T)**2)
            bank.append(counts(rng, p))
        impulse.append(bank)
    return dict(returns=returns, impulse=impulse)


def solve(a, b, error):
    """Coefficient intervals with an explicit check on the left inverse."""
    left = np.linalg.pinv(a)
    if np.max(abs(left @ a - np.eye(3))) > 1e-12:
        raise ValueError("Transition frequencies do not separate")
    value = left @ b
    radius = np.sum(abs(left), axis=1)*error + 1e-10
    return list(zip(value - radius, value + radius, strict=True))


def positive_weights(products):
    if any(low <= 0 for low, _ in products):
        raise ValueError("Unresolved stationary population")
    # Products are 01, 02, 12. Each pair fixes the missing label.
    weights = []
    for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
        a, b, c = products[i], products[j], products[k]
        weights.append([sqrt(a[0]*b[0]/c[1]), sqrt(a[1]*b[1]/c[0])])
    if sum(w[0] for w in weights) > 1 or sum(w[1] for w in weights) < 1:
        raise ValueError("Inconsistent stationary populations")
    return weights


def decode(raw, phases, sign, site):
    """Inputs are counts, frequency gaps and the initial lower location."""
    d = gaps(phases)
    where = 3*sign + site
    returns = [mean(row, tuple(int(i == where) for i in range(6)))
               for row in raw["returns"]]
    if len(returns) != 6 or len(raw["impulse"]) != 3:
        raise ValueError("Incomplete delay series")
    m = np.cos(np.outer(range(1, 7), d)) - 1
    weights = positive_weights(solve(m, np.array(returns) - .5, ERROR + 6*FREQ))
    position = tuple(x if s == sign else 0 for s in range(2) for x in (-1, 0, 1))
    gains = []
    for bank in raw["impulse"]:
        a, b, c, e = [mean(row, position) for row in bank]
        gains.append(a - b + (1-sqrt(2))*(c-e)/2)
    # Three coherences, each bounded by the residual delay transform.
    err = (1 + sqrt(2))*ERROR + 6*24*FREQ + 9*FREQ
    matrix = np.sin(np.outer(range(1, 4), d))
    coefficients = solve(matrix, gains, err)
    low = high = 0.0
    for j in (0, 1):
        dx = (weights[0][0] - weights[j+1][1], weights[0][1] - weights[j+1][0])
        if dx[0] <= 0 <= dx[1]:
            raise ValueError("Indistinguishable mode weights")
        values = [2*b/x for b in coefficients[j] for x in dx]
        low += min(values)*sin(d[j]) - 2*FREQ
        high += max(values)*sin(d[j]) + 2*FREQ
    return dict(weights=weights, signed_gain=gains, first_response=[float(low), float(high)])


def read(mounted=False):
    if mounted:
        raise ValueError("This replay uses the deposited Level 202 records")
    lines = json.loads(Path(beat.__file__).with_suffix(".json").read_bytes())
    source = (beat.BASE / "long_13952.json").read_bytes()
    data = json.loads(source)
    assert sha256(source).hexdigest() == lines["source_sha256"]
    assert data["manifest_sha256"] == lines["manifest_sha256"]
    rng = np.random.default_rng(SEED)
    panels = {}
    for key, t in sorted(data["panels"].items()):
        line = lines["panels"][key]
        raw = trial(t, line, rng)
        site = int(t["charge_A"] == -3)
        recovered = [decode(raw, line[name], i, site) for i, name in enumerate(SIGNS)]
        triple = next(a for a in data["examples"] if key in a["panels"])
        panels[key] = dict(
            owners=triple["owners"], footprint=triple["footprint"], raw=raw,
            recovered=recovered, waits=waits(line).tolist(),
        )
    return dict(
        release=lines["release"], run=data["run"], manifest_sha256=lines["manifest_sha256"],
        source_sha256=lines["source_sha256"], trials=TRIALS, seed=SEED, error=ERROR,
        panels=panels, electron_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
