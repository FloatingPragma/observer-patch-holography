"""A length forecast from private stock counts, field replies and charge exits.

No face chart, coordinates, port pairing, colour response or native
priority table enters the inversion. Do not import the generating law.
"""

import json
from collections import deque
from itertools import combinations
from math import acos, atanh, exp, sqrt

import numpy as np

from .registration import HERE, digest

RAW = HERE / "compass_signals.json"
PLAN = HERE / "compass_forecast.json"
M = "PKVWXHYZT"
CEP = 4e-7
TEP = 1.2e-7
N = 2**48
NC = 2**51
DE = 12 * CEP
GRAM = 0.00012


def stock(rows, slots):
    c = np.array(rows) / N
    assert c.shape == (12, 12) and (c.sum(axis=1) == 1).all() and c.min() >= 0
    assert abs(c - c.T).max() < 2 * CEP
    J = np.eye(12) - np.ones((12, 12)) / 12
    vals, axes = np.linalg.eigh(J @ ((c + c.T) / 2) @ J)
    # The upper band includes every mode indistinguishable from the
    # maximum in this resolution. Do not supply its multiplicity.
    top = vals >= vals[-1] - 2 * DE
    d = int(top.sum())
    gap = vals[top].min() - vals[~top].max()
    assert gap > 0.169 and DE / (gap - DE) * 12 / d < GRAM
    u = axes[:, top] * sqrt(12 / d)
    g = u @ u.T
    a = u[slots]
    assert len(slots) == 3 and len(set(slots)) == 3 and d == 3
    least = np.linalg.eigvalsh(a @ a.T)[0]
    assert least - 3 * GRAM > 0.105
    return {
        "spectrum": vals.tolist(),
        "rank": d,
        "gap": gap,
        "directions": a.tolist(),
        "gram": (a @ a.T).tolist(),
        "least": least,
        "all_norm_error": abs(g.diagonal() - 1).max(),
    }


def complete(data):
    i, j, block = data
    a = np.full((3, 3), 0, dtype=int)
    a[np.ix_([x for x in range(3) if x != i], [x for x in range(3) if x != j])] = block
    a[i] = -a.sum(axis=0)
    a[:, j] = -a.sum(axis=1)
    assert not a.sum(axis=0).any() and not a.sum(axis=1).any()
    return a


def join(a):
    # A null identifies the opposite pointing partner of a side port.
    # The two ports with no null in their row or column form the crossing.
    if not a[0, 0] * a[1, 1] - a[0, 1] * a[1, 0]:
        return None
    left, right = np.where(a == 0)
    assert len(left) == len(set(left)) == len(set(right)) == 2
    (p,) = set(range(3)) - set(left)
    (q,) = set(range(3)) - set(right)
    table = [0] * 3
    for i, j in zip(left, right, strict=True):
        table[int(i)] = int(j)
    table[p] = q
    return int(p), table


def exits(readings):
    out = set()
    for bank in readings.values():
        assert set(bank) == set(M)
        for i, counts in bank.items():
            assert sum(counts) == 2**24
            for j, n in zip(M, counts, strict=True):
                if i != j and n > 0:
                    assert n > 2**20 and bank[j][M.index(i)] > 2**20
                    out.add(i + j)
    return out


def correspond(team):
    live = exits(team["visits"])
    links = {}
    false = []
    for i, j in combinations(M, 2):
        a = complete(team["pulses"][i + j])
        for x, y, z in ((i, j, a), (j, i, a.T)):
            entry = join(z)
            if x + y in live:
                if entry is None:
                    raise ValueError("No direction match for a measured crossing")
                links[x + y] = entry
            elif entry is not None:
                false.append(x + y)
    assert set(links) == live
    return links, false


def extend(base, links):
    # In the root basis each port at each station has a signed unit
    # coefficient. Travel words are sums in this basis, before lengths.
    axes = {base: np.eye(3, dtype=int)}
    points = {base: np.zeros(3, dtype=int)}
    queue = deque([base])
    while queue:
        i = queue.popleft()
        for j in M:
            if i + j not in links:
                continue
            step, perm = links[i + j]
            frame = np.zeros((3, 3), dtype=int)
            frame[perm] = -axes[i]
            loc = points[i] + axes[i][step]
            if j not in points:
                queue.append(j)
                points[j] = loc
                axes[j] = frame
            elif not (
                np.array_equal(points[j], loc) and np.array_equal(frame, axes[j])
            ):
                raise ValueError("Frame or location changes on a closed route")
    assert set(points) == set(M)
    return np.stack([axes[i] for i in M]), np.stack([points[i] for i in M])


def clock(counts):
    # Use the active pair construction with the lower electric price
    # as the reference. Reversing the travel sense preserves the counts.
    x, y, z = np.array(counts) / NC
    c = y / (2 * x) - 1
    lo = (y - TEP) / (2 * (x + TEP)) - 1
    hi = (y + TEP) / (2 * (x - TEP)) - 1
    assert -0.00003 < lo < c < hi < 0

    def tau(c, y):
        return acos(c) / 2 / atanh(sqrt(1 - y / (1 - c * c)))

    assert (x - TEP) * (1 + 2 * lo) ** 2 - TEP < z < (x + TEP) * (1 + 2 * hi) ** 2 + TEP
    # Angle and tilt bounded separately.
    lower = acos(hi) / 2 / atanh(sqrt(1 - (y - TEP) / (1 - hi * hi)))
    upper = acos(lo) / 2 / atanh(sqrt(1 - (y + TEP) / (1 - lo * lo)))
    t = tau(c, y)
    assert 132 < lower < t < upper < 134 and max(t - lower, upper - t) < 0.24
    return {
        "interval": t,
        "bounds": [lower, upper],
        "third_check": z - x * (1 + 2 * c) ** 2,
    }


def read(team, base):
    cells = {l: stock(team["counts"][l], team["ports"][l]) for l in M}
    links, false = correspond(team)
    axes, points = extend(base, links)
    a = np.array(cells[base]["directions"])
    positions = points @ a
    gram = a @ a.T
    largest = max(
        abs(b @ gram @ b.T - cells[l]["gram"]).max()
        for l, b in zip(M, axes, strict=True)
    )
    assert largest < 2 * GRAM
    d = ((positions[:, None] - positions) ** 2).sum(axis=2)
    coeff = points[:, None] - points
    bound = GRAM * (coeff**2).sum(axis=2)
    assert np.min(d + np.eye(len(M))) > 0.99
    assert np.max(bound) <= 0.0014
    return {
        "origin": base,
        "cells": cells,
        "links": {k: [a, b] for k, (a, b) in links.items()},
        "uncorroborated": false,
        "axes": axes.tolist(),
        "words": points.tolist(),
        "positions": positions.tolist(),
        "squares": d.tolist(),
        "bounds": bound.tolist(),
        "local_discrepancy": largest,
        "clock": {k: clock(row) for k, row in team["clocks"].items()},
    }


def match(left, right):
    # At a trivalent centre the three common transfers and the centre
    # alone fix the translation and the orthogonal map. Check the others.
    p, q = [np.array(s["positions"]) for s in (left, right)]
    common = [M.index(i) for i in M if "P" + i in left["links"]]
    assert len(common) == 3
    u, _, v = np.linalg.svd((q[common] - q[0]).T @ (p[common] - p[0]))
    rot = u @ v
    shift = p[0] - q[0] @ rot
    delta = np.linalg.norm(q @ rot + shift - p, axis=1)
    assert abs(rot.T @ rot - np.eye(3)).max() < 1e-12
    return {
        "matrix": rot.tolist(),
        "translation": shift.tolist(),
        "maximum_position_difference": max(delta),
        "maximum_square_difference": np.max(
            abs(np.array(left["squares"]) - right["squares"])
        ),
    }


def make():
    data = json.loads(RAW.read_bytes())
    assert data["trials"] == N and data["clock_trials"] == NC and data["scale"] == 144
    s = {name: read(team, name) for name, team in data["teams"].items()}
    return {
        "manifest_sha256": data["manifest_sha256"],
        "signals_sha256": digest(RAW),
        "order": M,
        "surveys": s,
        "T_to_P": match(s["P"], s["T"]),
        "sampling_bound": 2
        * (
            18 * 144 * exp(-2 * N * (CEP - 1e-10) ** 2)
            + 54 * exp(-2 * NC * (TEP - 1e-10) ** 2)
        ),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
