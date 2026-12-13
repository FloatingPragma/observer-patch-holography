"""Guide test of colour sign, isolation and the neutral sign-centre formula."""

import argparse
from collections import defaultdict
from itertools import combinations, permutations
import json
from math import cos, sin, hypot, sqrt
from pathlib import Path

import numpy as np

from . import bound as b

START = 47
Q = (0, 1, 1, 1, 0, -3)
G = b.RATE


def sharp(r, sign):
    out = {}
    for p in permutations((1, 2, 3)):
        parity = sum(x > y for x, y in combinations(p, 2))
        word = (0,) * 3 + p[:r] + (5,) + p[r:] + (0,) * 3
        out[word] = sign**parity / sqrt(6)
    return out


def swap(x, j):
    return x[:j] + (x[j + 1], x[j]) + x[j + 2 :]


def match(v, edges, electric=True):
    """Full words, including the permutation signs through the initial amplitudes."""
    for j in edges:
        out = defaultdict(complex)
        for x, a in v.items():
            if x[j] == x[j + 1]:
                out[x] += a
                continue
            left = sum(Q[t] for t in x[:j])
            d = (
                ((left + Q[x[j + 1]]) ** 2 - (left + Q[x[j]]) ** 2) / (2 * b.DEN)
                if electric
                else 0.0
            )
            w = hypot(G, d)
            out[x] += a * np.exp(-1j * (G + d)) * (cos(w) + 1j * d * sin(w) / w)
            out[swap(x, j)] += a * np.exp(-1j * (G - d)) * 1j * G * sin(w) / w
        v = out
    if electric:
        v = {
            x: a * np.exp(-1j * sum(f**2 for f in np.cumsum([Q[t] for t in x])) / b.DEN)
            for x, a in v.items()
        }
    return v


def banks(v, parity):
    """The same D test as in transfer/shell. Activating index 2 first."""

    def sign(q, i):
        return float(sum(np.conj(a) * q.get(swap(x, i), 0) for x, a in q.items()).real)

    densities = []
    for j in range(8):
        first, second = (j, j + 1) if j % 2 == parity else (j + 1, j)
        after = match(v, [first], False)
        densities.append(3 - sign(v, first) - 2 * sign(after, second))
    right = sum(densities[parity::2])
    left = sum(densities[1 - parity :: 2])
    center = sum((j - 3.5) * d for j, d in enumerate(densities)) / (left + right)
    return dict(
        right=right, left=left, center=center, speed=(right - left) / (right + left)
    )


def shell(r, sign):
    v = sharp(r, sign)
    first = [2, 4, 6]
    return dict(
        start=banks(v, 0),
        after=banks(match(v, first), 1),
        exchange_only=banks(match(v, first, False), 1),
    )


def trial(layers):
    lo, hi = b.cone(START, START + 3, layers * 2)
    space = b.Space(lo, hi)
    plans = b.layers_for(space, layers)
    phase = np.exp(-1j * space.cost / b.DEN)
    v = np.zeros((2, space.size, 4, 4), complex)
    v[:, b.indices(np.arange(4) + START - lo)] = np.eye(4)
    x = space.x
    gap = np.zeros_like(space.cost)
    gap[:, 0] = x[1] - x[0]
    gap[:, 3] = x[3] - x[2]
    seven = (x[3] - x[0])[:, None] - gap < 7

    def report():
        p = abs(v) ** 2
        np.testing.assert_allclose(p.sum(axis=(1, 2)), 1, atol=2e-12, rtol=0)

        def read(mask):
            return p[:, mask].sum(axis=1).tolist()

        return dict(
            unit=read(seven & (gap >= 1)),
            guarded=read(seven & (gap >= 2)),
            adjacent=read((x[3] - x[0] == 3)[:, None] & np.ones_like(gap, bool)),
            variation=(abs(p[0] - p[1]).sum(axis=(0, 1)) / 2).tolist(),
        )

    series = [report()]
    for plan in plans * 2:
        for a, s in zip(v, (1, -1), strict=True):
            b.step(a, plan, phase, s)
        series.append(report())
    return [lo, hi], series


def run():
    data, _, layers, _ = b.setup()
    assert set(layers[0]).intersection(range(START - 2, START + 5)) == {46, 48, 50}
    cone, series = trial(layers)
    neutral = (0,) * 3 + (4,) * 4 + (0,) * 3
    ref = {neutral: 1.0}
    return dict(
        guide_sha256=b.GUIDE_SHA,
        source=data["source_offsets"][46:52],
        manifest_sha256=data["manifest_sha256"],
        cone=cone,
        series=series,
        shell=[[shell(r, sign) for r in range(4)] for sign in (1, -1)],
        neutral=dict(start=banks(ref, 0), after=banks(match(ref, [2, 4, 6]), 1)),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    path = Path(__file__).with_suffix(".json")
    result = run()
    if options.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    b.check(result, json.loads(path.read_bytes()))
    print("Verified", path.name)
