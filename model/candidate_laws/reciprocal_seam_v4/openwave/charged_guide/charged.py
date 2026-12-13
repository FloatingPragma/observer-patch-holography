"""Sharp collective charge launch, with both ends and its return free."""

import argparse
import json
from pathlib import Path
from itertools import combinations
from math import comb, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE, PHASE_DENOMINATOR as DEN
from ...runner import check
from ..slice202.guide_alias import setup, GUIDE_SHA, index

START, RETURN, SWEEPS = 1024, 1200, 12
BASIS = np.array([[1, 1], [-1, 1], [0, -2]]) / np.array([sqrt(2), sqrt(6)])


def turn(d):
    h = RATE * np.array([[1, -1], [-1, 1]]) + np.diag([0, d])
    return np.diag([1, np.exp(1j * d)]) @ expm(-1j * h)


def contact(j):
    p = np.eye(3)
    p[[j, j + 1]] = p[[j + 1, j]]
    return expm(-1j * RATE * (np.eye(2) - BASIS.T @ p @ BASIS))


def cone(lo, hi, plan):
    for layer in plan:
        lo -= int(lo - 1 in layer)
        hi += int(hi in layer)
    return lo, hi


SHARP = (START, START + 1, START + 2)


class Flight:
    """Trivial, alternating and two-dimensional standard actions in rank order."""

    def __init__(self, lo, hi, launches, side=1):
        n = hi - lo + 1
        self.x = (
            np.array(
                [(i, j, k) for k in range(2, n) for j in range(1, k) for i in range(j)]
            ).T
            + lo
        )
        self.v = np.zeros((comb(n, 3), len(launches), 6), complex)
        self.v[index(*(np.array(launches).T - lo)), np.arange(len(launches))] = [
            1,
            1,
            1,
            0,
            0,
            1,
        ]
        # E is prefix charge. The lower is outside this cone throughout.
        self.slope = np.array([-1, -3, -5] if side == 1 else [5, 3, 1]) / DEN
        self.phase = np.exp(-1j * (self.slope @ self.x))
        self.lo = lo
        self.hi = hi

    def step(self, layer):
        active = np.zeros(self.hi + 1, bool)
        active[[j for j in layer if self.lo <= j < self.hi]] = True
        for r, x in enumerate(self.x):
            empty = x + 1 < self.x[r + 1] if r < 2 else x < self.hi
            i = np.flatnonzero(active[x] & empty)
            j = index(*(self.x[:, i] - self.lo + np.eye(3, dtype=int)[:, r, None]))
            u = turn(self.slope[r])
            a, b = self.v[i], self.v[j]
            self.v[i] = u[0, 0] * a + u[0, 1] * b
            self.v[j] = u[1, 0] * a + u[1, 1] * b
            if r < 2:
                k = np.flatnonzero(active[x] & ~empty)
                self.v[k, :, 1] *= -1j
                self.v[k, :, 2:] = (
                    contact(r) @ self.v[k, :, 2:].reshape(-1, 2, 2)
                ).reshape(len(k), self.v.shape[1], 4)
        self.v *= self.phase[:, None, None]

    def outcomes(self, weight):
        t = self.v[:, 0, 2:].reshape(-1, 2, 2)
        h = t.reshape(-1, 2).conj().T @ (t * weight[:, None, None]).reshape(-1, 2)
        values = np.r_[weight @ (abs(self.v[:, 0, :2]) ** 2), np.linalg.eigvalsh(h)]
        return values

    def maxima(self, mask):
        n, m, _ = self.v.shape
        std = (
            self.v[:, :, 2:]
            .reshape(n, m, 2, 2)
            .transpose(0, 2, 1, 3)
            .reshape(n, 2, 2 * m)
        )
        out = []
        for block in (self.v[:, :, 0], self.v[:, :, 1], std):
            k = block[mask].reshape(-1, block.shape[-1])
            out.append(float(np.linalg.eigvalsh(k.conj().T @ k)[-1]))
        return out


def trial(layers, side, stops=SWEEPS):
    plan = layers * stops
    launches = [SHARP] + [
        w for w in combinations(range(START - 1, START + 4), 3) if w != SHARP
    ]
    lo, hi = cone(START - 1, START + 3, plan)
    y = RETURN if side == 1 else 2 * START + 2 - RETURN
    a, b = cone(y, y, plan)
    assert (hi + 1 < a or b + 1 < lo) and min(lo, a) > 0 and max(hi, b) < 2048
    f = Flight(lo, hi, launches, side)
    w = np.zeros(b - a + 1, complex)
    w[y - a] = 1
    price = side * 9 / DEN
    phase = np.exp(-1j * price * np.arange(a, b + 1))
    u = turn(price)
    x = f.x
    span = x[2] - x[0]
    moved = (x[0] > START + 2) if side == 1 else (x[2] < START)
    data = []
    for m, layer in enumerate(plan, 1):
        f.step(layer)
        i = np.array([j - a for j in layer if a <= j < b], int)
        w[i], w[i + 1] = u @ np.array([w[i], w[i + 1]])
        w *= phase
        if m % len(layers) == 0:
            np.testing.assert_allclose(
                f.outcomes(np.ones(len(span))), 1, atol=1e-12, rtol=0
            )
            assert abs(np.vdot(w, w) - 1) < 1e-12
            data.append(
                dict(
                    count=m,
                    packed=f.outcomes(span == 2).tolist(),
                    short=f.outcomes(span <= 6).tolist(),
                    moved_short=f.outcomes(moved & (span <= 6)).tolist(),
                    width=f.outcomes(span).tolist(),
                    displacement=f.outcomes(x.mean(axis=0) - START - 1).tolist(),
                    lower_moved=float(1 - abs(w[y - a]) ** 2),
                )
            )
    np.testing.assert_allclose(f.maxima(span > 0), 1, atol=1e-12, rtol=0)
    beyond = (x[0] > START + 3) if side == 1 else (x[2] < START - 1)
    bounds = {str(width): f.maxima(span < width) for width in (3, 5, 7, 9, 13, 17)}
    return dict(
        maxima=bounds,
        beyond_seven=f.maxima((span < 7) & beyond),
        colour_cone=[lo, hi],
        lower_cone=[a, b],
        lower_launch=y,
        stops=data,
    )


def run():
    data, _, layers, _ = setup()
    return dict(
        guide_sha256=GUIDE_SHA,
        manifest_sha256=data["manifest_sha256"],
        launch=data["source_offsets"][START : START + 3],
        right=trial(layers, 1),
        left=trial(layers, -1),
    )


if __name__ == "__main__":
    options = argparse.ArgumentParser(description=__doc__)
    options.add_argument("--write", action="store_true")
    output = Path(__file__).with_suffix(".json")
    args = options.parse_args()
    record = run()
    if args.write:
        output.write_text(json.dumps(record, indent=2) + "\n")
    check(record, json.loads(output.read_bytes()))
    print("Verified", output.name)
