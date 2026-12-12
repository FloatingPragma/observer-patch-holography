"""Charge-resolved work after moving nine occupied ranks out and back."""

import argparse
from fractions import Fraction as F
from itertools import combinations
import json
from math import lcm, isqrt
from pathlib import Path

import numpy as np

from ..rest_response import compare as rr
from ..equal_return import bridge
from ....electric import swap_term

c = rr.c
HERE = Path(__file__).resolve().parent
PATHS = [(*c.PATH, 54), (49, 69, 71, 68, 34, 35, 32, 70, 29, 31, 30)]
G = 10**7
PAIRS = list(combinations(range(3), 2))


def exact_turns(f):
    # T_n(1 - C A^-1 C' /18) on all seams, including the static space.
    corners = [round(6 * t) for t in f.area]
    assert np.allclose(f.area, np.array(corners) / 6, rtol=0, atol=1e-14)
    d = lcm(*(3 * t for t in corners))
    h = f.c.astype(int).astype(object)
    eye = np.eye(len(f.edges), dtype=object)
    y = d * eye - (h * [d // (3 * t) for t in corners]) @ h.T
    # Sparse rows avoid a dense product of large numerators.
    rows = [np.flatnonzero(v) for v in y]
    out = [eye, y]
    for n in range(2, 20):
        nxt = np.array([y[i, a] @ out[-1][a] for i, a in enumerate(rows)])
        out.append(2 * nxt - d * d * out[-2])
    num = np.stack([v * d ** (19 - n) for n, v in enumerate(out)])
    den = d**19
    grid = ((2 * num * G + den) // (2 * den)).astype(np.int64)
    assert np.max(abs(grid)) <= G
    return num, den, grid


def kernel(t, e, sign):
    k = np.arange(10)
    i, j = e[..., :, None], e[..., None, :]
    return (
        2
        * (t[abs(k[:, None] - k), i, j] - t[k[:, None] + k + 1, i, j])
        * sign[..., :, None]
        * sign[..., None, :]
    )


def count_paths(X, stable):
    # A rectangular difference is unaffected by all single-triple effects.
    minimum = None
    for gap in range(10):
        groups = np.delete(np.arange(10), gap).reshape(3, 3)
        for left, right in PAIRS:
            block = X[:, groups[left][:, None], groups[right]]
            contrast = np.maximum.reduce(
                [np.ptp(block[:, a] - block[:, b], axis=1) for a, b in PAIRS]
            )
            smallest = int(contrast.min())
            minimum = smallest if minimum is None else min(minimum, smallest)
    assert minimum - 8 > 2200
    # Round the difference of charge second moments / 18, only once.
    controls = []
    for duty in (2, 1):
        w = np.array(list(c.weight(duty).values()))
        n, p = [c.records(k)[:, :10].astype(object) for k in (0, 1)]
        moment = ((n.T * w) @ n - (p.T * w) @ p) / 18
        M = np.array([[round(t * G) for t in row] for row in moment], dtype=np.int64)
        assert abs(M).max() <= G // 2 and abs(X).max() <= 4 * G
        assert 200 * G**2 < 2**63
        delta = (X * M).sum(axis=(1, 2))
        assert abs(delta).min() > 310 * G
        controls.append(
            dict(
                duty_x2=duty,
                positive_costs_more=int((delta < 0).sum()),
                both_profiles=int(((delta < 0) & stable).sum()),
                least_abs_mean_grid_squared=int(abs(delta).min()),
            )
        )
    return dict(
        paths=len(X),
        profiles=int(stable.sum()),
        strata=30 * len(X),
        grid=G,
        least_maximal_contrast_grid=minimum,
        means=controls,
    )


def components(w):
    """27 times each centred pair contribution, shape 3,3,3."""
    z = w.reshape(3, 3, 3)
    pair = {}
    singles = [
        z.sum(axis=tuple(k for k in range(3) if k != i), keepdims=True)
        for i in range(3)
    ]
    for i, j in PAIRS:
        pair[i, j] = (
            9 * z.sum(axis=3 - i - j, keepdims=True)
            - 3 * (singles[i] + singles[j])
            + z.sum()
        )
    assert np.array_equal(27 * z, 3 * sum(singles) - 2 * z.sum() + sum(pair.values()))
    return pair


def root_grid(q):
    return isqrt(q * 10**18 // 1)


def one_path(H, den):
    # Conditional mean radiated work for each sharp preparation.
    q = [c.records(k)[:, :10].astype(object) for k in (0, 1)]
    prices = [((x @ H) * x).sum(axis=1) for x in q]
    unit = 18 * den
    assert min(map(min, prices)) >= 0
    costs = [[], []]
    effect = []
    for group in range(30):
        a = group % 3
        blocks = [components(v[27 * group : 27 * (group + 1)]) for v in prices]
        for pair in PAIRS:
            assert np.array_equal(
                blocks[0][pair], blocks[1][pair] * (1 if a in pair else 16)
            )
        for k in (0, 1):
            z = sum(blocks[k].values())
            costs[k].append(F(int((z * z).sum()), 27 * (27 * unit) ** 2))
        assert costs[0][-1] > costs[1][-1]
        if group == 0:
            effect = [
                [int(t * 10**9 // (27 * unit)) for t in row]
                for row in blocks[1][1, 2][0]
            ]
    out = []
    for duty in (2, 1):
        w = list(c.weight(duty).values())
        assert all(len(set(w[i : i + 27])) == 1 for i in range(0, 810, 27))
        values = [
            sum(x * int(y) for x, y in zip(w, v, strict=True)) / unit for v in prices
        ]
        variances = [
            sum(27 * x * y for x, y in zip(w[::27], u, strict=True)) for u in costs
        ]
        out.append(
            dict(
                duty_x2=duty,
                mean_N_P=[int(v * 10**9 // 1) for v in values],
                residual_rms_N_P=list(map(root_grid, variances)),
            )
        )
    return dict(P_majority_at_gap0_minority0=effect, readings=out)


def actual_stocks():
    # For every opening check both the moves and all neutral occupants.
    for sector in [0, 1]:
        records = c.records(sector)
        for row, key in enumerate(c.KEYS):
            gap, minority, mask = key
            q = np.ones((3, 3), dtype=int)
            for i, j in enumerate(c.MASKS[mask]):
                q[i, j] -= 4 if (i == minority) == bool(sector) else 1
            assert np.array_equal(np.insert(q.ravel(), gap, 0), records[row, :10])
            initial = list(c.word(key, sector)[:-1]) + [0]
            current = initial.copy()
            flux = [0] * 10
            for k in range(9, -1, -1):
                assert current[k + 1] == 0
                t = swap_term(current[k], 0)
                assert t.flux == -c.r.Q[current[k]]
                current[k], current[k + 1], flux[k] = t.left, t.right, t.flux
            assert current == [0] + initial[:-1]
            for k in range(10):
                t = swap_term(current[k], current[k + 1])
                assert t.flux == -flux[k]
                current[k], current[k + 1] = t.left, t.right
            assert current == initial


def zero_counts(f, e, sign):
    # A binary detector on four independently prepared sharp settings.
    ids = [756, 765, 758, 767]
    assert [c.KEYS[i] for i in ids] == [(9, 1, j) for j in [0, 9, 2, 11]]
    a = np.arange(10)
    phase = f.phase[:, None]
    kicks = f.write[:, e] * sign * (phase ** (9 - a) - phase ** (10 + a))
    z = []
    for p in [0, 1]:
        q = c.records(p)[ids, :10]
        n = np.sum(abs(q @ kicks.T) ** 2, axis=1)
        z.append(np.exp(-n))
    N, P = z
    independent = N[1] * N[2] / N[0]
    forecast = independent * (P[0] * P[3] / (P[1] * P[2])) ** 16
    assert abs(forecast - N[3]) < 1e-12 and independent - N[3] > 0.11
    assert np.min(z) > 0.77
    shots = 16_000_000
    assert 16 * np.exp(-2 * shots * 0.0005**2) < 0.006
    return dict(
        indices=ids,
        quiet_N_P_x1e10=np.rint(np.array(z) * 10**10).astype(int).tolist(),
        forecast_x1e10=round(forecast * 10**10),
        independent_x1e10=round(independent * 10**10),
        shots_per_setting=shots,
    )


def run(archive=False):
    data, g = bridge.support.source(archive)
    f, _ = c.launch.complete()
    c.r.quiet()
    actual_stocks()
    assert set(f.edges) == set(g.edges)
    assert 78 not in PATHS[0] and 78 not in PATHS[1]
    paths, stable, e, s = rr.paths(g, f)
    numbers, den, grid = exact_turns(f)
    scan = count_paths(kernel(grid, e, s), stable)
    readings = []
    for p in PATHS:
        (i,) = np.flatnonzero((paths == p).all(axis=1))
        if p == PATHS[0]:
            counts = zero_counts(f, e[i], s[i])
        readings.append(
            dict(
                path=p,
                both_profiles=bool(stable[i]),
                **one_path(kernel(numbers, e[i], s[i]), den),
            )
        )
    return dict(
        release=data["release"],
        manifest_sha256=bridge.support.MANIFEST,
        index_sha256=c.launch.PIN,
        scan=scan,
        units="Each example work and RMS floored to billionths",
        examples=readings,
        binary=counts,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", action="store_true")
    cli.add_argument("--write", action="store_true")
    opt = cli.parse_args()
    out = json.dumps(run(opt.archive), indent=2) + "\n"
    p = HERE / "result.json"
    if opt.write:
        p.write_text(out)
    assert p.read_text() == out
    print("Checked translated work on every path and pair.")
