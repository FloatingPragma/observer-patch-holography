"""Four branch measurements separate field onset from the material ruler."""

import json
from fractions import Fraction as F
from itertools import product
from math import sqrt

import numpy as np

from . import network
from . import seven_light as light
from .registration import HERE, digest

NAMES = "XABCDEYabde"
PAIRS = ("ae", "db", "ab", "de")
C = 1 / sqrt(5)
U = sqrt((1 + C) / 2)
V = sqrt((1 - C) / 2)
PHI = (1 + sqrt(5)) / 2
PARENTS = [1, 2, 4, 5]


def positions(rail):
    s = np.array([*range(7), *PARENTS])
    z = np.array([0] * 7 + [1] * 4)
    parity = s % 2
    h = parity + (2 * parity - 1) * z * PHI
    points = np.stack([s * U, h * V, z * V], axis=1)
    steps = np.array([points[j] - points[i] for i, j, *_ in rail["edges"]])
    G = np.array([np.subtract(q["plus"], q["minus"]) for q in network.colour_bank()])
    for arm in (2, 3):
        ids = [e[arm] for e in rail["edges"]]
        np.testing.assert_allclose(
            steps @ steps.T, G[np.ix_(ids, ids)], atol=2e-13, rtol=0
        )
    return points


def window():
    s, K, area, depth, _, _ = light.window()
    rail = light.read("rail_signals")
    ids = rail["guide"]
    assert ids[:7] == s["guide"] and all(
        rail[k] == s[k] for k in ("run", "release", "chart", "manifest_sha256", "seed")
    )
    chart = light.read("strand_chart")
    adj = {a: r[:3] for a, *r in chart["cases"]["second"]["rows"]}
    ports = {a: r[3:] for a, *r in chart["cases"]["second"]["rows"]}
    cells = light.dial_field.rings(ids[1:6], adj.__getitem__, chart["depth"])
    edges = sorted({e for _, _, row in cells for e in row})
    modes = np.zeros((33, len(edges)), int)
    for i, a in enumerate(ids):
        for k, b in enumerate(adj[a]):
            if b > 0:
                modes[3 * i + k, edges.index(tuple(sorted((a, b))))] = (
                    1 if a < b else -1
                )
    slots = []
    for i, j, p, q, t in rail["edges"]:
        a, b = ids[i], ids[j]
        r = adj[a].index(b)
        assert t > 0 and ports[a][r] == p and ports[b][adj[b].index(a)] == q
        slots.append(3 * i + r)
    assert [e[:2] for e in rail["edges"][-4:]] == [
        [i, j] for j, i in enumerate(PARENTS, 7)
    ]
    return rail, K, area, depth, modes, slots


def measure(K, area, depth, modes, slots):
    # Exact transverse impulse blocks from the independent signed face law.
    active = (modes @ K).any(axis=0)
    assert depth[active].max() <= 1 and not (2 % area[active]).any()
    R, k = light.five(K, area, depth, modes)
    first = np.zeros((11, 11), int)
    for i, j in product(range(11), repeat=2):
        first[i, j] = next(
            n + 1
            for n, T in enumerate(R)
            if T[3 * i : 3 * i + 3, 3 * j : 3 * j + 3].any()
        )
    assert first.max() == 3
    rec = {}
    for name, m in zip(PAIRS, (1, 1, 2, 2), strict=True):
        i, j = map(NAMES.index, name)
        a, b = slots[i - 1], slots[j - 1]
        # The field increment of the outward placement difference is H_n/3.
        entries = [F(int(R[t][b, a]), 18 * k**t) for t in (0, 1)]
        assert (
            entries[0] == F(-1, 18)
            if name == "ae"
            else entries[0] == F(-1, 9)
            if name == "db"
            else entries == [0, F(-1, 54)]
        )
        assert first[i, j] == first[j, i] == m
        assert all(R[t][b, a] == R[t][a, b] for t in range(2))
        f, g = modes[[a, b]] @ K
        assert np.all(depth[(f != 0) | (g != 0)] == 0)
        shared = np.flatnonzero(f * g)
        assert area[shared].tolist() == {"ae": [2], "db": [1], "ab": [], "de": []}[name]
        rec[name] = {
            "increment": list(map(str, entries)),
            "shared_faces": shared.tolist(),
            "areas": area[shared].tolist(),
        }
    return rec, first


def fit(points, first):
    D = np.linalg.norm(points[:, None] - points[None, :], axis=2)
    L = sqrt(3) * PHI * U
    distances = []
    for tag in PAIRS:
        i, j = map(NAMES.index, tag)
        distances.append(float(D[i, j]))
        # Maximum on two independent segments occurs at a corner.
        if tag in ("ab", "de"):
            assert (
                abs(D[np.ix_([i, PARENTS[i - 7]], [j, PARENTS[j - 7]])].max() - L)
                < 1e-12
            )
    np.testing.assert_allclose(distances, [4 * U, 2 * U, L, L], atol=1e-12, rtol=0)
    lower = (3 * U - L) / 2
    assert lower > 0.0839
    k = (1 - (4 * U - lower) / 5) / 2
    # The additive branch correction can approach this lower bound from above.
    delta = lower + 0.001
    dates = [(4 * U - delta) / 5 + 2 * k, (2 * U - delta) / 5 + 2 * (k + U / 5)] + [
        (L + delta) / 5 + 2 * k + U / 5
    ] * 2
    np.testing.assert_allclose(dates, [0.9998, 0.9998, 1.0002, 1.0002], atol=1e-12)
    # A single strictly increasing calibration fits every broad onset.
    lag = np.array([5 if w in "XYbd" else 1 for w in NAMES]) / 12

    def margin(T, F):
        return float(np.min(0.5 - abs(T - F + 0.5)))

    curve = D / 120 + np.select([D > 5, D > 2], [2, 2 / 3], default=0)
    T = curve + lag[:, None] + lag[None, :]
    nonlinear = margin(T, first)
    assert nonlinear > 0.12
    # The seven original sites alone do admit an additive fit.
    lag7 = np.array([0.43] + [0.01] * 5 + [0.43])
    linear = margin(0.23 * D[:7, :7] + lag7[:, None] + lag7[None, :], first[:7, :7])
    assert linear > 0.019
    return {
        "material": distances,
        "range_error_infimum": lower,
        "late_contact_limit": L,
        "corrected_dates": dates,
        "branch_base_lag": k,
        "original_seven_margin": linear,
        "all_sites_nonlinear_margin": nonlinear,
        "offsets": lag.tolist(),
    }


def make():
    rail, K, area, depth, modes, slots = window()
    records, first = measure(K, area, depth, modes, slots)
    pts = positions(rail)
    return {
        **{
            k: rail[k]
            for k in ("run", "release", "manifest_sha256", "guide", "seed", "chart")
        },
        "signals_sha256": digest(HERE / "rail_signals.json"),
        "names": NAMES,
        "pulse": records,
        "any_first": first.tolist(),
        "material_position": pts.tolist(),
        "timing": fit(pts, first),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
