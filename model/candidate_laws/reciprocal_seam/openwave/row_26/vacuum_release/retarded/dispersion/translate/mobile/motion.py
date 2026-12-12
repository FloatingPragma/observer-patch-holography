"""Whole-placement mobility and exact simultaneous opening on the regular chart."""

import argparse
from itertools import permutations
from pathlib import Path
import json

import numpy as np

from .. import static, paths

HERE = Path(__file__).resolve().parent
MESH = paths.mesh
UPPER = paths.k.UPPER
N = 32
TRACKS = tuple(range(-2, 3))
INVENTORY = paths.shield()
START = sorted(INVENTORY, key=paths.key)
CHARGE = np.array([paths.CHARGE_THIRDS[INVENTORY[z]] for z in START])
# The order of sites within a word identifies each physical stock by start.
ROUTES = [(z, paths.forward(z), paths.forward(paths.forward(z))) for z in START]
POINTS = np.array([u for route in ROUTES for u in route[:-1]])


def mirror(index):
    z = START[index]
    return START.index((3 - z[0], 3 - z[1]))


def make(indices):
    """All incident terms on a word, including edges leaving the prepared line."""
    occupied = {ROUTES[i][j]: INVENTORY[START[i]] for i, j in enumerate(indices)}
    assert len(occupied) == len(START)
    return occupied


def diagonal(word):
    edges = {tuple(sorted((u, v))) for u in word for v in paths.k.neighbours(u)}
    return sum(word.get(u, UPPER) != word.get(v, UPPER) for u, v in edges) / 2


def opening(seq):
    steps = [0] * len(START)
    prices = [diagonal(INVENTORY)]
    edges = []
    for i in seq:
        for t in (0, 1):
            edges.append(2 * i + t)
            steps[i] += 1
            prices.append(diagonal(make(steps)))
    assert prices[0] == prices[-1]
    d = np.zeros(N)
    d[edges] = np.diff(prices)
    return d, np.mean(prices[::2]), np.array(prices[1::2])[np.argsort(seq)]


def paths_and_costs():
    orders, coefficients, prices = [], [], []
    for tracks in permutations(TRACKS):
        seq = [
            i
            for t in tracks
            for i in reversed(range(len(START)))
            if paths.key(START[i])[0] == t
        ]
        orders.append(tracks)
        cost = []
        for arm in (seq, list(map(mirror, reversed(seq)))):
            d, even, odd = opening(arm)
            coefficients.append(d)
            cost.append((even, odd))
        prices.append(cost)
    return orders, np.array(coefficients).reshape(-1, 2, N), prices


def calibration(G):
    # Isolated one-edge coherences. Every second step ends on another even word.
    fv = np.exp(CHARGE**2 * G[1, 0])
    w = 1 / (17 + np.sum(fv**-2))
    return fv, w


def fields(E, r):
    """One-body phase decrements, computed from the stationary source only."""
    source = static.sources()
    A = static.drive.POINTS
    out = []
    for i, triplet in enumerate(ROUTES):
        pos = np.array(triplet) + 3 * r * MESH.U[1]
        cross = np.array([[MESH.potential(E, a, z) for z in pos] for a in A])
        # The zero Bloch block still contains the staggered eigenvalue six.
        # It drops out between whole translates but affects single edges.
        sign = 2 * (A[:, 0] % 3) - 3
        end = 2 * (pos[:, 0] % 3) - 3
        cross += np.outer(sign, end) / (12 * len(E) ** 2)
        out.append(-CHARGE[i] * source @ np.diff(cross, axis=1) / 54)
    return np.hstack(out)


def run():
    orders, coefficients, prices = paths_and_costs()
    E, G = MESH.grid(1536)
    f, w = calibration(G)
    mu = w / N
    work = [w * (17 * e + o @ (f**-2) - N) for pair in prices for e, o in pair]
    records = {}
    for r in static.drive.RADII:
        shifts = fields(E, r)
        net = shifts.sum(axis=1)
        v0 = mu * net
        increments = np.diff(np.array(ROUTES) @ np.array([1, 2]) / 6, axis=1)
        np.testing.assert_array_equal(increments, np.full((16, 2), 0.5))
        # Compare every centre recording to the individual constituent records.
        hand = {}
        for T in (1, 16, 256):
            sin = np.sin(T * shifts)
            velocity = mu * sin.sum(axis=1)
            members = (w / 2) * sin.reshape(4, 16, 2).sum(axis=-1)
            np.testing.assert_allclose(
                velocity, members.mean(axis=1), rtol=0, atol=1e-16
            )
            signal = (
                mu * (2 * np.sin(T * shifts / 2) ** 2) @ coefficients.mean(axis=1).T
            )
            hand[str(T)] = dict(
                velocity=velocity.tolist(),
                ratio=(velocity / (T * v0)).tolist(),
                error_bound=(mu * np.sum(np.abs(T * shifts) ** 3, axis=1) / 6).tolist(),
                min_member=members.min(axis=1).tolist(),
                max_member=members.max(axis=1).tolist(),
                release_acceleration_min=signal.min(axis=1).tolist(),
                release_acceleration_max=signal.max(axis=1).tolist(),
            )
        records[str(r)] = dict(
            slope=net.tolist(), velocity_slope=v0.tolist(), waits=hand
        )
    return dict(
        orders=len(orders),
        placements=N + 1,
        common_coherence=w,
        mu=mu,
        inertia=1 / mu,
        work_min=min(work),
        work_max=max(work),
        orders_of_charge=static.sources()[:, :4].tolist(),
        distances=records,
    )


def verify(result, old):
    if isinstance(result, dict):
        assert result.keys() == old.keys()
        for k, v in result.items():
            verify(v, old[k])
    elif isinstance(result, list) and result and isinstance(result[0], dict):
        assert len(result) == len(old)
        for v, w in zip(result, old, strict=True):
            verify(v, w)
    else:
        np.testing.assert_allclose(result, old, rtol=2e-6, atol=2e-14)


def save(result, file):
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    if p.parse_args().verify:
        verify(result, json.loads((HERE / file).read_text()))
        print("Verified", file)
    else:
        print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    save(run(), "motion.json")
