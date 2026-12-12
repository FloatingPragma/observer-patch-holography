"""Compare absolute parked and driven signals at two equal source inertias."""

import argparse
import json
from itertools import permutations
import numpy as np

from . import release as g, scans


def read_source(f, weights, k1, k2):
    records = []
    for stock, x, one in zip(scans.PORTS, weights, f, strict=True):
        h = x / one
        assert 0 < h <= 0.5
        first = 0.5 + h
        orders = [
            (-1, first / 2),
            (1, first / 2),
            (-2, (1 - first) / 2),
            (2, (1 - first) / 2),
        ]
        records.append(scans.ring(stock, orders, k1, k2))
    return dict(records=records, **scans.group(records))


def banks(visibility):
    return [
        visibility / 2,
        visibility / 4,
        np.array([2, 3, 3, 2]) / 8,
        np.array([3, 2, 3, 2]) / 8,
        np.array([2, 3, 3, 3]) / 8,
        np.array([33, 22, 22, 22]) / 72,
    ]


def apertures(visibility):
    # Weighted average over all outer placements. All slopes including dk
    # are linear in these source weights. At zero drive only the sharp
    # probabilities enter. Calibrate translation separately per permutation.
    for bank in banks(visibility):
        yield (
            np.mean([[bank[0], *p] for p in permutations(bank[1:])], axis=0)
            / visibility
        )


def compare(E, indices, D, Y, pos, F, T):
    delta = pos + g.SITES[None, :, :] - g.SITES[:, None, :]
    cross = np.array([[g.ring_pair(E, d) for d in row] for row in delta]).swapaxes(1, 2)
    cross *= g.Q[:, None, None, None] * g.Q[None, None, :, None]
    pick = np.array([[indices[tuple(d)] for d in r] for r in delta])
    d, y = [x[: T + 1, pick].swapaxes(2, 3) for x in [D, Y]]
    weights = (1 / F) / (1 / F).sum()
    n = pos @ g.B
    n /= np.linalg.norm(n)

    def inward(z):
        return -weights @ z.real @ g.RIM @ n / 12

    results = []
    for h in apertures(F):
        one = g.readings(cross, g.Q, F, d, y, T, True, source_h=h)
        z, dz = g.readings(
            cross,
            g.Q,
            F,
            d + np.roll(d, -1, axis=-1),
            y + np.roll(y, -1, axis=-1),
            T,
            False,
            source_h=h,
        )
        k, dk, _, _ = g.stop(*one)
        phase = np.exp(1j * k @ g.TWO.T)
        parked = inward(z * phase)
        results.append(inward((dz + 1j * z * (dk @ g.TWO.T)) * phase))
    return dict(wait=T, range=int(pos[0]), parked=parked, slopes=results)


def measure():
    E, _, _, G = g.grids(1024)
    positions = g.POSITIONS[[0, 4]]
    delta = (
        positions[:, None, None, :]
        + g.SITES[None, None, :, :]
        - g.SITES[None, :, None, :]
    )
    flat = np.unique(delta.reshape(-1, 2), axis=0)
    indices = {tuple(d): i for i, d in enumerate(flat)}
    f, _, (D, Y) = g.propagate(G, flat, max(g.TIMES), single=True)
    F = f ** (g.Q**2 / 16)
    k1, _, _, k2, _ = scans.images(576)[0]
    v = np.exp(-(g.Q**2) * k1 / (4 * scans.KAPPA))
    sources = [read_source(v, weights, k1, k2) for weights in banks(v)]
    return dict(
        sources=sources,
        comparisons=[
            compare(E, indices, D, Y, x, F, T) for T in g.TIMES for x in positions
        ],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replays require assertions")
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    data = measure()
    if args.verify:
        g.verify(data, json.loads((g.HERE / "matched.json").read_text()))
        print("Matched source controls and parked accelerations verified.")
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
