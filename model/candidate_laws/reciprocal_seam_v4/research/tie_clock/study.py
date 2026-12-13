"""Compare two sharp sign totals against the local period on disjoint cycles."""

import argparse
from itertools import pairwise
import json
from math import atan, asin, cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from ....reciprocal_seam import RELEASE
from ...runner import check
from ..work.source_check import PINS, SEED, sphere

RINGS = (
    (1, 25, 66, 67, 64, 46, 49, 69, 30, 31, 28, 18),
    (2, 5, 7, 6, 9, 37, 78, 20, 23, 21, 62, 24),
)
OUT = Path(__file__).with_name("result.json")


def matrices(n):
    eye = np.eye(n, dtype=complex)
    swaps = []
    for j in range(n):
        a = eye.copy()
        a[[j, (j + 1) % n]] = a[[(j + 1) % n, j]]
        swaps.append(a)
    ties = [(eye + 1j * a) / (1 + 1j) for a in swaps]
    layer = [eye.copy(), eye.copy()]
    price = [0 * eye, 0 * eye]
    for j, a in enumerate(swaps):
        k = j % 2
        layer[k] = ties[j] @ layer[k]
        b = swaps[(j + 1) % n]
        price[k] += 3 * eye - a - b - a @ b @ a + (-1) ** k * 1j * (a @ b - b @ a)
    return layer[1] @ layer[0], price, np.roll(eye, 2, axis=0)


def mode(n, i):
    w = -1 if i == 0 else 1j * (i * sqrt(2) - 1)
    x = np.arange(n)
    y = w ** (x % 2) * (-1.0) ** ((x // 2) * abs(i))
    return y / np.linalg.norm(y)


def action(op, v):
    """Both rings have the same operation, applied independently."""
    return op @ v @ op.T


def rings():
    n = len(RINGS[0])
    u, price, z = matrices(n)
    same, plus, minus = (mode(n, i) for i in (0, 1, -1))
    a, b = np.outer(same, same), np.outer(plus, minus)
    assert abs(np.vdot(a, b)) < 1e-14
    for v in (a, b):
        for meter in price:
            assert np.linalg.norm(meter @ v + v @ meter.T - 8 * v) < 1e-13
        assert np.linalg.norm(action(z, v) - v) < 1e-13
    assert np.linalg.norm(action(u, a) - a) < 1e-13
    assert np.linalg.norm(action(u, b) + b) < 1e-13

    def detector(v):
        # Local superposition bases. Return parity of the two outcomes.
        m = np.array([(same + s * plus) / sqrt(2) for s in (1, -1)])
        k = np.array([(same + s * minus) / sqrt(2) for s in (1, -1)])
        p = abs(m.conj() @ v @ k.conj().T) ** 2
        assert abs(p.sum() - 1) < 1e-13
        return float(np.trace(p))

    v = (a + b) / sqrt(2)
    records = []
    for i in range(3):
        records.append(
            dict(
                period=i,
                equal=detector(v),
                copied=float((detector(a) + detector(b)) / 2),
            )
        )
        v = action(u, v)
    return records


def half_energy(n, p):
    """Lower branch, |p| at most π/2, half a cell angle."""
    return atan(1 / n) - asin(cos(p) / sqrt(n * n + 1))


def split(n, p=pi / 2):
    rows = []
    for j in range(1, n // 2 + 1):
        # sin(a)/j = sin(p-a)/(n-j)
        a = brentq(lambda a: (n - j) * sin(a) - j * sin(p - a), 0, p)
        e = 2 * (half_energy(j, a) + half_energy(n - j, p - a))
        rows.append(dict(left=j, right=n - j, angle=a, cost=e))
    base = 2 * half_energy(n, p)
    return dict(
        tags=n,
        cell_angle=2 * p,
        unwrapped_phase=base,
        minimum=min(x["cost"] for x in rows),
        partitions=rows,
    )


def run(mounted=False):
    g, *_ = sphere(1, mounted)
    assert len(set(sum(RINGS, ()))) == 24
    assert all(g.has_edge(i, j) for r in RINGS for i, j in pairwise(r + r[:1]))
    return dict(
        release=RELEASE,
        seed=SEED,
        level=1,
        manifest_sha256=PINS[1][0],
        archive_sha256=PINS[1][1],
        cycles=list(map(list, RINGS)),
        simulated=True,
        records=rings(),
        analytic_splits=[split(n) for n in (2, 3, 9)],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.mounted)
    if args.write:
        OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    check(result, json.loads(OUT.read_text()))
    print(result["records"])
    for r in result["analytic_splits"]:
        print(r["tags"], r["unwrapped_phase"], r["minimum"])


if __name__ == "__main__":
    main()
