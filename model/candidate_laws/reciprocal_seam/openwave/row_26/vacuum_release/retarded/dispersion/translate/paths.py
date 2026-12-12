"""Translate the whole neutral inventory one pitch, with no contact selector."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import json
from math import factorial
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from ...clock_pair.shield import kinetic as k
from ...release import mesh


def key(point):
    x, y = point
    assert x % 3 == y % 3 != 0
    return x // 3, (x + 2 * y) // 3


def forward(point):
    row, height = key(point)
    choices = {key(z): z for z in k.neighbours(point)}
    assert set(choices) == {
        (row, height + 1),
        (row, height - 1),
        (row + (1 if point[0] % 3 == 2 else -1), height),
    }
    return choices[row, height + 1]


def shield():
    sites, _, extra = k.inventory()
    words = (k.r.LOWER, k.r.BLUE, k.r.BLUE, k.r.LOWER, *extra[:12])
    assert sum(CHARGE_THIRDS[v] for v in words) == 0
    return dict(zip(sites[:16], words, strict=True))


def track_paths(holdings):
    """Count all orders with the same endpoints. Retain the electric writes."""
    routes = []
    for x in sorted(holdings, key=key):
        y = forward(x)
        z = forward(y)
        assert z == (x[0], x[1] + 3)
        routes.append((x, y, z))
    counts = Counter()
    stock = dict(holdings)
    writes = defaultdict(int)

    def visit(steps):
        if min(steps) == 2:
            assert stock == {r[2]: holdings[r[0]] for r in routes}
            counts[tuple(sorted(writes.items()))] += 1
            return
        for i, (n, route) in enumerate(zip(steps, routes, strict=True)):
            if n == 2 or route[n + 1] in stock:
                continue
            x, y = route[n : n + 2]
            old = stock.pop(x)
            swap = swap_term(old, k.UPPER, writes[x, y])
            assert swap.left == k.UPPER
            stock[y] = swap.right
            writes[x, y] = swap.flux
            visit(steps[:i] + (n + 1,) + steps[i + 1 :])
            writes[x, y] = swap.prior_flux
            stock[x] = stock.pop(y)

    visit((0,) * len(routes))
    ((current, count),) = counts.items()
    return count, dict(current)


def curls(current):
    # Record both incident faces with opposite boundary orientations.
    flux = Counter()
    total = Counter()
    for (a, b), value in current.items():
        total[tuple(np.subtract(b, a))] += value
        found = []
        for i, z in enumerate(mesh.V):
            x, y = np.subtract(a, z)
            if x % 3 or y % 3:
                continue
            for sign in (-1, 1):
                if np.array_equal((x, y) + mesh.V[(i + sign) % 6], b):
                    flux[x // 3, y // 3] += sign * value
                    found.append(sign)
        assert sorted(found) == [-1, 1]
    assert all(v == 0 for v in total.values())
    return {x: int(w) for x, w in flux.items() if w}


def visibility(side, moments):
    _, grid = mesh.grid(side)
    points, weights = zip(*moments.items(), strict=True)
    pos = np.array(points)
    u, v = (pos[:, None] - pos[None, :]).T
    q = np.array(weights)
    return float(np.exp(-0.5 * (q @ grid[u, v] @ q)))


def gaps(coords):
    """Cuts touched by a connected support but crossed by zero net occupancy."""
    return [
        h
        for h in range(min(coords), max(coords) + 2)
        if not any(z <= h < z + 2 for z in coords)
    ]


def run():
    tracks = defaultdict(dict)
    for point, val in shield().items():
        tracks[key(point)[0]][point] = val
    records = []
    paths = Fraction(1)
    current = {}
    for row, sites in sorted(tracks.items()):
        count, writes = track_paths(sites)
        n = 2 * len(sites)
        paths *= Fraction(count, factorial(n))
        assert not set(current) & set(writes)
        current.update(writes)
        heights = sorted(key(z)[1] for z in sites)
        records.append(dict(track=row, heights=heights, steps=n, orders=count))
    halves = []
    for sign in (-1, 1):
        outer = records[2 + 2 * sign]["heights"]
        inner = records[2 + sign]["heights"]
        halves.append(dict(pair=gaps(outer + inner), outer=gaps(outer)))
    power = sum(z["steps"] for z in records)
    coefficient = paths / (2**power)
    moments = curls(current)
    return dict(
        tracks=records,
        shortest=power,
        gaps=halves,
        histories=int(paths * factorial(power)),
        matched_coefficient=str(coefficient),
        curl=[[int(x), int(y), j] for (x, y), j in sorted(moments.items())],
        blank_overlap={
            str(side): round(visibility(side, moments), 11)
            for side in (96, 192, 384, 768)
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    receipt = run()
    if parser.parse_args().verify:
        assert receipt == json.loads(Path(__file__).with_name("paths.json").read_text())
        print("Verified rigid translations, path multiplicity and field visibility.")
    else:
        print(json.dumps(receipt, indent=2, allow_nan=False))
