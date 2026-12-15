"""Connected first-count prices and independent signed survey on the same guide."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ...dynamics import WORK_PER_PHASE
from ..row_26 import slab
from . import pair_kick as k

OUT = Path(__file__).with_suffix(".json")
TESTS = ("0134", "0345", "0145", "0125", "0235")


def positions():
    arm, names, _, _, _, _, grid, err = slab.recover(4)
    ids = np.searchsorted(names, k.PATH)
    assert list(names[ids]) == list(k.PATH) and max(err) < 10**6
    a, b = slab.pilot()[1]
    x, z, y, t = (grid[ids] / (2 * slab.S)).T
    points = np.stack([a * x, b * y + a * t, b * z], axis=1)
    return arm["archive_sha256"], np.round(points - points[2], 7).tolist()


def contrast(first, second):
    def fringe(rates):
        a, b, x, y = rates
        m = (a + b) / 2
        return (m - x) + 1j * (m - y)

    return np.angle(fringe(first) * fringe(second))


def panel(s, pairs, parity):
    basis = np.eye(len(pairs))
    index = {
        f"{i}{j}": pairs.index((2 * i + parity, 2 * j + parity))
        for i, j in combinations(range(6), 2)
    }

    def ports(a, b):
        x, y = index[a], index[b]
        v = s.evolve(1, (basis[x] + basis[y]) / np.sqrt(2))
        return np.round(k.ports(v[x], v[y]), 12).tolist()

    rates = {}
    for labels in TESTS:
        i, j, h, last = labels
        rates[labels] = [
            ports(i + j, i + last),
            ports(h + last, j + h),
            ports(i + h, j + h),
            ports(j + last, i + last),
        ]
    return dict(
        parity=parity,
        rates=rates,
        prices={
            a: round(s.work(basis[ix], s.layers[0])["total"] / WORK_PER_PHASE, 12)
            for a, ix in index.items()
        },
    )


def read():
    source = json.loads(k.OUT.read_bytes())
    survey, points = positions()
    links = k.c.waves.wiring(False)
    cases = []
    for bias in (0, 1):
        s, pairs, ext = k.guide(links, bias)
        assert ext == source["cases"][bias]["exterior"]
        for parity in (0, 1):
            cases.append(dict(bias=bias, added=False, **panel(s, pairs, parity)))
    # Changed generator, control only. Edge 7 is between two cells.
    s, pairs, _ = k.guide(links, 0)
    link = s.edges.index(k.EDGES[7])
    s.electric = s.electric + np.array([f[link] ** 2 for f in s.fluxes]) / 216
    cases.append(dict(bias=0, added=True, **panel(s, pairs, 0)))
    return dict(
        manifest_sha256=k.c.waves.step.PIN,
        pair_sha256=sha256(k.OUT.read_bytes()).hexdigest(),
        survey_sha256=survey,
        holders=list(k.PATH),
        xyz=points,
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(read(), separators=(",", ":"), allow_nan=False))
