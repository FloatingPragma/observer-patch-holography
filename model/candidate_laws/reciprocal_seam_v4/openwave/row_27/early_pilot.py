"""An independently signed electric loop before six material visits at H."""

from collections import Counter
from itertools import pairwise
import json
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from . import aperture_delay as d

OUT = Path(__file__).with_suffix(".json")
D, G, H, V = d.D, d.G, d.H, d.V
# Supplied fixed exterior for zero launch. Repeated arcs add.
PATHS = (
    (D, 1549354378, 1549354425),
    (1549354383, D, 1549354378, 1549354425),
    (1549354378, 1549354425),
    (G, 1549354418, 1549354419, 1549354416, V),
    (
        H,
        1549354374,
        1549365833,
        1549365838,
        1549365839,
        1549365837,
        1549365834,
        1549365835,
        1549365832,
        V,
    ),
    (1549365832, V),
)
# origin U,C and signed step U,C
SETTINGS = {
    "original": (0, 0, 1, 0),
    "balanced": (0, -2, 1, 0),
    "opposite": (0, -2, 0, 1),
    "sum": (0, -2, 1, 1),
    "double": (0, -2, 2, 0),
}


def loops(read):
    return [
        sorted((a, read(a)[p][0]) for a, p in d.f.cells(read, seed) if read(a)[p][1])
        for seed in [(H, 8), (V, 10)]
    ]


def launch(read, u, c):
    writes = Counter()
    circuits = loops(read)
    for route, amount in [(list(pairwise(path)), 1) for path in PATHS] + list(
        zip(circuits, (u, c), strict=True)
    ):
        for a, z in route:
            assert (z, True) in read(a).values() and (a, True) in read(z).values()
            writes[a, z] += amount
            writes[z, a] -= amount
    div = Counter()
    for (a, z), v in writes.items():
        div[a] += v
    assert div == Counter(
        {
            D: 1,
            G: 1,
            H: 1,
            V: -3,
            1549354378: 1,
            1549354383: 1,
            1549354425: -3,
            1549365832: 1,
        }
    )
    initial = [writes[k] for k in d.EDGES]
    assert initial == [0, c, u - c]
    return initial


def stocks(initial, h, stop=6, erase=False):
    """Lower site distribution in V,H,G order. Keep the complete charge writes."""
    hist = np.zeros(3)
    for letter in [1, 2, 3]:
        sector = Sector(d.EDGES, {D: letter, G: 1, H: h, V: 5}, initial)
        assert sector.layers == ((0,), (1,), (2,))
        jumps = np.asarray(sector.fluxes) - initial
        if erase:
            assert stop == 6
            start = sector.evolve(3)
            prob = np.zeros(len(start))
            for side in (True, False):
                x = start * ((jumps[:, 2] == 0) == side)
                scale = np.linalg.norm(x)
                prob += abs(sector.evolve(3, x / scale)) ** 2 * scale**2
        else:
            prob = abs(sector.evolve(stop)) ** 2
        for p, jump in zip(prob, jumps, strict=True):
            if jump[0]:
                assert p == 0
                continue
            hist[[(0, 0, 0), (0, 0, -4), (0, 4, -4)].index(tuple(jump))] += p / 3
    return hist


def fields(chart):
    """Subtract the frozen trial at each pilot setting. Unit changes on HV, HG."""
    drives = [d.drive(chart, 0, stop=3, charge=x, hg=y) for x, y in ((1, 0), (0, 1))]
    return np.array([[a[i, n] for a in drives] for i, n in ((2, 2), (3, 3))], float)


def panel(chart, read, setting, erase=False):
    u, c, s, t = setting
    rows = []
    for sign in (-1, 1):
        addr = launch(read, u + sign * s, c + sign * t)
        rows.append([stocks(addr, h, erase=erase) for h in (1, 2)])
    hist = np.array(rows)
    # h=1,2 are the two extremes of w. Signed pilot derivative for each.
    jumps = hist @ np.array([[0, 0], [-4, 0], [-4, 4]])
    remote = jumps @ fields(chart).T

    def slope(y):
        return ((y[1, 1] - y[0, 1]) - (y[1, 0] - y[0, 0])) / 2

    return dict(
        hist=hist.tolist(),
        remote=remote.tolist(),
        hv_hg_slope=slope(jumps).tolist(),
        p_r_slope=slope(remote).tolist(),
    )


def read():
    chart, reader = d.field()
    return dict(
        manifest_sha256=d.f.MANIFEST,
        loops=loops(reader),
        arms={name: panel(chart, reader, z) for name, z in SETTINGS.items()},
        unread=panel(chart, reader, SETTINGS["balanced"], True),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2, allow_nan=False) + "\n")
