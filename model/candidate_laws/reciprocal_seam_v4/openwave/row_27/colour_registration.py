"""First simultaneous adjacency of two charged visitors, with a blind colour calibration."""

from itertools import cycle
import json
from math import hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ...charts import booked_generators
from ..row_26 import probe_guide as guide

OUT = Path(__file__).with_suffix(".json")
CAL = (1, 4, 6)
PAIRS = ((2, 4), (3, 5))


def meeting(sheet, pair):
    _, layers, _, _ = guide.open_guide(sheet, pair, (1, 2), field=0)

    def actual(x, y):
        return x, y if y else 7 + pair.index(x)

    edges = {actual(*e): 0 for layer in layers for e in layer}
    adjacent = {frozenset(q) for q in edges}
    # Histories on charges only. Do not assign probabilities to paths that
    # may still interfere. Neither direction of a prior meeting is admitted.
    paths = [((7, 8), [])]
    for t, layer in enumerate(cycle(layers), 1):
        assert t <= 4
        for key in layer:
            i, j = actual(*key)
            nxt = []
            for pos, h in paths:
                if i not in pos and j not in pos:
                    nxt.append((pos, h))
                    continue
                assert not (i in pos and j in pos)
                moved = tuple(j if a == i else i if a == j else a for a in pos)
                nxt.extend([(pos, h + [(i, j, 0)]), (moved, h + [(i, j, 1)])])
            paths = nxt
        first = [p for p in paths if frozenset(p[0]) in adjacent]
        if first:
            break
    ((arrival, path),) = first
    # On these first paths every relevant seam is new. Neutral-only
    # operations between them act unitarily on unmeasured letters.
    assert len({(i, j) for i, j, _ in path}) == len(path)
    pos = {7, 8}
    prob = 1.0
    for i, j, go in path:
        e = edges[i, j]
        delta = 1 if j in pos else -1
        d = ((e + delta) ** 2 - e**2) / 216
        g = pi / 4
        w = hypot(g, d)
        swap = (g * sin(w) / w) ** 2
        prob *= swap if go else 1 - swap
        if go:
            pos ^= {i, j}
    assert pos == set(arrival)
    return t, arrival, path, prob


def ports(sheet, pair):
    return [sheet[1][i, i + 1 if i % 2 == 0 else i - 1][3] for i in pair]


def overlap(a, b):
    return float(np.trace(a @ b).real)


def report():
    rays = booked_generators()[:, :3, :3]
    low = (3 - sqrt(5)) / 10
    _, eig = np.linalg.eigh(rays[1] + rays[4])
    # A phase invisible to the first two alignment settings.
    flip = np.eye(3) - 2 * np.outer(eig[:, 0], eig[:, 0].conj())
    table = []
    for key, sheet in guide.registration().items():
        for pair in PAIRS:
            t, arrival, path, prob = meeting(sheet, pair)
            a, b = ports(sheet, pair)
            assert not set(CAL) & {a, b}
            xi = overlap(rays[a], rays[b])
            assert min(abs(xi - 1), abs(xi - low)) < 1e-13
            xi = 1.0 if xi > 0.5 else low
            table.append(
                dict(
                    entry=key,
                    pair=pair,
                    arrival=arrival,
                    stop=t,
                    history=path,
                    ports=[a, b],
                    meet=prob,
                    meet_and_odd=prob * (1 - xi) / 2,
                    xi=xi,
                    alternate_xi=overlap(rays[a], flip @ rays[b] @ flip),
                    plane_square=7 if xi == 1 else 4,
                    full_square=1 + 4 / sqrt(5) + 4 * sqrt(xi),
                )
            )
    return dict(
        manifest=json.loads(guide.INPUTS.read_bytes())["manifest"],
        priority=guide.PIN,
        initial_active_flux=0,
        calibration=CAL,
        calibration_xi=[[overlap(rays[i], rays[j]) for j in CAL] for i in CAL],
        flip_xi=[overlap(rays[i], flip @ rays[i] @ flip) for i in CAL],
        cases=table,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
