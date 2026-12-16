"""Five matched turns, all-slot signed clocks and a common range check."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import three_homes as h

OUT = Path(__file__).with_suffix(".json")
PANELS = [
    [8054, 12587, 10800, 7061, 13988, 9533, 8036, 10433],
    [8054, 7757, 8051, 7061, 5659, 5649, 5855, 13648],
    [8054, 7757, 10440, 7061, 10415, 5649, 7769, 10819],
    [8054, 5054, 10800, 8053, 5842, 4078, 10801, 7768],
    [8054, 7059, 10800, 5854, 9510, 5051, 8034, 10441],
]
WEIGHTS = np.array([1, 2, 2, 2, 2])
AXES = list(combinations(range(1, 4), 2))
EDGES = list(combinations(range(4), 2))
for k, (a, b) in enumerate(AXES):
    EDGES.extend((i, 4 + k) for i in (0, a, b))
EDGES.extend([(0, 7), (2, 7), (3, 7)])


def closures():
    # Linear combinations of the 18 squared chords, in EDGES order.
    c = np.zeros((4, 18), int)
    for k, (a, b) in enumerate(AXES):
        p = 4 + k
        for edge in ((0, a), (0, b), (a, p), (b, p)):
            c[k, EDGES.index(edge)] = 1
        for edge in ((0, p), (a, b)):
            c[k, EDGES.index(edge)] = -1
    for i in (2, 3, 7):
        c[3, EDGES.index((0, i))] = 3
    for edge in ((2, 3), (2, 7), (3, 7)):
        c[3, EDGES.index(edge)] = -1
    return c


def registration():
    data = h.screen_inputs.read()
    ix = np.searchsorted(data["ids"], PANELS)
    assert np.array_equal(np.array(data["ids"])[ix], PANELS)
    routes = h.screen_counts.terminal_counts(data)[ix]
    labels = {tuple(v): n for n, *v in data["routes"]}
    marks = np.array(
        [[[labels[tuple(v)] for v in pair] for pair in group] for group in routes]
    )
    rel = routes - routes[:, :1]
    for k, (i, j) in enumerate(AXES):
        assert np.array_equal(rel[:, 4 + k], rel[:, i] + rel[:, j])
    assert np.array_equal(rel[:, 7], -rel[:, 6])
    sq = np.stack(
        [((rel[:, i] - rel[:, j]) ** 2).sum((1, 2)) for i, j in EDGES], axis=1
    )
    assert not (sq % 4).any() and (sq == sq[0]).all()
    return marks, sq[0] // 4


def measure(marks):
    ports, areas = h.field.chart()
    g = h.gram(ports)
    requests = defaultdict(set)
    for group in marks:
        for i, j in EDGES:
            for x, y in zip(group[i], group[j], strict=True):
                if x != y:
                    requests[int(x)].add(int(y))
                    requests[int(y)].add(int(x))
    assert all(len(h.field.known(ports[x], areas)) == 3 for x in requests)
    taps = {x: h.launch(x, others, ports, areas, g) for x, others in requests.items()}
    for x, targets in taps.items():
        for y, (t, k, block) in targets.items():
            assert taps[y][x] == (t, k, [list(row) for row in zip(*block, strict=True)])
    clocks = np.array(
        [
            [
                [
                    taps[x][y][0] if x != y else 0
                    for x, y in zip(group[i], group[j], strict=True)
                ]
                for i, j in EDGES
            ]
            for group in marks
        ]
    )
    return clocks, taps


def report():
    marks, square = registration()
    clock, taps = measure(marks)
    leading = [
        v[:2] for x, targets in taps.items() for y, v in targets.items() if x < y
    ]
    counts = Counter(t for t, _ in leading)
    peak = min(a for _, a in leading)
    c = closures()
    assert not (c @ square).any()
    per_leg = (clock**2).transpose(0, 2, 1) @ c.T
    total = per_leg.sum(1)
    assert np.min(per_leg[:, :, :2].sum(2)) == 2
    return dict(
        manifest=h.screen_inputs.MANIFEST,
        registration=h.screen_patch.PIN,
        extract=h.screen_inputs.EXTRACT,
        panels=PANELS,
        edges=EDGES,
        marks=len(taps),
        unique_links=len(leading),
        front_counts={str(t): counts[t] for t in sorted(counts)},
        least_peak=str(peak),
        least_return=str(peak**2),
        fronts=[["%d%d" % (i, j) for i, j in panel] for panel in clock],
        range_squares=square.tolist(),
        twice_closures=total.tolist(),
        weighted_closures=[str(Q(int(v), 18)) for v in WEIGHTS @ total],
        scope="Stopped field, prompt signed controls, both sorted legs in each two-digit onset.",
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
