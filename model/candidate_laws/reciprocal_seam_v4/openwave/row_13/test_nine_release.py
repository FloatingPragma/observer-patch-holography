"""Charge support, coherent margins, native launch and false-positive controls."""

import json
from pathlib import Path

import numpy as np

from . import nine_release as a

s = a.s
DATA = json.loads(Path(a.__file__).with_suffix(".json").read_bytes())
STOP = DATA["stops"]
ERR = 10_000


def test_release():
    a.verify(a.read(), DATA)
    # Separate update via charge phases and the registered unequal-stock blocks.
    g = s.Guide()
    p = s.p.e.m
    swaps = [(np.eye(5) + q - 1j * (np.eye(5) - q)) / 2 for q in g.signs]
    gates = [p.gate(k, g.data, swaps) for k in range(9)]
    phase = np.exp(-1j * (g.data[-1] ** 2).sum(1) / 108)
    x = a.launches().reshape(-1, 5, 2)
    ask = a.detector(g)
    for n, expected in enumerate(STOP):
        a.verify({"stops": [ask(x)]}, {"stops": [expected]})
        if n < a.END:
            x *= phase[:, None, None]
            for k in s.LAYERS[n % 4]:
                gates[k](x)


def test_reach():
    # Rank intervals reached by the change on link 8.
    start = 10
    for n in range(1, 11):
        links = s.LAYERS[(n - 1) % 4]
        if 8 in links:
            start = min(start, 8)
        if start - 1 in links:
            start -= 1
        assert start == [10, 10, 8, 8, 8, 7, 7, 7, 6, 5][n - 1]
    for row in STOP[:10]:
        for j, tag, onset, complete in (
            (0, "N", 219_000_000, 107_000_000),
            (1, "P", 3_000_000, 700_000),
        ):
            first = row[tag]["first_two"]
            both = row[tag]["both"]
            assert first[j] > onset + ERR and both[j] > complete + ERR
            assert first[1 - j] == both[1 - j] == 0
    assert (
        STOP[7]["N"]["terminal"][1] - STOP[7]["P"]["terminal"][1] > 6_000_000 + 2 * ERR
    )
    assert STOP[10]["N"]["both"][1] > 1_300_000 + ERR
    assert STOP[10]["P"]["both"][0] > 100_000 + ERR


def test_collective():
    for n, row in enumerate(STOP):
        for question in ("triples", "all_even", "excess"):
            x, y, c, b = row[question]
            assert abs((x + y - np.hypot(x - y, 2 * c)) / 2 - b) < 3
        assert row["all_even"][3] > 600_000_000 + ERR
        assert row["triples"][3] > 30_000_000 + ERR
        if n <= 12:
            assert row["triples"][3] > 70_000_000 + ERR
            assert row["excess"][3] > 23_000_000 + 2 * ERR
        if n <= 17:
            assert row["excess"][3] > 900_000 + 2 * ERR
    assert STOP[18]["excess"][1] < -10_000_000 - 2 * ERR
