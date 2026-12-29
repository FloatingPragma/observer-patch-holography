from collections import Counter
from itertools import product
import json
from pathlib import Path

from . import clocks, trial
from ..echo import blind, chart
from ... import law, reader


def test_all_reference_patterns():
    for m in (5, 6):
        patterns = list(product((-1, 1), repeat=m))
        assert sum(clocks.period(row) <= 2 for row in patterns) == (2 if m == 5 else 4)
        assert sum(clocks.period(row) % 2 for row in patterns) == (0 if m == 5 else 8)
        for tags in patterns:
            phase = tags
            for d in range(13):
                assert clocks.rotate(tags, d) == phase
                phase = tuple(-x for x in phase[-1:]+phase[:-1])
            a = clocks.Stamp((1, -1), tags, tags)
            for d in (5, 6):
                b = clocks.Stamp(clocks.quarter(a.turn, d), clocks.rotate(tags, d),
                                 clocks.rotate(tags, d))
                assert clocks.intervals(a, b, 11)[2] == (
                    set(range(d % 4, 12, 4)) if tags == tags[2:]+tags[:2] else {d})


def test_cycle_incidences_and_catalogue():
    for level in (0, 1):
        near = law.network.levels()[level][0].across.tolist()
        edges = trial.links(near)
        assert len(trial.catalogue(edges)) == 1+2*len(edges)
        if not level:
            continue
        rings = {i: tuple(row) for row in blind.cycles(edges) for i in row}
        counts = Counter()
        for start in range(len(edges)):
            i, refs = start, set()
            for r in range(1, 6):
                if r >= 4:
                    h, k = divmod(i, 3)
                    refs.update(rings[3*h+j] for j in range(3) if j != k)
                i = trial.step(edges, i, -1)
            assert rings[start] not in refs
            counts[tuple(sorted(map(len, refs)))] += 1
        assert counts == {(5, 6, 6): 180, (6, 6, 6): 60}


def test_local_stamps_against_separate_remote_words():
    for level, i in [(0, 3), (1, 0), (1, 61), (1, 218)]:
        near = law.network.levels()[level][0].across.tolist()
        edges, wiring = trial.links(near), reader.wiring(near)
        rows = {x: ring for ring in blind.cycles(edges) for x in ring}
        sizes = {x: len(row) for x, row in rows.items()}
        seed, launch = list(trial.schedule(edges, level))[i]
        raw = law.settle(level, seed, "agreement", negatives=launch)
        books = law.turn.record(level, raw)["books"]
        guess = trial.catalogue(edges)[trial.signature(books)]
        assert guess == (i, -1)
        frames, route = trial.check(books, near, edges, guess)
        pair = []
        for r in ((4, 5) if level else (1,)):
            pair.append(trial.measure(near, books, frames, route, sizes, r))
            for t in (r, r+sizes[i]):
                h, k = divmod(route[t-1], 3)
                for j in range(3):
                    if j == k:
                        continue
                    ring = rows[3*h+j]
                    pos = ring.index(3*h+j)
                    remote = tuple(chart.inputs(books[x//3], wiring[x//3], t)[x % 3]
                                   for x in ring[pos:]+ring[:pos])
                    assert clocks.ring_phase(near, h, j, books[h], t, len(ring), t == 1) == remote
        if level:
            joint, aliases = trial.compare(i, pair)
            assert joint[1] == 1
            assert bool(aliases) == (i in (61, 218))


def test_released_counts():
    small, large = json.loads(Path(__file__).with_name("results.json").read_text())
    for item in (small, large):
        assert sum(x[-1] for x in item["counts"]) == item["readings"]
    assert small["unique"] == [0, 59, 59, 60]
    assert large["unique"] == [0, 0, 440, 478]
    assert sum(row[-1] for row in large["joint"] if row[1] == 1 and not row[3]) == 240
    assert sum(row[-1] for row in large["joint"] if row[2]) == 5
    assert len(large["aliases"]) == 2
