"""Locate a common paid reaction in the actual opposed-source records."""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RING = run_path(str(HERE.parent / "angular_scan/ring.py"))
STANDARD = RING["REFERENCE"]


def paid_component(books, a, sites, chart):
    neighbours = defaultdict(set)
    for key, raw in books.items():
        station = int(key)
        for ticket in bytes.fromhex(raw):
            if ticket < 3:
                other = sites.index(chart[str(sites[station])][0][ticket])
                neighbours[station].add(other)
                neighbours[other].add(station)
    seen = {a}
    pending = [a]
    while pending:
        for other in neighbours[pending.pop()] - seen:
            seen.add(other)
            pending.append(other)
    return seen


def measure():
    bank = STANDARD["load"](STANDARD["PAIRED"] / "books.json.gz")
    sites, chart = bank["sites"], bank["chart"]
    recurrent, _, _ = RING["panels"]()
    pairs = list(combinations_with_replacement(range(6), 2))
    for sample in (recurrent, range(729)):
        rows = []
        for a in range(3):
            b = a + 3
            counts = Counter()
            for n in sample:
                books = bank["pairs"][n][pairs.index((a, b))]
                ends = STANDARD["recover"](books, (a, b), sites, chart)
                connected = b in paid_component(books, a, sites, chart)
                if not connected:
                    left, right = (bank["singles"][n][s] for s in (a, b))
                    assert left.keys().isdisjoint(right)
                    assert (left | right) == books
                angle = (ends[0] - a) % 3 if ends[1] - ends[0] == 3 else 3
                counts[connected, angle] += 1
            rows.append(
                tuple(
                    tuple(counts[flag, j] for j in range(4)) for flag in (False, True)
                )
            )
        assert rows.count(rows[0]) == 3
        print(len(sample), "openings per axis. Separate and connected books:", rows[0])
        yield rows[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    measured = list(measure())
    assert measured == [
        ((57, 5, 9, 130), (11, 5, 1, 102)),
        ((175, 26, 10, 318), (14, 11, 3, 172)),
    ]
    separate, shared = measured[0]
    assert sum(separate[:3]) == 71 and sum(shared[:3]) == 17
    front, side, _ = (separate[i] + shared[i] for i in range(3))
    ratio = sqrt(side / front)
    speed_squared = (1 - ratio) / (1 - ratio / 4)
    assert 0.28 < sqrt(1 - speed_squared) / 2 < 0.29
    assert shared[1] ** 3 == 125 and shared[2] ** 3 == 1
    assert shared[1] - 2 == shared[2] + 2
