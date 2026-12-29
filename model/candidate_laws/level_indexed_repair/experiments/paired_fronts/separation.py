"""Compare the separation of measured profiles with actual endpoint matching."""

from collections import Counter
from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
B = runpy.run_path(str(HERE / "blind.py"))
M = runpy.run_path(str(HERE / "motion.py"))
R = B["R"]


def directions(pair):
    (x, y), (a, b) = pair
    return {i for i, equal in enumerate((x == a, y == b, x+y == a+b)) if equal}


def reach(a, b):
    return min(R["paired"](a, b), R["paired"](a, b[::-1]))


def profiles(table):
    def gap(a, b):
        return max(abs(u-v) for u, v in zip(table[a], table[b], strict=True))

    origin = ((0, 0), (0, 0))
    stats = Counter()
    for pair, row in table.items():
        (x, y), (a, b) = pair
        assert row == (max(x, a), max(y, b), -min(x+y, a+b),
                       -min(x, a), -min(y, b), max(x+y, a+b))
        if gap(origin, pair) <= 1:
            stats["ball"] += 1
            stats["column"] += x == a
            stats["diagonal"] += x == a and y == b
        stats["aligned"] += bool(directions(pair))
    for a, b in combinations(table, 2):
        observed, required = gap(a, b), reach(a, b)
        assert 1 <= observed <= required
        if directions(a) and directions(b):
            assert observed == required
            stats["exact"] += 1
        if observed != required:
            stats["under"] += 1
            stats["false_one"] += observed == 1
    return stats


def moving(points, paths):
    stats = Counter()
    for launch, path in paths.items():
        if len(launch) != 2:
            continue
        common, last = {0, 1, 2}, None
        widths = []
        for j, step in enumerate(path[::2]):
            if not set(step) <= points.keys():
                break
            pair = tuple(sorted(points[u] for u in step.elements()))
            axes = directions(pair)
            if not axes:
                break
            if last:
                assert reach(last, pair) <= 1
            common &= axes
            stats["aligned", j] += 1
            stats["fixed", j] += bool(common)
            widths.append(R["local"](*pair))
            last = pair
        else:
            stats["varied"] += len(set(widths)) > 1
    return stats


def check(key):
    _, table = B["measurement_table"](key)
    points = R["calibrate"](R["load"](key))
    _, paths = M["check"](key)
    return profiles(table), moving(points, paths)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for case in ("3", "202"):
        print(case, check(case))
