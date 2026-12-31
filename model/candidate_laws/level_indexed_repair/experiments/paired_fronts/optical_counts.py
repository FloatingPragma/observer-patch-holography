"""Check a necessary condition on volume for all homogeneous expansion histories."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
import runpy

O = runpy.run_path(str(Path(__file__).with_name("optical.py")))
R = O["R"]
SPANS = ((1, 13), (1, 7), (4, 10), (7, 13))


def interval(paths, u, a, b):
    """Count strict interior book entries, in six door slots, on all routes."""
    start, end = paths.receipts[u][3*a-1], paths.receipts[u][3*b-1]
    bit = paths.index[u] << (a*len(paths.origins))
    todo, seen = [(u, end)], set()
    while todo:
        v, i = todo.pop()
        if (v, i) in seen or not paths.after(v, i) & bit:
            continue
        seen.add((v, i))
        if (v, i) == (u, start):
            continue
        assert i > 0
        todo.append((v, i-1))
        if (v, i) in paths.ask:
            payer, payment = paths.ask[v, i]
            todo.append((payer, paths.sends[payer, v][payment]))
    seen.remove((u, start))
    seen.remove((u, end))
    counts = Counter(paths.raw[v][i-1] % 8 for v, i in seen)
    return tuple(counts[i] for i in range(6))


def check(key):
    data = R["source"](key)
    points = R["labels"](data)
    if points is None:
        return None
    ids = {p: u for u, p in points.items()}
    panel = [ids[p] for p in O["RIM"]]
    paths = R["T"]["M"]["P"]["Paths"](dict(data, panel=panel, beacons=[]), 13)
    try:
        return {u: tuple(interval(paths, u, a, b) for a, b in SPANS) for u in panel}
    finally:
        paths.after.cache_clear()


def bounds(rows):
    whole, early, middle, late = rows
    assert early == middle == late and min(middle) > 0
    ratios = [Fraction(x, y) for x, y in zip(whole, middle)]
    outer, inner = sum(whole[3:]), sum(middle[3:])
    return outer, inner, max(ratios), Fraction(10*inner-outer, 10*inner+outer)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for case in ("4", "3", "reverse", "202", "thin"):
        print(case)
        for home, spans in (check(case) or {}).items():
            print(home, *bounds(spans))
