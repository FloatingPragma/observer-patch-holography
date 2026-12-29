"""Identify the slope before reading the other directions or the mounted address."""

from collections import Counter
from fractions import Fraction
import gzip
from itertools import combinations, product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
T = runpy.run_path(str(HERE / "timing.py"))
M = T["M"]


def inverse(t):
    """Return every admissible rate and intercept for this receiver alone."""
    assert len(t) == 3
    possible = set()
    if None not in t:
        for i, j, k in product((0, 1), repeat=3):
            a = Fraction(t[1]-t[0], 2+j-i)
            if a > 0 and a*(2+k-j) == t[2]-t[1]:
                possible.add((a, t[0]-i*a))
    assert len({a for a, _ in possible}) <= 1
    return possible


def fractional(t):
    """Sharp bounds for range units per block with delays anywhere in [0,1]."""
    assert len(t) == 3 and t[0] < t[1] < t[2]
    limits = []
    for i, j in combinations(range(3), 2):
        gap = t[j]-t[i]
        limits.append((Fraction(2*(j-i)-1, gap), Fraction(2*(j-i)+1, gap)))
    return max(a for a, _ in limits), min(b for _, b in limits)


def score(raw, axis, point, blocks):
    row = T["five"](raw, blocks)
    choices = inverse(row[:3])
    x, y = point
    offsets = (x, y, -x-y)
    base = offsets[axis]
    displacements = (offsets[(axis+1) % 3]-base, offsets[(axis+2) % 3]-base)
    # Neither of the other directions occurs in this calculation.
    forecast = [{b+a*(d+e) for a, b in choices for e in (0, 1)}
                for d in displacements]
    stats = Counter(tests=1)
    if blocks:
        bounds = fractional(row[:3])
        assert bounds[0] <= 1 <= bounds[1]
        stats["fractional"] += bounds == (1, 1)
        # Check all five received dates against the actual mounted origin,
        # even when a different intercept would also cover the holdouts.
        nominal = (4+base, 6+base, 8+base, *(4+base+d for d in displacements))
        assert all(t-d in (0, 1) for t, d in zip(row, nominal, strict=True))
    stats["missing"] += None in row
    if not choices:
        stats["rejected"] += 1
    else:
        rates = {a for a, _ in choices}
        stats["unit"] += rates == {1}
        stats["other"] += rates != {1}
        stats["tied"] += len(choices) > 1
        stats["intended"] += (1, 4+base) in choices
    for marks, reading in zip(forecast, row[3:], strict=True):
        stats["size", len(marks)] += 1
        stats["hit"] += reading in marks
    return choices, stats


def check(key):
    with gzip.open(HERE / f"rate-{key}.json.gz") as f:
        data = json.load(f)
    run, base, _ = M["read"](key)
    for k in ("panel", "law"):
        assert data[k] == base[k]
    points = M["R"]["calibrate"](base)
    totals = {}
    for trial, config in zip(data["shots"], ((1477, False), (2411, True)), strict=True):
        opts, rows = trial
        seed, reverse = config
        assert opts == dict(base["options"], seed=seed, reverse_priority=reverse)
        expected = [sources for reserve, sources, _, _ in run["rows"] if not reserve]
        for blocks in (False, True):
            tally = totals[seed, blocks] = Counter()
            for (sources, records), opening in zip(rows, expected, strict=True):
                assert sources == opening and len(records) == 3
                assert len({tape for _, tape, _ in records}) == 1
                assert all(len(books) == len(data["panel"]) for _, _, books in records)
                for i, u in enumerate(data["panel"]):
                    estimates = []
                    for axis, (_, _, raw) in enumerate(records):
                        choice, counters = score(raw[i], axis, points[u], blocks)
                        tally.update(counters)
                        estimates.append({a for a, _ in choice})
                    tally["triple"] += all(s == {1} for s in estimates)
            assert tally["tests"] == 2052
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for case in ("3", "202"):
        for clock, result in check(case).items():
            print(case, clock, result)
