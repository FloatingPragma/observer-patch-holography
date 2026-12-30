"""Predict a distant purchase from the full-turn work survey and the initial doors."""

from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
GUIDE = HERE.parent
WORK = run_path(str(GUIDE / "read.py"))
FLAT = run_path(str(GUIDE / "work_ratio/native.py"))
DOSE = 2**20


def window(number, gain, lower, upper):
    # The integral count rises by at most one on a launch. Find when it
    # can, and when it must, reach the requested delivery number.
    return ceil((number - upper) / gain), floor((number - 1 - lower) / gain) + 1


def work_bounds(d, source):
    FLAT["flat_calibration"](d, WORK)
    target = 30 - source
    vector = WORK["solve"]([Q(i == target) for i in range(31)], 6)
    gain = vector[source] / vector[target]
    assert gain == Q(2255, 198949631)
    # Equal and opposite endpoint drives give sums and differences of the
    # two reflected columns of the measured closed-turn response.
    same, cross = vector[target], vector[source]
    even, odd = same + cross, same - cross
    assert (even - odd) / (even + odd) == gain
    workers = set(range(target)) if source < target else set(range(target + 1, 31))
    side = d["sides"][source][0]
    workers.add(side)
    h = {i: x / same for i, x in enumerate(vector)}
    h[side] = h[source] / 3
    lower = upper = Q(0)
    for u in workers:
        deltas = [h.get(v, 0) - h[u] for v in d["chart"][u][0]]
        assert sum(deltas) == 0
        first = d["hands"][u]
        prefix = (0, deltas[first], -deltas[(first + 2) % 3])
        lower += min(prefix)
        upper += max(prefix)
    assert 1 < upper - lower < 1 + gain
    assert ceil(DOSE * gain + lower) == floor(DOSE * gain + upper) == 12
    return gain, lower, upper


def forecast(d, source):
    gain, lower, upper = work_bounds(d, source)
    return [window(n, gain, lower, upper) for n in range(1, 13)]


def books(level):
    return json.loads(gzip.decompress((GUIDE / f"level{level}.json.gz").read_bytes()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (3, 202):
        for source in (9, 21):
            windows = forecast(books(level), source)
            print(
                level,
                source - 15,
                "first",
                windows[0],
                "twelfth",
                windows[-1],
                "count",
                12,
            )
