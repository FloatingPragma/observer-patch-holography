"""Extract a single interval from the paid issue/receipt order in Mario's panels."""
from itertools import product
from pathlib import Path
import runpy

PANEL = runpy.run_path(str(Path(__file__).resolve().parents[1] / "moving.py"))


def read(key):
    data = PANEL["load"](key)
    chart, stats = PANEL["fronts"](data)
    if chart is None:
        assert key == "thin" and stats["addresses"] == 34
        return "calibration refused (34 distinct addresses)"

    points, delays = chart
    order = PANEL["causal"](data, delays)
    start = (0, data["origin"])
    end_station, = (u for u, xy in points.items() if xy == (4, -2))
    end = (4, end_station)
    interval = sorted(b for a, b in order if a == start and (b, end) in order)
    grid = {}
    for event in interval:
        t, station = event
        x, y = points[station]
        assert x == t
        grid[event] = -y, t+y
    assert len(interval) == 9
    assert set(grid.values()) == set(product(range(3), repeat=2))
    for a, b in product(interval, repeat=2):
        i, j = grid[a]
        k, l = grid[b]
        assert ((a, b) in order) == (i <= k and j <= l)

    middle = [u for t, u in interval if t == 2]
    assert len(middle) == 3
    return {"start": start, "end": end, "middle": middle,
            "events": len(interval), "ordered comparisons": len(interval)**2}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for case in ("3", "reverse", "202", "thin"):
        print(case, read(case))
