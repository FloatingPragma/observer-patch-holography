"""Extract only the seven named receivers used in the curved-space comparison."""

from collections import Counter
from pathlib import Path
import runpy

R = runpy.run_path(str(Path(__file__).with_name("ring.py")))
RIM = ((-4, 0), (-4, 4), (0, 4), (4, 0), (4, -4), (0, -4))


def check(key):
    data = R["source"](key)
    points = R["labels"](data)
    if points is None:
        return None
    ids = {p: u for u, p in points.items()}
    centre = ids[0, 0]
    rim = tuple(ids[p] for p in RIM)
    panel = [centre, *rim]
    # Only these seven origins and their later marks need to be propagated.
    paths = R["T"]["M"]["P"]["Paths"](dict(data, panel=panel, beacons=[]), 14)
    totals = Counter()

    def compare(u, v, gap, expected):
        for k in range(15-gap):
            end = paths.receipts[v][3*(k+gap)-1]
            found = paths.after(v, end) & (paths.index[u] << (len(panel)*k))
            assert bool(found) == expected, (u, v, k, gap)
            totals[gap] += 1

    try:
        for i, u in enumerate(rim):
            for v in (centre, rim[i-1]):
                compare(u, v, 4, True)
                compare(v, u, 4, True)
            compare(u, rim[i-2], 7, False)
            compare(rim[i-2], u, 7, False)
    finally:
        paths.after.cache_clear()
    return centre, rim, dict(totals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for case in ("4", "3", "reverse", "202", "thin"):
        print(case, check(case))
