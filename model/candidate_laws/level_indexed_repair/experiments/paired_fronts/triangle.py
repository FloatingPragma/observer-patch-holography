"""An angle test using three first reports and four paid paths per receiver."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
M = runpy.run_path(str(HERE / "moving.py"))
PINS = {
    "3": "d5a36e513120b15bbce4cc5badd6addbf6654f1871850b694d2c4914f8ae6605",
    "reverse": "1253f53eeca45523ce72d389f588cf433c17cdffbbff7ef5b3486ac775c305aa",
    "202": "8993a2934adf145b3b25e23fe4291c5fa34782cf1da87e422067d3d926689725",
    "thin": "8d379e9a7acf6cc474b9dc0ec0f76be11317411f992ee46d8223d8b2c51884ea",
}


def panel(key):
    assert sha256((HERE / f"moving-{key}.json.gz").read_bytes()).hexdigest() == PINS[key]
    return M["load"](key)


def arrivals(data):
    """Use only the first receipt carrying each beacon, grouped locally in threes."""
    result = {}
    for u in data["panel"]:
        mask = [x >> 3 for x in bytes.fromhex(data["books"][str(u)][2]) if x % 8 >= 3]
        result[u] = tuple(next(1+i//3 for i, b in enumerate(mask) if b & bit)
                          for bit in (1, 2, 4))
    return result


def witness(data, dates):
    """Identify the six receivers by order alone. Check four transfers at each."""
    centre = data["origin"]
    labels = tuple(permutations((4, 8, 12)))
    if not all(list(dates.values()).count(t) == 1 for t in labels):
        return None
    homes = tuple(next(u for u, t in dates.items() if t == label) for label in labels)
    assert centre not in homes
    paths = M["P"]["Paths"](data, 12)
    try:
        for u in homes:
            for a, b in ((centre, u), (u, centre)):
                for n in (0, 8):
                    at = paths.receipts[b][3*(n+4)-1]
                    flag = paths.index[a] << (n*len(paths.origins))
                    assert paths.after(b, at) & flag
    finally:
        paths.after.cache_clear()
    return homes


def credit_spans(data, homes):
    """Use the exact first credits, with the opposed receiver second in each pair."""
    spans = {}
    for u in homes:
        dates = M["R"]["dates"](data["books"][str(u)][2])
        first, middle, last = sorted((1, 2, 4), key=dates.get)
        assert tuple(M["R"]["group"](dates, i) for i in (first, middle, last)) == (4, 8, 12)
        spans[first, last] = dates[last]-dates[first]
    pairs = tuple((spans[i, j], spans[j, i]) for i, j in ((1, 2), (1, 4), (2, 4)))
    assert all(abs(a-b) <= 1 for a, b in pairs)
    return pairs


def distance2(x, y, scale):
    return 4*scale**2*(x*x+x*y+y*y)/3


def construction(data, dates, scale=F(173, 200), delay=F(1, 10), radius=2000):
    """Fit the grouped reports and the positive path comparisons in the panel."""
    assert 0 < scale and 4*scale**2 < 3 and radius > 4
    # Distance to a point source at radius R adds between zero and this
    # amount to the plane arrival. The bound covers all three sources.
    error = F(16, 2*(radius-4))
    slack = (1+delay)/2-4*(1-scale)-error
    assert slack > 0
    points = {}
    for u, (i, j, k) in dates.items():
        x, y = i-8, j-8
        assert k == 8-x-y and max(abs(x), abs(y), abs(x+y)) <= 4
        points[u] = x, y
        assert distance2(x, y, scale) <= 16
        for group in (i, j, k):
            when = (15-delay)/2+scale*(group-8)
            # Even tied labels can use one report inside the common window.
            assert max(group-1, when+error) < min(group, when+delay)
    assert len(set(points.values())) == 61
    # The independent marked launches and the original book order.
    fitted, stats = M["fronts"](data)
    assert stats["fronts"] == 61**2 and points == fitted[0]
    reach = M["causal"](data, fitted[1])
    for (a, b), elapsed in fitted[1].items():
        x, y = points[a]
        i, j = points[b]
        if a != b:
            assert distance2(x-i, y-j, scale) < elapsed**2
    return slack, len(reach)


def check(key):
    data = panel(key)
    dates = arrivals(data)
    six = witness(data, dates)
    if six is None:
        assert key == "thin"
        return None
    return six, credit_spans(data, six), construction(data, dates)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    for case in PINS:
        print(case, check(case))
