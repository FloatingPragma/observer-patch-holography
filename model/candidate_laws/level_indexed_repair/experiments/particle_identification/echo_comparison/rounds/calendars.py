"""Exact bounds on the simultaneous dating of 90 directed intake records."""
from bisect import bisect_left
from collections import deque
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
# Each entry (author, closing index, receiver closing index) points
# to the author of the next entry. A repeated author is allowed.
LOOPS = (
    ((194,1268,1143), (200,1145,1269)),
    ((200,1151,1275), (194,1276,1403), (50,1402,1149)),
    ((8,1424,1421), (50,1423,1453), (25,1454,1461), (7,1462,1435),
     (0,1434,1423)),
    ((25,1443,1414), (8,1415,1412), (50,1414,1444)),
    ((7,1460,1423), (8,1424,1421), (50,1423,1453), (25,1454,1461)),
    ((8,1425,1453), (25,1454,1461), (7,1462,1435), (0,1437,1426)),
    ((25,1448,1430), (0,1431,1420), (8,1421,1418), (50,1420,1450),
     (25,1451,1433), (0,1434,1423), (8,1424,1421), (50,1423,1453),
     (25,1454,1461), (7,1462,1435), (0,1437,1426), (8,1427,1364),
     (32,1363,1159), (200,1158,1415), (50,1417,1447)),
    ((200,1158,1358), (32,1360,1287), (194,1289,1361), (32,1363,1159)),
)
# Positive multipliers for the eight inequalities, then for an extra
# copy of loop 3 when testing the specific two-interval comparison.
LOW = (444271304,1176957053,589161082,588478413,348559662,588478413,352238661,386506449)
TEST = {
    (Q(439,100), Q(218,100)): (110503,292887,67125,146432,86762,146432,87594,96160,79835),
    (Q(44,10), Q(2)): (6617,17655,4358,8816,5246,8816,5231,5779,4778),
    (Q(45,10), Q(1)): (539,1545,662,762,473,762,414,490,390),
}
# Lower periods for a feasible chart. Only ratios matter.
PERIOD = {0:1507575, 151:1952358, 194:1300905, 200:2854930, 25:1000000,
          32:2482221, 50:1597297, 7:1227832, 781:3473510, 8:1194534}


def books():
    seed = 20270131
    raw = decompress((HERE / f"{seed}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == run_path(str(HERE/"read.py"))["CASES"][seed][0]
    table = json.loads(raw)["readings"]
    cuts = {int(u): [0]+v for u, v in table["cuts"].items()}
    col = {}
    for a, b in permutations(cuts, 2):
        marks = table["marks"][f"{a}/{b}"]
        assert len(marks)+1 == len(cuts[b]) and marks == sorted(marks)
        col[a,b] = [0]+[bisect_left(cuts[a], m) for m in marks]
        assert [cuts[a][i] for i in col[a,b][1:]] == marks
    return cuts, col


def prove(col, factor, weights, ratio=None):
    # Each row has strictly negative dot product with the positive lower
    # periods (and optional nonnegative excess). A nonnegative weighted
    # sum rules out the proposal, regardless of origins or time units.
    totals = dict.fromkeys([*PERIOD, "excess"], Q(0))
    loops = LOOPS if ratio is None else LOOPS+(LOOPS[2],)
    assert all(w > 0 for w in weights)
    for row, (loop, w) in enumerate(zip(loops, weights, strict=True)):
        for (a, i, j), (b, k, _) in zip(loop, loop[1:]+loop[:1]):
            assert col[a,b][j] >= i
            n = k-j
            if ratio is not None and row == 2 and b == 0:
                assert (j, k) == (1435, 1434)
                totals[0] -= 2*w*ratio
                totals["excess"] -= w*ratio
            else:
                totals[b] += w*n*(1 if n >= 0 else factor)
                if ratio is not None and row == 5 and b == 0:
                    assert (j, k) == (1435, 1437)
                    totals["excess"] += w
    assert min(totals.values()) >= 0 and totals[0] > 0


def chart(cuts, col, periods, factor):
    # Integer difference constraints. Each edge requires t[y] >= t[x]+gap.
    points = [(u, j) for u in periods for j in range(1, len(cuts[u]))]
    edges = {p: [] for p in points}
    for u, r in periods.items():
        assert r > 0
        for j in range(1, len(cuts[u])-1):
            edges[u,j].append(((u,j+1), r*factor.denominator))
            edges[u,j+1].append(((u,j), -r*factor.numerator))
    for a,b in permutations(periods, 2):
        column = col[a,b]
        for j in range(1, len(column)):
            if column[j] > column[j-1]:
                edges[a,column[j]].append(((b,j), 1))
    dates = dict.fromkeys(points, 0)
    queue = deque(sorted(points, key=lambda p: p[1]))
    pending = set(points)
    iters = 0
    while queue:
        x = queue.popleft()
        pending.remove(x)
        iters += 1
        assert iters < 1000*len(points)
        for y, gap in edges[x]:
            if dates[y] < dates[x]+gap:
                dates[y] = dates[x]+gap
                if y not in pending:
                    pending.add(y)
                    queue.append(y)
    # Recheck every closing comparison directly, including repeated marks.
    for (a,b), marks in col.items():
        if a in periods and b in periods:
            assert all(not i or dates[a,i] < dates[b,j] for j,i in enumerate(marks))
    for u in periods:
        spans = [dates[u,j]-dates[u,j-1] for j in range(2, len(cuts[u]))]
        assert min(spans) >= periods[u]*factor.denominator > 0
        assert max(spans) <= periods[u]*factor.numerator
    return dates


def check():
    cuts, col = books()
    assert cuts[0][1434:1438] == [3425,3426,3427,3428]
    assert sum(len(v)-1 for v in cuts.values()) == 12722
    assert col[32,50][1400] >= 1346 and col[50,200][1149] >= 1402
    assert col[200,32][1347] >= 1150
    prove(col, Q(438914,100000), LOW)
    for (factor, ratio), weights in TEST.items():
        prove(col, factor, weights, ratio)
    # Keep each observer's lower period the same across its nine pair
    # comparisons. Only the internal dates may be chosen separately.
    pair = {0:1000, 151:1803, 194:1250, 200:1733, 25:1000,
            32:1000, 50:1202, 7:1000, 781:2704, 8:1000}
    assert pair.keys() == cuts.keys() == PERIOD.keys()
    for a,b in combinations(pair, 2):
        chart(cuts, col, {a:pair[a], b:pair[b]}, Q(3))
    print("All 45 pairs fit at three with shared lower periods.")
    dates = chart(cuts, col, PERIOD, Q(438915,100000))
    long = dates[0,1435]-dates[0,1434]
    two = dates[0,1437]-dates[0,1435]
    assert Q(long, two) > Q(218,100)
    print(len(dates), "closes. Spread above 4.38914, feasible at 4.38915.")
    print("Observer 0 receipt credits", cuts[0][1434:1438], "example ratio", Q(long, two))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
