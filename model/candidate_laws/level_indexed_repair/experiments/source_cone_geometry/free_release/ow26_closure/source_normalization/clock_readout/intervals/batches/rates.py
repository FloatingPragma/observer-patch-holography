"""What two receipt orders alone force about a shared comparison scale."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import pairwise


def reports(front):
    assert all(0 <= x <= y for x, y in pairwise([0, *front]))
    return [(i, j) for i, j in enumerate(front, 1) if j > 0]


def bounds(pair):
    """W_i learns P_j. P_l learns W_k. Keep nonzero inclusions only."""
    a, b = pair
    up, down = reports(a), reports(b)
    assert not up or up[-1][1] <= len(b)
    assert not down or down[-1][1] <= len(a)
    ratios = [[], []]
    for i, j in up:
        for l, k in down:
            assert i > k or l > j
            if i < k:
                ratios[0].append(Fraction(k-i, l-j))
            if l < j:
                ratios[1].append(Fraction(i-k, j-l))
    return max(ratios[0], default=0), min(ratios[1], default=None)


def scale(pair, low, high):
    """Make W regular. Put P above every W report delivered to it."""
    a, b = pair
    assert 0 < low <= high
    deliveries = reports(b)
    floor = [max(k + (j-l)*(low if j >= l else high) for l, k in deliveries)
             for j in range(1, len(b)+1)]
    gap = min(i-floor[j-1] for i, j in reports(a))
    assert gap > 0
    values = [x + gap/2 for x in floor]
    assert all(low <= y-x <= high for x, y in pairwise(values))
    assert all(values[j-1] < i for i, j in reports(a))
    assert all(k < values[l-1] for l, k in deliveries)
    return values


def test_pair(pair):
    lower, upper = bounds(pair)
    assert lower and upper
    # Reversing the instruments must invert the two constraints.
    assert bounds(pair[::-1]) == (1/upper, 1/lower)
    for readings, a, b in ((pair, lower, upper), (pair[::-1], 1/upper, 1/lower)):
        if a < b:
            scale(readings, (a+b)/2, (a+b)/2)
        else:
            scale(readings, b*1000/1001, a*1001/1000)
    return lower/upper


def survey(book, panel):
    data = book["load"](book["HERE"].parent / "paired.json.gz")
    widest = {}
    for peer, rows in data.items():
        values = [test_pair(r) for r in rows.values()]
        assert len(values) == 15 and min(values) > 1
        widest[peer] = max(values)
    assert widest == {"7": 58, "25": 34, str(book["C"]): 40}
    a, b = data["7"]["donor 1 plus 0,2"]
    assert a[56] == 15 and b[12] == 56 and b[15] == 86
    assert bounds((a, b)) == (29, Fraction(1, 2))

    runs = book["load"](book["HERE"] / "transfer.json.gz")
    counts = {}
    for label, _ in book["TRIALS"]:
        pairs = [r[label] if label == "single" else r[label]["marks"]
                 for r in panel.runs.values()]
        counts[label] = sum(test_pair(p) >= 1 for p in pairs)
    for label in runs["blank"]:
        counts[label] = sum(test_pair(r[label]["marks"]) >= 1 for r in runs.values())
    assert counts == dict(single=15, three=9, together=5, short=9, long=12,
                          race=8, empty=8, occupied=13)
    return counts


def sweep(book, panel):
    results = []
    for key, run in panel.runs.items():
        for i, row in enumerate(run["edges"]):
            for j, part in enumerate(row, i+1):
                events = book["join"](part, panel.ports)
                # Quotient out credits at the cut. Zero includes all earlier reports.
                pair = [book["carry"](events, bytes(len(panel.names)), a, b)[1]
                        for a, b in ((panel.c, panel.w), (panel.w, panel.c))]
                lo, hi = bounds(pair)
                if hi is not None and lo >= hi:
                    results.append((lo/hi, key, i, j))
    assert len(results) == 208 and len({key for _, key, _, _ in results}) == 9
    assert sum(x > 1 for x, *_ in results) == 65
    assert max(results) == (14, "blank", 2, 27)
    assert min(j-i for _, _, i, j in results) == 7


def earlier(book, panel):
    """For the earlier 75 singles, drop every nesting that crosses a clearance."""
    previous = book["load"](book["HERE"].parent / "paired.json.gz")
    data = book["PEER"]["extended"]()
    scores = Counter()
    for name, rows in previous.items():
        for key, (x, y) in rows.items():
            def tags(home):
                numbers = [None]
                start = panel.source["cases"][key]
                for n, raw in enumerate([start["formation"], start["pulse"],
                                         *(s["books"] for s in data["cases"][key]["shots"])]):
                    numbers.extend(n for d in bytes.fromhex(raw.get(str(home), "")) if d >= 3)
                return numbers

            w, p = tags(book["W"]), tags(name)
            assert len(w) == len(x)+1 and len(p) == len(y)+1
            lo, inv = 0, 0
            for i, j in enumerate(x, 1):
                for l, k in enumerate(y, 1):
                    if not k or not j or not w[i] == p[j] == w[k] == p[l]:
                        continue
                    if k > i:
                        lo = max(lo, Fraction(k-i, l-j))
                    if j > l:
                        inv = max(inv, Fraction(j-l, i-k))
            scores[lo*inv if lo*inv >= 1 else 0] += 1
    assert scores == {0: 37, 1: 2, 2: 3, 4: 3}


def within(book, panel):
    path = book["HERE"] / "within.json.gz"
    assert sha256(decompress(path.read_bytes())).hexdigest() == (
        "afc4734c53fb90f53acf4e6f8b77e6238891ddc0bed8f44f5bf3194a535063c1")
    saved = book["load"](path)
    assert saved.keys() == panel.runs.keys()
    for key, series in saved.items():
        before, after = series["before"], series["after"]
        panel.check_run(key, (1, 2), before)
        panel.check_run(key, (1, 2, 27), after)
        a, b = before["marks"]
        x, y = after["marks"]
        assert x[:len(a)] == a and y[:len(b)] == b
        pair = ([max(0, j-len(b)) for j in x[len(a):]],
                [max(0, k-len(a)) for k in y[len(b):]])
        lo, hi = bounds(pair)
        if key == "blank":
            assert panel.bills[key] == 6 and (lo, hi) == (7, Fraction(1, 2))
            assert not a and len(b) == 1
            assert (x[6], y[2], x[22], y[5]) == (2, 14, 8, 22)
            assert test_pair(pair) == 14
        else:
            assert panel.bills[key] < 6 and (hi is None or lo < hi)
            # Supply a fixed tick on each chain and check every reported link.
            tick = (lo + hi)/2 if hi else lo + 1
            lower = max((k-l*tick for l, k in reports(pair[1])), default=None)
            upper = min((i-j*tick for i, j in reports(pair[0])), default=None)
            assert lower is None or upper is None or lower < upper
