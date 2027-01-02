"""Test receipt clock conversions at 19, 8 and 21 of opening 1486."""

from bisect import bisect_right
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def marks(eight):
    # Only 8's signed entries. B is determined when the outgoing mark
    # arrives. A is recognized at the receipt itself.
    first, last = [], []
    n = 0
    for code in eight:
        n += code > 0
        if code == -19:
            assert len(first) == len(last)
            last.append(n)
        if code == 19 and len(first) < len(last):
            first.append(n)
    assert len(first) + 1 == len(last) and last[-1] == n
    assert all(p < a <= q for p, a, q in zip(last, first, last[1:]))
    return tuple(first), tuple(last)


def readings(first, n, unit, margin, delay):
    # t(A_k) >= k-1 + margin. All calculations use integer subdivisions.
    slow = (unit - 2 * margin) // 3
    fast = (unit + 2 * margin) // 2
    assert slow > 0 and 3 * slow == unit - 2 * margin
    assert 2 * fast == unit + 2 * margin
    # Start after acquiring A_2. Earlier dates are reconstructed.
    dates = [0]
    value = unit + margin
    for i in range(1, n + 1):
        if i < first[0]:
            dates.append(unit + margin - (first[0] - i) * fast)
            continue
        k = bisect_right(first, i)
        if i > first[0]:
            value += slow
        if first[k - 1] == i:
            value = max(value, k * unit + margin)
        result = value
        for j in range(k, bisect_right(first, i + delay)):
            result = max(result, (j + 1) * unit + margin - (first[j] - i) * fast)
        dates.append(result)
    return dates


def limits(first, last):
    # Sharp universal bounds on the shortest and longest steps from
    # the pair of chronological brackets. k=1 supplies only B_1.
    low, high = Q(0), Q(1)
    for gap in range(len(first)):
        width = max(y - x for x, y in zip(first, last[gap + 1 :]))
        if width:
            high = min(high, Q(gap + 1, width))
        separation = min(x - y for x, y in zip(first[gap:], last))
        low = max(low, Q(gap, separation))
    return low, high


def control(dates, first, last, unit):
    # Demonstrate strict room for the same registrations with a flat
    # link and a weak positive impulse. tau19 = 1,2,... in these units.
    assert len(last) <= 102
    assert -2 < Q(dates[1], unit) < Q(dates[-1], unit) <= 102
    # Both coordinates on either trajectory change from their flat values
    # by at most this much, using exp(z) <= 1/(1-z) for 0 <= z < 1.
    error = Q(102**2, 10**6 - 102)
    distance = Q(1, 100)
    # Leave 1/100 for each local launch. The first issue can start earlier.
    slack = Q(1, 20) - Q(1, 100)
    assert slack - 2 * error > distance
    for k, n in enumerate(last, 1):
        assert k - Q(dates[n], unit) >= slack + Q(1, 100)
    for k, n in enumerate(first, 1):
        assert Q(dates[n], unit) - k >= slack + Q(1, 100)


@lru_cache(None)
def fit(first, last):
    low, high = limits(first, last)
    assert low == Q(1, 2) and Q(1, 3) <= high <= Q(41, 122)
    assert any(a - b == 2 for a, b in zip(first[1:], last))
    n = last[-1]
    for unit, margin, slow, fast in ((6, 0, 2, 3), (60, 3, 18, 33)):
        best = readings(first, n, unit, margin, 3)
        # Compare to the full two-sided envelope, evaluated independently.
        full = [
            max(
                k * unit + margin + (i - a) * (slow if i >= a else fast)
                for k, a in enumerate(first, 1)
            )
            for i in range(1, n + 1)
        ]
        assert best[1:] == full
        assert min(z - y for y, z in zip(full, full[1:])) >= slow
        assert max(z - y for y, z in zip(full, full[1:])) <= fast
        now = readings(first, n, unit, margin, 0)
        assert all(slow <= z - y <= unit for y, z in zip(now[1:], now[2:]))
        for values in (best, now):
            assert all(values[a] >= k * unit + margin for k, a in enumerate(first, 1))
            assert all(values[b] <= k * unit - margin for k, b in enumerate(last, 1))
            if margin:
                control(values, first, last, unit)
    return high, readings(first, n, 60, 3, 2) != best


def contact(book, partner):
    sent, received = [], []
    n = 0
    for event in book:
        n += event > 0
        if event == partner:
            received.append(n)
        elif event == -partner:
            sent.append(n)
    assert sent[0] > 0
    return sent, received


def local(first, from21, count, e, delay):
    # All marks are visible on 8. No need to know future events in the
    # immediate version. After two receipts a shorter maximum step is possible.
    slow, fast = 10 - 2 * e, 40 + 4 * e
    marks_at = {1: e}
    marks_at.update({n: 60 * k + e for k, n in enumerate(first, 1)})
    for k, n in enumerate(from21, 1):
        assert n not in marks_at
        marks_at[n] = 40 * (3 * k - 1) - 40 + 3 * e
    dates = {}
    floor = e - slow
    for n in range(1, count + 1):
        floor = max(floor + slow, marks_at.get(n, floor))
        value = floor
        for m in range(n + 1, min(count, n + delay) + 1):
            if m in marks_at:
                value = max(value, marks_at[m] - fast * (m - n))
        dates[n] = value
    return dates


def check_endpoint(first, last, there, back, denominator, step, anchor):
    # e=0. Earliest nondecreasing assignment for 8 at a rate endpoint.
    # Express dates in integer units 1/denominator.
    tick = 40 * denominator + step
    shift = -40 * denominator - anchor * step
    dates = [-1000 * denominator] * (last[-1] + 1)
    for k, n in enumerate(first, 1):
        dates[n] = 60 * k * denominator
    for n, j in back:
        dates[n] = max(dates[n], j * tick + shift)
    for i in range(1, len(dates)):
        dates[i] = max(dates[i], dates[i - 1])
    assert all(dates[n] <= 60 * k * denominator for k, n in enumerate(last, 1))
    assert all(dates[n] <= j * tick + shift for n, j in there)


@lru_cache(None)
def three(eight, other):
    first, last = marks(eight)
    sent, received = contact(eight, 21)
    pay, get = contact(other, 8)
    there = list(zip(sent, get, strict=True))
    back = list(zip(received, pay, strict=True))
    assert all(m <= 3 * k - 1 for k, m in enumerate(pay, 1))
    assert last[-1] <= 306 and max(pay + get) <= 154
    core = set()
    for n, k, j in [(66, 22, 34), (297, 100, 151)]:
        if len(first) >= k and first[k - 1] == n and (n, j) in there:
            core.add(j)
    if (104, 53) in back and last[33:35] == (103, 106):
        core.add(53)
    for n, k, j in [(64, 21, 32), (299, 101, 152)]:
        if last[k - 1] == n and (n, j) in back:
            core.add(j)
    check_endpoint(first, last, there, back, 118, 20, 34)
    check_endpoint(first, last, there, back, 119, -20, 151)
    for e in (0, 1, 3, 5):
        for delay in (0, 1, 2):
            dates = local(first, received, last[-1], e, delay)
            # By monotonicity the first 19 entry after each return
            # suffices for all the following issues before the next.
            assert all(dates[n] >= 60 * k + e for k, n in enumerate(first, 1))
            assert all(dates[n] <= 60 * k - e for k, n in enumerate(last, 1))
            shift = -40 + 2 * e
            assert all(dates[n] + e <= 40 * m + shift for n, m in there)
            assert all(40 * m + shift + e <= dates[n] for n, m in back)
            steps = [dates[n + 1] - dates[n] for n in range(1, len(dates))]
            assert min(steps) == 10 - 2 * e
            if delay == 2:
                assert max(steps) == 40 + 4 * e
            if delay == 1 and e == 1:
                one = max(steps)
            if delay == 0 and e == 1:
                immediate = max(steps)
    return frozenset(core), immediate, one


def prefix_table(pairs, e):
    # One node per distinguishable prefix of 8, ending at the receipt.
    # Universal choice on the catalogue only. Siblings may differ.
    nodes = [{}]
    limits = [[-(10**8), 10**8]]
    for eight, other in pairs:
        first, last = marks(eight)
        sent, received = contact(eight, 21)
        pay, get = contact(other, 8)
        route = [0]
        path = []
        for code in eight:
            path.append(code)
            if code < 0:
                continue
            children = nodes[route[-1]]
            token = tuple(path)
            if token not in children:
                children[token] = len(nodes)
                nodes.append({})
                limits.append([-(10**8), 10**8])
            route.append(children[token])
            path = []
        for k, n in enumerate(first, 1):
            bound = limits[route[n]]
            bound[0] = max(bound[0], 60 * k + e)
        for k, n in enumerate(last, 1):
            bound = limits[route[n]]
            bound[1] = min(bound[1], 60 * k - e)
        for n, j in zip(received, pay, strict=True):
            bound = limits[route[n]]
            bound[0] = max(bound[0], 40 * j - 40 + 3 * e)
        for n, j in zip(sent, get, strict=True):
            bound = limits[route[n]]
            bound[1] = min(bound[1], 40 * j - 40 + e)
    slow, fast = 10 - 2 * e, 40 + 4 * e
    for i in range(len(nodes) - 1, 0, -1):
        bound = limits[i]
        for child in nodes[i].values():
            a, b = limits[child]
            bound[0] = max(bound[0], a - fast)
            bound[1] = min(bound[1], b - slow)
        assert bound[0] <= bound[1]
    # Select a date without observing which of the children occurs.
    times = [None] * len(nodes)
    for child in nodes[0].values():
        times[child] = limits[child][0]
    for i in range(1, len(nodes)):
        for child in nodes[i].values():
            a, b = limits[child]
            times[child] = max(a, times[i] + slow)
            assert times[child] <= min(b, times[i] + fast)
    return len(nodes) - 1


def weak_control():
    # Units of a complete period of 19. Slope 10^-7, dates below 103.
    # For 0<=z<1, exp(z)<=1/(1-z). Bound displacement of each null
    # coordinate from the corresponding date in the flat account.
    error = Q(103**2, 10**7 - 103)
    launch = Q(1, 240)
    distance = Q(1, 200)
    assert Q(1, 60) - launch - 2 * error > distance
    assert 154 * 40 < 103 * 60


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    menu = run_path(str(HERE.parents[3] / "openRSI/clock/returns/menu.py"))
    base = menu["BASE"]
    t, c, u = [base[k] for k in "TCU"]
    totals, scores = Counter(), Counter()
    pairs = set()
    together = 0
    earliest = {}
    spread = Counter()
    charts = set()
    panels = (
        t["records"](),
        c["records"](),
        u["records"](t),
        menu["PANEL"]["records"](),
    )
    for panel, rows in enumerate(panels):
        for index, row in enumerate(rows):
            books = base["decode"](row)
            first, last = marks(books[8])
            # Audit each bracket at 19. The procedure above has no access
            # to these issues, registration counts or partner dates.
            charges, returns = [], []
            for code in books[19]:
                if code < 0:
                    charges.append(-code)
                else:
                    assert code == 8
                    returns.append(charges.count(8))
            assert charges == [42, 42, 8] * 200
            arrivals, payments = base["groups"](books[8], row[6], 8)
            assert len(arrivals) == 200 and all(19 in part for part in arrivals)
            assert returns == base["occurrences"](payments, 19)
            assert len(returns) == len(last) and returns[-1] == 200
            # The first mark after each return identifies the next triple.
            from19 = [
                i for i, v in enumerate((v for v in books[8] if v > 0), 1) if v == 19
            ]
            assert first == tuple(from19[k] for k in returns[:-1])
            high, delay = fit(first, last)
            core, immediate, one = three(tuple(books[8]), tuple(books[21]))
            pairs.add((tuple(books[8]), tuple(books[21])))
            together += {32, 34, 151, 152} <= core
            for j in core:
                earliest.setdefault(j, (panel, index))
            spread[immediate, one] += 1
            totals[panel] += 1
            scores[high] += 1
            charts.add((first, last, delay))
    assert totals == {0: 384, 1: 64, 2: 256, 3: 288}
    assert len(charts) == 52 and any(lag for _, _, lag in charts)
    assert scores[Q(1, 3)] == 896 and max(scores) == Q(41, 122)
    print(sum(totals.values()), "settings,", len(charts), "clock patterns")
    print("Longest tick >= 1/2. Upper bounds on shortest tick:", scores)
    print("First witnesses", earliest, "steps", spread)
    assert set(earliest) == {32, 34, 53, 151, 152}
    assert max(i for i, j in spread) == 86 and max(j for i, j in spread) == 50
    assert together == 96 and len(pairs) == 60
    assert all(p == 0 for p, _ in earliest.values())
    for e in (0, 5):
        print("Margin", e, "nonempty local prefixes", prefix_table(pairs, e))
    weak_control()
    print(
        "Three observers, margins 0, 1, 3, 5. Largest smoothed step at margin 1 is 44."
    )


if __name__ == "__main__":
    check()
