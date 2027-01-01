"""Sharp flight bounds on two regular receipt trains, checked on signed records."""

from collections import defaultdict, deque
from pathlib import Path
from runpy import run_path
import sys

RELAY = Path(__file__).resolve().parents[2] / "relay"
TRIALS = run_path(str(RELAY / "trials.py"))["trials"]
LONG = run_path(str(RELAY / "challenge.py"))["trials"]
# Witness, expected number of B pulses before each labelled dispatch (one-based).
CASES = {
    "A/14-29-31-50": {1: 2, 6: 8, 12: 15, 14: 16},
    "A/14-31-46-50-71": {11: 14},
    "A/0-12-27-44-46": {1: 2},
    "C/46-50": {12: 15},
    "B/27-44-71": {12: 15, 13: 15},
    "B/0-27-44-71": {12: 14, 13: 16},
}


def schedule(w):
    """Latest A receipt, B receipt and dispatch in each signed event's past."""
    position = {u: (0, -1, -1, -1) for u in w}
    signals = defaultdict(deque)
    queue = deque(w)
    events = []
    while queue:
        u = queue.popleft()
        i, a, b, s = position[u]
        while i < len(w[u]):
            inc, v = w[u][i]
            if inc:
                if not signals[v, u]:
                    break
                x, y, t = signals[v, u].popleft()
                a = max(a, x)
                b = max(b, y)
                s = max(s, t)
                if (u, v) == (131, 170):
                    a += 1
                    assert a == s
                    events.append((0, a, b, s))
                if (u, v) == (170, 135):
                    b += 1
                    events.append((1, a, b, s))
            else:
                if (u, v) == (170, 131):
                    s += 1
                    events.append((2, a, b, s))
                if v in w:
                    if not signals[u, v]:
                        queue.append(v)
                    signals[u, v].append((a, b, s))
            i += 1
        position[u] = (i, a, b, s)
    assert all(position[u][0] == len(w[u]) for u in w) and not any(signals.values())
    return tuple(sorted(events))


def extract(key, w, r):
    assert r["start"]["131"][0] == 23 and r["start"]["170"][0] == 16
    e = schedule(w)
    k = [b for t, _, b, _ in e if t == 2]
    nb = sum(t == 1 for t, *_ in e)
    assert k == sorted(k) and k[0] == 1 and k[-1] < nb
    assert [(a, b) for t, a, b, _ in e if t == 0] == list(enumerate(k))
    assert all(a < s for t, a, _, s in e if t == 2)
    assert all(s + 1 == sum(z < b for z in k) for t, _, b, s in e if t == 1)
    for i, j in CASES.get(key, {}).items():
        assert k[i - 1] + 1 == j and nb > j
    if key in ("C/46-50", "A/0-12-27-44-46", "A/14-29-31-50"):
        assert (4, 6) in {(a, b) for t, a, b, _ in e if t == 1}
    if key in ("A/0-12-27-44-46", "A/14-29-31-50"):
        assert any(t == 1 and a == 10 and b == 13 for t, a, b, _ in e)
    return e


def limits(e, p, q):
    """Lower and upper bounds on A1 when B1=0 and the periods are p,q."""
    lower = max(b * q - a * p for t, a, b, _ in e if t == 0)
    upper = min(b * q - a * p for t, a, b, _ in e if t == 1 and a >= 0)
    return lower, upper


def endpoint(e, p, q, alpha, cap):
    """Check all marked orders and the two flight bounds using integer dates."""
    k = [b for t, _, b, _ in e if t == 2]
    a_dates = [alpha + i * p for i in range(len(k))]
    b_dates = [j * q for j in range(sum(t == 1 for t, *_ in e))]
    minimum = min(x - b * q for x, b in zip(a_dates, k, strict=True))
    assert minimum >= 0

    def check(shift):
        issues = [
            min(x - shift, b_dates[b + 1]) if b + 1 < len(b_dates) else x - shift
            for x, b in zip(a_dates, k, strict=True)
        ]
        assert issues == sorted(issues)
        for t, a, b, s in e:
            date = (a_dates, b_dates, issues)[t][(a, b, s)[t]]
            for j, index, train in ((0, a, a_dates), (1, b, b_dates), (2, s, issues)):
                if j != t and index >= 0:
                    assert train[index] <= date
        flights = [x - y for x, y in zip(a_dates, issues, strict=True)]
        assert min(flights) >= 0
        return flights

    h = max(2 * p - 2 * q, 8 * p - 9 * q)
    flights = check(minimum)
    assert max(flights) - min(flights) <= h
    assert max(flights) <= cap


def verify(layouts):
    # Feasibility at one interior period and weak feasibility at the
    # endpoints yield strict dates for every intermediate period.
    for p, q, width in [(8, 7, 1), (7, 6, 0), (7, 6, 1), (6, 5, 0)]:
        bounds = [limits(e, p, q) for e in layouts]
        lo = max(x for x, _ in bounds)
        h = max(2 * p - 2 * q, 8 * p - 9 * q)
        cap = max(h, 3 * p - 3 * q - width)
        assert width >= max(0, 7 * q - 6 * p)
        for e, (x, y) in zip(layouts, bounds, strict=True):
            alpha = max(x, lo - width)
            assert x <= alpha <= y and lo - width <= alpha <= lo
            if p == 7:
                assert x < y
            endpoint(e, p, q, alpha, cap)


def swap_control(pair):
    """Same complete signed word at 131, two local exchanges at 170."""
    (u, v), (x, y) = pair
    assert len(u) == 104 and u == x
    assert len(v) == len(y) == 88
    assert [i for i in range(88) if v[i] != y[i]] == [71, 72, 77, 78]
    assert v[71:73] == y[71:73][::-1] and v[77:79] == y[77:79][::-1]

    def marks(w, event, start):
        credit = start
        vals = []
        for inc, peer in w:
            credit += inc
            if (inc, peer) == event:
                vals.append(credit)
        return vals

    assert marks(u, (1, 170), 23)[11:13] == [67, 70]
    for z in [v, y]:
        assert marks(z, (1, 135), 16)[14:16] == [53, 56]
    assert v[71:79] == (
        (1, 135),
        (0, 131),
        (0, 215),
        (1, 215),
        (0, 135),
        (1, 131),
        (0, 131),
        (1, 135),
    )
    assert v[:71].count((1, 135)) == 14 and v[:71].count((0, 131)) == 11


def main(full):
    pair = []
    decisive = []
    layouts = set()
    for size, turn, n in [
        (2, False, 198),
        (3, False, 660),
        (4, False, 1485),
        (5, False, 321),
        (5, True, 321),
        (6, False, 24),
        (7, False, 24),
    ]:
        if not full and (turn or size > 5):
            continue
        sample = {key for key in CASES if key.count("-") == size - 1}
        rows = TRIALS(size, turn) if size <= 5 else LONG(size)
        seen = set()
        for key, w, r, _ in rows:
            if full or key in sample:
                assert key not in seen
                seen.add(key)
                projection = extract(key, w, r)
                layouts.add(projection)
                if not turn and key in ("A/14-29-31-50", "A/14-31-46-50-71"):
                    decisive.append(projection)
                if key in ("B/27-44-71", "B/0-27-44-71"):
                    pair.append((tuple(map(tuple, w[131])), tuple(map(tuple, w[170]))))
                if not full and seen == sample:
                    break
        assert sample <= seen and len(seen) == (n if full else len(sample))
        print(
            size,
            turn,
            len(seen),
            "books,",
            len(layouts),
            "cumulative layouts",
            flush=True,
        )
    swap_control(pair)
    assert len(decisive) == 2
    verify(decisive)
    if full:
        assert len(layouts) == 64
    verify(sorted(layouts))
    print("All clock, dispatch and flight inequalities verified.")


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--all"])
    main(bool(sys.argv[1:]))
