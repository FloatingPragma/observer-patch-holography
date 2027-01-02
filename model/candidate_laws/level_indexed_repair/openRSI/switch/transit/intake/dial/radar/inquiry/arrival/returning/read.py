"""Verify directed links through 23 on the 1486 panel with independent turn tables."""

from collections import Counter
from itertools import combinations, pairwise, product
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "turn_limits.py"))["P"]
UNIT = 10**6
LOW = 1123021
HIGH = 1123022


def references(panel):
    """Match all payments at 38 from or to 23 to the same tickets at 23."""
    n = P["N"]
    forward = P["table"](panel)
    rows = {}
    signs = {}
    keys = Counter()
    assert n["U"][3:5] == (38, 23) and n["U"][7] == 40
    for (pr, s, _, _, trial), (books, _) in panel.items():
        if trial not in (131, 132):
            continue
        seq = n["G"]["ROUTES"](pr, books)
        slot = 3 + n["S"]["P"]["slots"](pr)[23].index(40)
        local = books[4]
        assert books[7].count(2) == local.count(slot) == 160
        tickets = sorted(
            [(i, j + 1, 0) for j, v, i in seq[3] if v == 4]
            + [(j, i + 1, 1) for j, v, i in seq[4] if v == 3]
        )
        assert len(tickets) == 121 and sum(b for i, j, b in tickets) == 41
        assert all(x[1] < y[1] for x, y in pairwise(tickets))
        marks = {}
        for i, j, b in tickets:
            assert signs.setdefault(j, b) == b
            marks[j] = local[:i].count(slot)
            if not b:
                assert marks[j] == forward[s][j]
        assert all(1 <= k <= 160 for k in marks.values())
        q = (int(pr), s)
        assert rows.setdefault(q, marks) == marks
        keys[q] += 1
    assert len(signs) == 121 and len(keys) == 34 and set(keys.values()) == {8}
    assert len({tuple(series.values()) for series in rows.values()}) == 34
    return rows, signs


def crossings(rows, b, panel):
    ids = sorted(i for i in b if b[i])
    keys = (1, 0), (0, 2)
    triple = 2, 140, 152
    assert [tuple(rows[key][j] for j in triple) for key in keys] == [
        (2, 92, 100),
        (1, 93, 99),
    ]
    hits = []
    for q, r in combinations(rows, 2):
        transitions = []
        for j in ids:
            s = rows[q][j] - rows[r][j]
            if s and (not transitions or transitions[-1][1] * s < 0):
                transitions.append((j, s))
        if q[0] == r[0]:
            assert len(transitions) <= 1
        if len(transitions) >= 3:
            assert len(transitions) == 3
            hits.append((q, r, transitions))
    assert len(hits) == 120 and min(ss[-1][0] for q, r, ss in hits) == 152
    # A priority crossing need not preserve the history of 40.
    samples = {}
    for (p, s, a, _, n), (books, _) in panel.items():
        if n in (131, 132):
            assert samples.setdefault((int(p), s, a), books[7]) == books[7]
    prior = []
    for (q, r, ss), route_x, route_y in product(hits, (0, 1), (0, 1)):
        x, y = samples[q + (route_x,)], samples[r + (route_y,)]
        first = next(i for i, (u, v) in enumerate(zip(x, y)) if u != v)
        count = x[:first].count(2)
        last = max(rows[q][ss[-1][0]], rows[r][ss[-1][0]])
        prior.append(last - count)
    assert min(prior) == 60
    x, y = (samples[key + (1,)] for key in keys)
    assert x[:140] == y[:140] and x[140] != y[140]
    for tick, cut in ((2, 7), (93, 326), (100, 351)):
        assert all(w[cut - 1] == 2 and w[:cut].count(2) == tick for w in (x, y))
        for memory in range(4):
            assert Counter(
                x[max(0, i - memory) : i + 1] for i in range(cut)
            ) == Counter(y[max(0, i - memory) : i + 1] for i in range(cut))
    print(
        "No same-priority double reversal. 120 crossing pairs. Earliest triple complete by 152."
    )


def lower(rows, b):
    combo = json.loads((HERE / "lower.json").read_text())
    assert len(combo) == 34
    total = Counter()
    for p, s, kind, i, j, w in combo:
        q = p, s
        k = rows[q]
        delta = k[j] - k[i]
        assert type(w) is int and i < j and delta >= 0 and w > 0 and kind in ("L", "U")
        # Lower strictness even at delta zero comes from local order at 23.
        a = 1 if kind == "L" else -1
        if a < 0:
            assert k[j] < 160
        total[i] += a * w * UNIT
        total[j] -= a * w * UNIT
        total["d", q] += a * w * UNIT * (b[i] - b[j])
        total["l", q] += w * (max(0, delta - 1) * UNIT if a > 0 else -LOW * (delta + 1))
    assert total[233] > 0 and total == Counter({233: total[233], 129: -total[233]})
    print(len(combo), "strict inequalities imply T233 < T129")


def upper(rows, b):
    table, settings = json.loads((HERE / "caps.json").read_text())
    assert all(type(t) is int for t in table.values())
    times = {int(j): UNIT * t for j, t in table.items()}
    assert times.keys() == b.keys()
    ids = sorted(times)
    assert all(times[i] < times[j] for i, j in pairwise(ids))
    assert len(settings) == 34 and {(p, s) for p, s, _, _ in settings} == rows.keys()
    for p, s, delay, step in settings:
        assert type(delay) is int and type(step) is int
        assert delay > 0 and step > 0
        marks = rows[p, s]
        low = UNIT * step
        high = HIGH * step
        # Add the round trip only to issues at 38, after translating 23's dates.
        vals = [(marks[j], times[j] + b[j] * delay * UNIT) for j in ids]
        assert all(v < w for (_, v), (_, w) in pairwise(vals))

        def g(z):
            return z * (low if z >= 0 else high)

        x = [max(v + 1 + g(i - k - 1) for k, v in vals if k < 160) for i in range(161)]
        assert all(low <= y - x for x, y in pairwise(x))
        assert all(y - x <= high for x, y in pairwise(x))
        assert all(x[k] < v and (k == 160 or v < x[k + 1]) for k, v in vals)
    print("34 schedules, 4114 two-way readings fit with a cap of", HIGH / UNIT)


def check():
    panel = P["records"]()
    rows, b = references(panel)
    crossings(rows, b, panel)
    lower(rows, b)
    upper(rows, b)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
