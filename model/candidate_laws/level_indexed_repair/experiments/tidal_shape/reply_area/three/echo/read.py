"""Exact local dates of nested returns. Only the integrity check uses service order."""

from collections import Counter, defaultdict
from gzip import decompress
from math import sqrt
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
X, A, W, Y, P, S = 0, 1, 2, 3, 12, 13


def load(path):
    return json.loads(decompress(path.read_bytes()))


def match(tapes, d, slots):
    sends, receipts = defaultdict(list), defaultdict(list)
    for u, w in enumerate(tapes):
        payer = {v: i for i, v in slots[u].items()}
        for k, v in enumerate(w):
            if v < 3:
                j = d[u][v]
                if j < len(d):
                    sends[u, j].append(k)
            else:
                receipts[payer[v], u].append(k)
    assert sends.keys() == receipts.keys()
    return {
        (i, a): (j, b)
        for (i, j), indices in sends.items()
        for a, b in zip(indices, receipts[i, j], strict=True)
    }


def clock(w, pilot):
    """Each issue uses the most recently closed run of receipts."""
    runs, dates, ends = [], [], []
    last = -1
    for k, v in enumerate(w):
        if v >= 3:
            if k == 0 or w[k - 1] < 3:
                runs.append(0)
                ends.append(k)
                last += 1
            runs[last] += int(v == pilot)
            ends[last] = k
        dates.append(last)
    return runs, dates, ends


def read(words, d, slots):
    # The reader sees local letters, directions and receipt priorities.
    match_to = match(words, d, slots)
    p = words[P]
    pilot = slots[P][S]
    runs, dates, ends = clock(p, pilot)
    status, shapes, observations = Counter(), Counter(), Counter()
    for launch, v in enumerate(p):
        if v >= 3 or d[P][v] != A:
            continue
        pay = (P, launch)
        path = []
        while pay in match_to:
            i, k = match_to[pay]
            if i == P:
                break
            t = words[i]
            if (
                (k and t[k - 1] >= 3)
                or k + 1 >= len(t)
                or t[k + 1] >= 3
                or (k + 2 < len(t) and t[k + 2] < 3)
            ):
                status["mixed"] += 1
                break
            path.append((i, k))
            pay = (i, k + 1)
        else:
            status["exit"] += 1
            continue
        if i != P:
            continue
        assert len(path) % 2 and path[0][0] == path[-1][0] == A
        first, final = dates[launch], dates[k]
        if first < 0 or any(n != 1 for n in runs[first : final + 1]):
            status["missing"] += 1
            continue
        assert final > first
        lag = p[launch + 1 : ends[final] + 1].count(pilot)
        raw = p[launch + 1 : k + 1].count(pilot)
        credits = sum(v >= 3 for v in p[launch + 1 : ends[final] + 1])
        a = sum(v >= 3 for v in words[A][path[0][1] + 2 : path[-1][1] + 1])
        shape = tuple(u for u, _ in path)
        shapes[shape] += 1
        observations[shape, lag, raw, credits, a] += 1
        status["timed"] += 1
    assert status.total() == sum(v < 3 and d[P][v] == A for v in p)
    return status, shapes, observations


ROUTE = P, A, X, Y
PRICES = (
    (2595, 1026, 483, 216),
    (1026, 2736, 1288, 576),
    (483, 1288, 3381, 1512),
    (216, 576, 1512, 3312),
)


def work(row, chart, hands, lane, live):
    assert live["priority"] == row["priority"] and live["sites"] == row["sites"]
    assert len(live["purchases"]) == 8
    counts = {}
    for i in ROUTE:
        for m in (5894, 5893):
            w = [bytes.fromhex(v) for v in live["purchases"][f"{i}-{m}"]]
            budget = [m * int(j == i) for j in range(14)]
            end, *_ = R["settle"](row, chart, budget, hands, lane, w, 1)
            assert (end == hands) == (m == 5894)
            if m == 5894:
                assert all(v.count(0) == v.count(1) == v.count(2) for v in w)
                counts[i] = tuple(w[j].count(0) for j in ROUTE)
    turns = tuple(counts[i] for i in ROUTE)
    assert turns == PRICES
    widths = []
    for i in range(3):
        assert turns[i][i + 1] == turns[i + 1][i]
        widths.append(turns[i][i] + turns[i + 1][i + 1] - 2 * turns[i][i + 1])
    assert widths == [3279, 3541, 3669]
    a, b, c = [sqrt(v / 5894) for v in widths]
    assert 2.10489 < (b - a) / (c - b) < 2.10490


def trial(row, live=None):
    chart = R["contacts"](row, 1)
    tapes = [bytes.fromhex(w) for w in row["words"]]
    assert row["stock"] == [1] * 13 + [24001]
    hands, lane, *_ = R["settle"](
        row, chart, [0] * 13 + [24000], row["first"], 0, tapes, 1
    )
    status, shapes, observations = read(tapes, *chart)
    counts = Counter()
    for (shape, lag, raw, credits, a), n in observations.items():
        assert 2 * lag == len(shape) + 1
        assert raw == lag - int(not row["priority"])
        assert credits == lag + 1
        if live is not None:
            assert a == int(lag > 1)
        counts[lag] += n
    if live is not None:
        assert shapes == {(A,): 847, (A, X, A): 362, (A, X, Y, X, A): 105}
        assert status == dict(timed=1314, exit=1960, mixed=248)
        work(row, chart, hands, lane, live)
    elif row["level"] == 2:
        assert shapes == {(A,): 827, (A, X, A): 374, (A, X, W, X, A): 94}
        assert status == dict(timed=1295, exit=1966, mixed=262)
    else:
        assert counts == {1: 1215, 5: 60, 6: 32}
        assert status == dict(timed=1307, exit=2036, mixed=180)
    print(
        row["level"],
        "payer",
        row["sites"][S],
        "reversed",
        row["priority"],
        dict(counts),
        dict(status),
    )
    return status["timed"]


def check():
    archive = [r for r in load(HERE.parent / "busy.json.gz") if r["depth"] == 2]
    assert sorted((r["level"], r["priority"]) for r in archive) == [
        (n, b) for n in (2, 202) for b in (False, True)
    ]
    assert sum(trial(r) for r in archive) == 5204
    cases = load(HERE / "returns.json.gz")
    live = load(HERE / "live.json.gz")
    assert len(cases) == 6 and len(live) == 4
    references = [
        r
        for r in load(HERE.parent / "books.json.gz")
        if r["kind"] == "work" and r["level"] == 202
    ]
    grids, paid = R["work"](references[0])
    assert [grids[X][i][i] * 12110 for i in range(3)] == [7042, 7398, 7482]
    total = 0
    for priority in (False, True):
        (w,) = [r for r in cases if r["kind"] == "work" and r["priority"] == priority]
        assert R["work"](w) == (grids, paid)
        for sponsor in (19, 21):
            ids = [0, 3, 5, 7, 12, 14, 16, 33, 18, 9, 20, 2, 8, sponsor]
            (r,) = [v for v in cases if v["priority"] == priority and v["sites"] == ids]
            assert w["sites"] == ids[:12] and w["first"] == r["first"][:12]
            (child,) = [
                v for v in live if v["priority"] == priority and v["sites"] == ids
            ]
            total += trial(r, child)
    assert total == 5256
    print(
        total,
        "new echoes. Squared work lengths along P-A-X-Y: 3279, 3541, 3669 over 5894.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
