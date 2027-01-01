"""Forecast later records from four early readings at 19. Only signed books and prices as evidence."""

from collections import Counter, defaultdict, deque
from bisect import bisect_left
from itertools import combinations_with_replacement, product
from runpy import run_path
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "check.py"))
P = C["P"]
SHA = "eebc722dcbae72e9cfbbfa4e4a808cd2e70f79855a12ed2f2179cb474f997908"
FORECAST = {
    "4224": (2, 4, (7, 8)),
    "2244": (1, 2, (8, 10)),
    "2442": (0, 4, (6, 8)),
    "4422": (1, 2, (8, 11)),
    "2224": (2, 2, (10, 12)),
    "2242": (1, 4, (6, 6)),
    "2422": (0, 2, (8, 8)),
    "4222": (1, 4, (5, 7)),
}
COST = {2: (5, 5), 4: (2, 8)}


def word(book):
    # Stop at the first issue after the last training turn if necessary.
    t = 0
    b = []
    for x in book:
        if x < 3:
            if t == 3 * 236:
                break
            if t % 3 == 0:
                b.append(0)
            t += 1
        elif t:
            assert not t % 3 and not b[-1]
            b[-1] = 1
    assert len(b) == 236
    assert all(b[t : t + 20] == b[t : t + 4] * 5 for t in range(24, 217, 64))
    return "".join(str(C["period"](b[t : t + 4])) for t in range(24, 217, 64))


def propagate(pr, books):
    slots = P["slots"](pr)
    loc = [0] * 8
    history = [[] for _ in range(8)]
    memory = [[0, 0] for _ in range(8)]
    sent = defaultdict(deque)
    while True:
        old = sum(loc)
        for i, u in enumerate(P["IDS"]):
            while loc[i] < len(books[i]):
                x = books[i][loc[i]]
                if x < 3:
                    v = P["NEAR"][i][x]
                    if v != 42:
                        sent[u, v].append(tuple(memory[i]))
                else:
                    q = sent[slots[u][x - 3], u]
                    if not q:
                        break
                    memory[i] = list(map(max, memory[i], q.popleft()))
                    if i in (0, 7):
                        memory[i][int(i == 7)] += 1
                    history[i].append((loc[i], *memory[i]))
                loc[i] += 1
        if old == sum(loc):
            break
    assert not any(sent.values()) and loc == list(map(len, books))
    return history[0], history[7]


def trip(h, z, start=280):
    w = [x[2] for x in h]
    f = [x[1] for x in z]
    m = []
    for pos, k, i in h:
        t = (pos - k + 1) // 3
        if not start < t <= start + 4:
            continue
        j = bisect_left(f, k) + 1
        n = bisect_left(w, j) + 1
        m.append(
            (
                t - start,
                j - i,
                n - k,
                f[j - 1] - k,
                w[n - 1] - j,
                (h[n - 1][0] - n + 1) // 3 - t,
            )
        )
    return m


def covered(h, z, start=280):
    w = [x[2] for x in h]
    f = [x[1] for x in z]

    def turn(row):
        return (row[0] - row[1] + 1) // 3

    def t40(row):
        return (row[0] - row[2] + 1) // 3

    out = []
    for row in h:
        _, k, _ = row
        if not start < turn(row) <= start + 4:
            continue
        j = bisect_left(f, k) + 1
        n = bisect_left(w, j) + 1
        u = f[j - 1]
        v = w[n - 1]
        assert bisect_left(f, u) + 1 == j and bisect_left(w, v) + 1 == n
        out.append((turn(h[n - 1]) - turn(h[u - 1]), t40(z[v - 1]) - t40(z[j - 1])))
    return tuple(sorted(out))


# Retrospective check suggested by the gravity team. Keep each duration on its own clock.
COVERED = {
    "2242": ((6, 0), (6, 0)),
    "2422": ((8, 0), (8, 0)),
    "2224": ((10, 2), (10, 2)),
    "4422": ((8, 0), (11, 2)),
    "4224": ((7, 0), (7, 0)),
    "2244": ((8, 0), (10, 2)),
    "4222": ((5, 0), (7, 0)),
    "2442": ((6, 1), (6, 1)),
}


def later(pr, books, h, z):
    # 8's own issue counts, no phase labels.
    jobs = [u[2] for u in C["intakes"](books[1], pr, 8)[280:297]]
    successes = sum(x + y >= 4 for x, y in zip(jobs[:-1], jobs[1:], strict=True))
    assert successes % 4 == 0
    replies = C["payer"](books[7], 1)[280:300]
    assert replies == replies[:4] * 5
    travel = tuple(sorted(x[1:] for x in trip(h, z)))
    assert len(travel) == 2
    return successes // 4, C["period"](replies[:4]), travel


def calibrate():
    classes = {}
    for pr, plan, pair, _, raw in C["load"]():
        if pair != [21, 10]:
            continue
        x, y = C["label"]((2, 6), plan)
        if x % 2 or y not in (0, 6):
            continue
        books = tuple(bytes.fromhex(x) for x in raw)
        key = word(books[0])
        h, z = propagate(pr, books)
        response = later(pr, books, h, z)
        assert classes.setdefault(key, response) == response
    assert {
        key: (w, p, tuple(sorted(r[-1] for r in travel)))
        for key, (w, p, travel) in classes.items()
    } == FORECAST
    return classes


def purchases(pr, shopping):
    assert len(shopping) == 3
    delta = []
    prev = None
    for row in shopping:
        assert row["jobs"] == {
            "0": "010200" * 500,
            "23": bytes([3 + P["slots"](pr)[23].index(40)]).hex() * 500,
        }
        price = row["price"]
        assert 0 < price < 1500
        if prev is not None:
            delta.append(price - prev)
        prev = price
    return tuple(sorted(delta))


def load():
    data = decompress((HERE / "registered.json.gz").read_bytes())
    assert sha256(data).hexdigest() == SHA
    return json.loads(data)


def verify():
    classes = calibrate()
    seen = set()
    counts = Counter()
    samples = {}
    for pr, plan, log, raw, front, shopping in load():
        trial = (pr, tuple(plan))
        assert trial not in seen
        seen.add(trial)
        books = tuple(bytes.fromhex(x) for x in raw)
        key = word(books[0])
        prediction = classes[key]
        assert P["triggers"](books, pr, (21, 10)) == log
        assert P["simulate"](plan, (21, 10), pr)[0] == books
        h, z = propagate(pr, books)
        assert front == [[q[1] for q in z], [q[2] for q in h]]
        # Later readings at 40 include a 19 report beyond turn 236.
        first = sum((pos - k + 1) // 3 <= 236 for pos, k, i in h)
        assert (
            z[140][1] > first
            and next(r for r in z if (r[0] - r[2] + 1) // 3 >= 281)[1] > first
        )
        measured = later(pr, books, h, z)
        obs = C["read"](pr, books)
        assert [u[0] for u in obs[:5]] == [(obs[0][0] + j) % 4 for j in range(5)]
        assert measured[0] == (2, 1, 0, 1)[obs[0][0]] and obs[4] == obs[0]
        assert covered(h, z) == COVERED[key]
        price = purchases(pr, shopping)
        assert measured == prediction and price == COST[prediction[1]], (
            trial,
            key,
            measured,
            price,
        )
        assert price == tuple(sorted(z[j][0] - z[j - 1][0] - 2 for j in (141, 142)))
        counts[pr, key] += 1
        samples.setdefault(key, (plan, trip(h, z), [q["price"] for q in shopping]))
    allowed = [
        plan
        for plan in combinations_with_replacement(P["IDS"][1:7], 8)
        for x, y in [C["label"]((2, 6), plan)]
        if x % 2 == 0 and y in (0, 6)
    ]
    assert len(allowed) == 141 and seen == set(product((False, True), allowed))
    assert all(counts[0, k] == counts[1, k] > 0 for k in FORECAST)
    for key in FORECAST:
        print(key, counts[0, key], samples[key])
    print(
        "Matched",
        len(seen),
        "later comparisons including both reporting directions and three purchases.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
