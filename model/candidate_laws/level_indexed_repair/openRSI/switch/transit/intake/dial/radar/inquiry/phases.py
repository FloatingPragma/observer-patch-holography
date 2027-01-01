"""A strict order extension for each sign of the 4222 travel comparison."""

from bisect import bisect_left
from collections import Counter, defaultdict, deque
from pathlib import Path
from runpy import run_path

D = run_path(
    str(
        Path(__file__).resolve().parents[7]
        / "experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/dispatch.py"
    )
)
E = D["E"]
P = D["P"]
DEN = 8004
T = 1000 * DEN
U = 1001 * DEN


def fixed_issues(books):
    labels = {}
    for i, period, offset in [(0, T, 0), (7, U, -T // 2)]:
        turn = 0
        for pos, v in enumerate(books[i]):
            if v == 2:
                turn += 1
                labels[P["IDS"][i], pos] = offset + period * turn
    return labels


def receipts(h, z, front):
    f, w = front
    for pos, k, _ in h:
        t = (pos - k + 1) // 3
        if 280 < t <= 284:
            j = bisect_left(f, k)
            n = bisect_left(w, j + 1)
            # Each receipt follows a complete block of three issues.
            back = (h[n][0] - n) // 3
            away = (z[j][0] - j) // 3
            yield back - t, t, back, away, h[n][0], z[j][0]


def schedule(books, pair, m):
    dates = fixed_issues(books)
    legs = []
    assert [r[0] for r in pair] == [5, 7]
    for (duration, t, back, away, n, j), fraction in zip(
        pair, (DEN - m, m), strict=True
    ):
        assert back == t + duration
        dates[19, n] = back * T + 1000 * fraction
        dates[40, j] = away * U - T // 2 + 1001 * fraction
        start = (t + 1) * T
        reply = (away + 1) * U - T // 2
        legs.append(dates[40, j] - start + dates[19, n] - reply)
    assert legs[1] - legs[0] == 4002 * (m - 2)
    return dates


def ordered(pr, books, dates):
    """Carry the largest assigned ancestral date to every signed entry."""
    slots = P["slots"](pr)
    messages = defaultdict(deque)
    last = Counter()
    pos = Counter()
    ids = P["IDS"]
    while True:
        old = sum(pos.values())
        for i, (u, b) in enumerate(zip(ids, books, strict=True)):
            while pos[u] < len(b):
                x = b[pos[u]]
                if x >= 3:
                    fifo = messages[slots[u][x - 3], u]
                    if not fifo:
                        break
                    last[u] = max(last[u], fifo.popleft())
                if (u, pos[u]) in dates:
                    v = dates[u, pos[u]]
                    assert last[u] < v
                    last[u] = v
                if x < 3:
                    v = P["NEAR"][i][x]
                    if v != 42:
                        messages[u, v].append(last[u])
                pos[u] += 1
        if old == sum(pos.values()):
            break
    assert all(pos[u] == len(b) for u, b in zip(ids, books, strict=True))
    assert not any(messages.values())


def check():
    seen = Counter()
    for pr, _, _, raw, front, _ in E["load"]():
        books = tuple(map(bytes.fromhex, raw))
        key = E["word"](books[0])
        if key not in ("4222", "2422"):
            continue
        h, z = (
            D["marks"](books[0], front[1], True),
            D["marks"](books[7], front[0], False),
        )
        routes = D["backwards"](pr, books, h, z)
        if key == "4222":
            assert routes == ((5, (1,), (1,), 0, 0), (7, (1,), (1,), 0, 0))
            pair = sorted(receipts(h, z, front))
            for m in (1, 2, 3):
                ordered(pr, books, schedule(books, pair, m))
        else:
            assert routes == ((8, (1,), (1,), 0, 0), (8, (1, 2), (1, 2), 0, 0))
            ordered(pr, books, fixed_issues(books))
        seen[key] += 1
    assert seen == {"4222": 40, "2422": 38}
    print(
        "4222 admits all three signs at fixed issue dates. Strict issue orders checked",
        seen,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
