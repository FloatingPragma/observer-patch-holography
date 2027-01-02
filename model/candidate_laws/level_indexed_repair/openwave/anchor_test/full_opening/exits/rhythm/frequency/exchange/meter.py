"""Run the receipt-triggered jobs and read each required delivery."""

from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent / "third/read.py"))
F, C = T["F"], T["C"]
X, D = F["X"], F["D"]
V = range(38)
STARTS = ((), (34,), (37,), (33, 37), (37, 33), (34, 37), (37, 34))
WORKERS = (11, 14, 11, 14)
NONE = (0, 0, 0, 0)
SINGLES = tuple(
    tuple(n if i == k else 0 for i in range(4)) for k in range(4) for n in (1, 2)
)


def expected(p):
    a, b = int(34 in p), int(37 in p)
    return (1 - b, 1 + b, 1 - a, a)


def gates(j):
    return (153 + 15 * j, 123 + 12 * j, 162 + 15 * j, 129 + 12 * j)


def serve(h, slots, one, j, bids):
    h = h.copy()
    stock = [0, one] + [0] * 36
    credit = [0] * 38
    issued = [0] * 38
    pages = [bytearray() for _ in V]
    limit = gates(j)
    gates_seen = [None] * 4
    reports = []
    # Only one funded worker at launch. Skip an empty service if necessary.
    lane = 1
    loaded = 0
    while issued[18] < 180 + 12 * j:
        assert stock[1] >= 3 and (not loaded or stock[0] >= 3)
        incoming = [0] * 39
        for u in range(lane, 38, 2):
            size = min(3, stock[u])
            stock[u] -= size
            issued[u] += size
            for _ in range(size):
                d = h[u]
                v = D[u][d]
                h[u] = (d + 1) % 3
                pages[u].append(248 + d)
                incoming[v] |= 1 << u
        lane ^= 1
        for v in range(lane, 38, 2):
            if not incoming[v]:
                continue
            n = incoming[v].bit_count()
            credit[v] += n
            stock[v] += n
            for k, u in enumerate(slots[v]):
                if incoming[v] & (1 << u):
                    pages[v].append(251 + k)
        if incoming[18] & (1 << 11):
            reports.append([issued[18], credit[11]])
        if not loaded and credit[0] >= 2:
            loaded = credit[0]
            stock[0] += 264
        for k, v in enumerate(WORKERS):
            if gates_seen[k] is None and credit[v] >= limit[k]:
                assert incoming[v]
                gates_seen[k] = [credit[v], issued[v]]
                stock[v] += bids[k]
    assert loaded and all(gates_seen)
    return [loaded, gates_seen, {str(v): pages[v].hex() for v in V}, reports]


def purchases(slots, data, j, *, confirm=False):
    _, cuts, pages, _ = data
    book = C["Books"](slots, pages) if confirm else None
    result = []
    for v, minimum, (c, d) in zip(WORKERS, gates(j), cuts, strict=True):
        page = bytes.fromhex(pages[str(v)])
        i = c + d
        assert sum(x >= 251 for x in page[:i]) == c
        assert c >= minimum and page[i - 1] >= 251 and page[i] < 251
        a = i
        while a and page[a - 1] >= 251:
            a -= 1
        # Two intakes at these workers have an intervening issue.
        assert c - (i - a) < minimum
        end = i
        while page[end] < 251:
            end += 1
        size = end - i
        assert 1 <= size <= 3
        if size == 3:
            assert sorted(page[i:end]) == [248, 249, 250]
        if confirm:
            for k in range(i, end):
                u = D[v][page[k] - 248]
                n = book.sent[v][u].index(k + 1)
                t = book.got[u][v][n]
                assert book.rows[u][t - 1] == 251 + slots[u].index(v)
        result.append(3 - size)
    return tuple(result)


def search(h, slots, j):
    answers = {}
    for bids in product(range(3), repeat=4):
        data = serve(h, slots, 264, j, bids)
        answers[bids] = purchases(slots, data, j)
    return answers


def cheapest(answers, jobs=(0, 1, 2, 3)):
    allowed = [
        b
        for b, r in answers.items()
        if all(r[k] == 0 for k in jobs)
        and all(b[k] == 0 for k in range(4) if k not in jobs)
    ]
    low = min(map(sum, allowed))
    return [b for b in allowed if sum(b) == low]


def initial():
    flip, cold, _ = F["archive"]()[0]
    slots, origin, _ = X["initial"](1744, flip, cold)
    return slots, origin


if __name__ == "__main__":
    slots, origin = initial()
    for p in STARTS:
        h = X["RUN"](D, slots, origin, p)[0]
        a = search(h, slots, 0)
        print(
            p,
            expected(p),
            a[NONE],
            a[expected(p)],
            cheapest(a, (0, 1)),
            cheapest(a, (2, 3)),
            cheapest(a),
            flush=True,
        )
