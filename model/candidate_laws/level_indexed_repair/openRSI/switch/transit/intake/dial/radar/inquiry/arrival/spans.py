"""Check the prediction from 21 before either interval begins."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "read.py"))
D, ids = B["D"], B["ids"]
SHIFT = (0, 1, 2, 4, 8, 16, 24, 30)
SIX = {(a, 6 - a) for a in range(7)}
CROSS = (-1, 0, 0, -1)  # 23 contains 40
BACK = (0, -1, -1, 0)  # 40 contains 23
SMALL = {1: BACK, 2: (0, -1, 0, -1), 3: (-1, 0, -1, 0), 4: CROSS, 5: (-1, 1, 0, -1)}


def load(name, digest, shifts, menu):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    tests = json.loads(raw)
    out = {tuple(t[:3]): t for t in tests}
    assert len(out) == len(tests)
    assert out.keys() == {(n, a, b) for n in shifts for a, b in menu}
    return out


def visits(books, known, limit):
    # Pre-intervention recurrence on eight active sites. Stock above one
    # alone pays. The two sponsor triples never see the funding limit here.
    rules = D["P"]
    doors = dict(zip(ids, rules["NEAR"], strict=True))
    slots = rules["slots"](True)
    stock = {u: int(u != 38) + 600 * (u in (19, 40)) for u in ids}
    hand = dict(zip(ids, map(int, "00020001"), strict=True))
    log = {u: bytearray() for u in ids}
    view = {u: dict.fromkeys(ids, 0) for u in ids}
    for step in range(limit):
        inbox = {u: [] for u in ids}
        before = view[38][38]
        for u in ids:
            if u % 2 != step % 2:
                continue
            for _ in range(min(3, stock[u] - 1)):
                v = doors[u][hand[u]]
                log[u].append(hand[u])
                stock[u] -= 1
                hand[u] = (hand[u] + 1) % 3
                if v != 42:
                    inbox[v].append(u)
        for i, u in enumerate(ids):
            for v in sorted(inbox[u], key=slots[u].index):
                log[u].append(3 + slots[u].index(v))
                stock[u] += 1
                for w in ids:
                    view[u][w] = max(view[u][w], view[v][w])
                view[u][u] += 1
                assert tuple(view[u].values()) == known[i][view[u][u]]
        for u, book in zip(ids, books, strict=True):
            assert book.startswith(log[u])
        yield step + 1, before, hand, stock, log, view


def cycle(books, known):
    delta = dict(zip(ids, (2, 6, 3, 3, 6, 3, 3, 2), strict=True))
    snapshots = []
    for tick, before, hand, stock, log, view in visits(books, known, 38):
        if tick in (22, 30, 38):
            n = (tick - 22) // 8
            assert before < 7 + 3 * n == view[38][38]
            snapshots.append(
                [
                    (
                        hand[u],
                        stock[u] + 10 * n * (u in (19, 40)),
                        len(log[u]) - n * (14 if u in (19, 40) else 2 * delta[u]),
                        tuple(view[u][v] - n * delta[v] for v in ids),
                    )
                    for u in ids
                ]
            )
    assert snapshots[1] == snapshots[2] != snapshots[0]


def forecast(prefix, marks):
    # 21's own signed entries and delivered marks through the trigger only.
    incoming = [x for x in prefix if x >= 3]
    assert len(incoming) == len(marks)
    for i, j in enumerate(range(7, len(incoming), 3)):
        if incoming[j] == 3:  # 38, as opposed to 8
            assert marks[j] - 2 * i in (5, 6)
            return i, BACK if marks[j] - 2 * i == 5 else CROSS
        assert incoming[j] == 4
    return None


def check():
    tests = load(
        "spans.json.gz",
        "47278a910d7049483be00265746d8c2e36ca1e24c3d1b9905abddd61801f46d8",
        SHIFT,
        SIX | {(a, 0) for a in range(6)},
    )
    more = load(
        "further.json.gz",
        "1e8974f60c76c026ef4a34009dfec5dfe9563360ee15ac5ba8a5fa748eb4a501",
        (*SHIFT, 61, 100),
        SIX | {(0, 0)},
    )
    for key, row in more.items():
        if key in tests:
            assert tests[key] == row[:-1]
        tests[key] = row

    prefixes = {}
    totals = Counter()
    reversed_books = set()
    signs = 0
    plain40 = {}
    smaller = {}
    gaps = run_path(str(HERE / "gaps.py"))
    for (n, a, b), row in tests.items():
        cuts, words, (y, x) = row[3:6]
        books = list(map(bytes.fromhex, words))
        p = D["routes"](True, books)
        k = B["replay"](p)
        start = 23 + 6 * n
        r = 8 + 2 * n
        e = 8 + 3 * n
        assert cuts == [[t, t, p[3][t - 1][0] + 1, d] for t, d in ((e - 1, a), (e, b))]
        assert y == [z[4] for z in k[7][1:]]
        assert x == [z[7] for z in k[4][1:]]
        # Both ends of both intervals. A nonnegative difference certifies
        # a directed causal path. No subtraction of different clocks.
        order = (
            x[start - 1] - r,
            y[r - 1] - start,
            x[start + 2] - (r + 1),
            y[r] - (start + 3),
        )
        if a in (5, 6) and not b:
            # Even all eight cumulative marks through the three predictors
            # do not reveal a missing sixth grant.
            for u, limit in ((2, e), (4, start - 5), (7, r - 2)):
                view = (books[u][: p[u][limit - 1][0] + 1], k[u][: limit + 1])
                assert smaller.setdefault((n, u), view) == view
        if a + b in SMALL:
            assert order == SMALL[a] and b == 0
            if a == 5:
                assert ids[p[2][e - 1][1]] == 38 and k[2][e][7] == 5 + 2 * n
                assert min(k[4][start][2], k[7][r][2]) >= e and order != BACK
            continue
        if (n, a, b) == (0, 0, 0):
            cycle(books, k)
        q, t = row[6]
        assert q == [z[2] for z in k[7][1:]]
        assert t == [z[7] for z in k[2][1:]]
        assert k[4][start][2] >= e and q[r - 1] >= e
        end, who, issue = p[2][e - 1]
        prefix = books[2][: end + 1]
        prediction = forecast(prefix, t[:e])
        local = books[7][p[7][r - 1][0] : p[7][r][0] + 1]
        if a + b == 0:
            assert prediction is None and ids[who] == 8 and order == CROSS
        else:
            assert (end, ids[who], issue) == (14 + 6 * n, 38, 16 + 6 * n)
            before = (prefix, tuple(t[: e - 1]))
            assert prefixes.setdefault(n, before) == before
            assert prediction == (n, order)
            assert order == (BACK if a >= 2 else CROSS)
            totals[order] += 1
        at40 = books[7][: p[7][r - 3][0] + 1]
        assert plain40.setdefault(n, at40) == at40
        assert (
            y[r - 3] - (start - 6),
            x[start - 6] - (r - 3),
            ids[p[4][start - 6][1]],
        ) == ((1, 0, 10) if order == BACK else (0, 1, 40))
        assert y[r - 1] >= start - 5 and x[start - 1] >= r - 2
        if n >= 2 and order == BACK:
            gaps["check"](books, p, n)
            reversed_books.add(tuple(words))
            signs += 1
        for delay in (10, 400):
            dates = B["R"]["witness"](books, p, delay, 1, lead=2500)

            def span(u, c, length):
                return dates[u][p[u][c + length - 1][0]] - dates[u][p[u][c - 1][0]]

            assert (span(4, start, 3), span(7, r, 1)) == (
                (3001, 6000)
                if order == BACK
                else (5998, 3000)
                if a + b
                else (8999, 6000)
            )
        assert local == bytes(map(int, "31203" if b >= 5 else "31201203"))
    assert signs == 40 and len(reversed_books) == 8
    assert totals == {CROSS: 20, BACK: 50}
    return len(tests), totals[CROSS], totals[BACK]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Preparations, six-grant 23 outside, six-grant 40 outside", *check())
