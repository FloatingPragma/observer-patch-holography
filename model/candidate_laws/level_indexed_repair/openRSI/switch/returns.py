"""Six clock comparisons without matched origins. Only two observer books are timed."""

from collections import defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "gaps.py"))
M = R["M"]


def records():
    raw = decompress((R["SOURCE"] / "source.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    row = json.loads(raw)[M["B"]]
    assert row["start"]["18"][0] == 57
    R["read"](row, "collar")
    roster = {int(k): v for k, v in row["roster"].items()}
    books = []
    for u in (27, 12):
        clock = row["start"][str(u)][0]
        book = []
        word = bytes.fromhex(row["collar"]["words"][str(u)])
        for incoming, peer in M["answer"](u, word, roster):
            clock += incoming
            book.append((clock, peer if incoming else -peer))
        assert len(book) == 215
        books.append(book)
    return books


def match(books):
    a, b = books
    paths = []
    for book, peer in ((a, 12), (b, 27)):
        paths.append([i for i, (_, p) in enumerate(book) if p == -peer])
        paths.append([i for i, (_, p) in enumerate(book) if p == peer])
    assert all(len(indices) == 37 for indices in paths)
    outgoing, home, reply, away = paths
    rows = {}
    for n, (i, j, t, end) in enumerate(
        zip(outgoing, away, reply, home, strict=True), 1
    ):
        # Select the first reverse issue after this arrival. Verify its ordinal.
        assert t == next(k for k in reply if k > j)
        assert i < end and (n == 37 or end < outgoing[n])
        if n == 1:
            continue
        h = max(k for k in range(i) if a[k][1] > 0)
        k = max(p for p in range(j, t) if b[p][1] > 0)
        rows[n] = (h, i, j, k, t, end)
    return rows


def check_table(books, rows):
    a, b = books
    cases = {}
    for n, (h, i, j, k, t, end) in rows.items():
        x, y = a[h][0], b[j][0]
        cases[n] = (
            x,
            a[end][0],
            y,
            b[k][0],
            tuple(v for _, v in a[h:i]),
            tuple(v for _, v in b[k:t]),
        )
    delayed = {n: c for n, c in cases.items() if c[2] != c[3]}
    assert delayed == {
        27: (176, 177, 226, 228, (46, -44, -46), (25,)),
        33: (194, 196, 244, 245, (44,), (25,)),
        34: (198, 199, 247, 248, (46,), (25,)),
        35: (201, 202, 250, 251, (46,), (25,)),
        36: (203, 204, 253, 254, (46,), (25,)),
        37: (206, 207, 256, 257, (46,), (25,)),
    }
    for n, x, u, v in (
        (22, 162, (46,), (27, -5, -25)),
        (23, 165, (46, -46), (27, -5, -25)),
        (28, 179, (46, -44, -46), (27, -25)),
        (29, 182, (46, -46), (27, -25)),
        (32, 191, (44,), (27, -5, -25)),
    ):
        c = cases[n]
        assert c[:2] == (x, x + 1) and c[2] == c[3] and c[4:] == (u, v)
    # Symbolic check. Each key is an independent positive local cost.
    terms = {
        27: {27: 1, 28: -1, 29: 1, 23: -1, 22: 1},
        33: {33: 1, 32: -1, 22: 1},
        **{n: {n: 1} for n in range(34, 38)},
    }
    for n, form in terms.items():
        balance = defaultdict(int)
        for m, sign in form.items():
            _, _, y, z, u, v = cases[m]
            for key in ("travel", ("27", u), ("12", v)):
                balance[key] += sign
            if y != z:
                balance[y, z] += sign
        assert {k: v for k, v in balance.items() if v} == {
            "travel": 1,
            ("27", (46,)): 1,
            ("12", (25,)): 1,
            cases[n][2:4]: 1,
        }
    return terms


def witness(books, rows, terms, spans):
    """Artificial comparison dates checked against both complete local orders."""
    edges = []
    for side, book in enumerate(books):
        edges.extend(((side, i), (side, i + 1), 1) for i in range(len(book) - 1))

    def fix(a, b, d):
        edges.extend(((a, b, d), (b, a, -d)))

    for side, (peer, source) in enumerate(((12, 27), (27, 12))):
        send = [i for i, (_, v) in enumerate(books[side]) if v == -peer]
        receive = [i for i, (_, v) in enumerate(books[1 - side]) if v == source]
        for i, j in zip(send, receive, strict=True):
            fix((side, i), (1 - side, j), 20)
    for n, (h, i, j, k, t, _) in rows.items():
        fix((0, h), (0, i), 4 + 3 * (i - h - 1) + 2 * (books[0][h][1] == 44))
        fix((1, k), (1, t), 5 + 2 * (t - k - 1) + 3 * (books[1][k][1] == 25))
        if k != j:
            fix((1, j), (1, k), spans[n])
    dates = defaultdict(int)
    for _ in range(sum(map(len, books))):
        if all(dates[v] >= dates[u] + d for u, v, d in edges):
            break
        for u, v, d in edges:
            dates[v] = max(dates[v], dates[u] + d)
    assert all(dates[v] >= dates[u] + d for u, v, d in edges)
    bills = {n: dates[0, end] - dates[0, h] for n, (h, _, _, _, _, end) in rows.items()}
    corrected = {
        n: sum(s * bills[m] for m, s in form.items()) for n, form in terms.items()
    }
    assert corrected == {n: 52 + d for n, d in spans.items()}

    # Delay just the six receipts from 25 by one. Their outgoing replies stay fixed.
    moved = dates.copy()
    for n in terms:
        _, _, j, k, t, _ = rows[n]
        moved[1, k] += 1
        assert moved[1, k] - moved[1, j] == spans[n] + 1
        assert moved[1, t] - moved[1, k] == 7
        assert books[1][k][1] == 25 and t == k + 1
    for side, book in enumerate(books):
        assert all(moved[side, i] < moved[side, i + 1] for i in range(len(book) - 1))
        for i, (_, v) in enumerate(book):
            if side == 0 or abs(v) == 27:
                assert moved[side, i] == dates[side, i]
    print(
        "12 intervals", list(spans.values()), "27 corrected", list(corrected.values())
    )


def main():
    books = records()
    rows = match(books)
    terms = check_table(books, rows)
    for values in ((20, 10, 12, 14, 16, 18), (20, 10, 10, 10, 10, 10)):
        witness(books, rows, terms, dict(zip(terms, values, strict=True)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
