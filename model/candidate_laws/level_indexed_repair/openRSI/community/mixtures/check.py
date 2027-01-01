"""Predict two receipt counts from independently registered source doses."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(
    str(HERE.parents[2] / "experiments/tidal_shape/reply_area/extension/read.py")
)
U, B, W, D, E = range(5)
# Complete turns per 144 grants at the two sources, E on D's side.
H = ((55, 21, 8, 3, 1), (3, 9, 24, 63, 21))
MIXES = {(18, 54), (54, 18), (72, 72)}
CONTROLS = {(17, 54), (18, 53), (71, 71)}


def columns(ext):
    if ext == D:
        return H
    return tuple(tuple(reversed(c[:4])) + (c[4],) for c in reversed(H))


def predict(ext, u, d):
    left, right = columns(ext)
    return tuple((u * x + d * y) / F(144) for x, y in zip(left, right, strict=True))


def ratio(ext, u, d):
    _, b, w, _, _ = predict(ext, u, d)
    return w / b


def stamps(logs):
    return tuple(sum(m >= 3 for m in bytes.fromhex(logs[i])) for i in (B, W))


def restored(u, d):
    return all(t.denominator == 1 for e in (U, D) for t in predict(e, u, d))


def arithmetic():
    assert [
        (u, t - u) for t in range(2, 73) for u in range(1, t) if restored(u, t - u)
    ] == [(18, 54), (54, 18)]
    assert next(x for x in range(1, 145) if restored(x, x)) == 72
    for u, d in MIXES | {(144, 0), (0, 144)}:
        a = ratio(U, u, d)
        b = ratio(D, u, d)
        gap = b - F(64, 63) * a
        assert gap == F(6912 * u * d, 63 * (21 * u + 9 * d) * (24 * u + 8 * d))
        assert b == F(64, 63) * ratio(U, 7 * u, 9 * d)
    assert ratio(D, 18, 54) - F(64, 63) * ratio(U, 18, 54) == F(1, 7)
    assert ratio(D, 72, 72) - F(64, 63) * ratio(U, 72, 72) == F(4, 35)


def replay(sites, chart, first, budget, lane):
    """Keep the priming lane. A joint purchase initially funds opposite lanes."""
    doors, incoming, _ = chart
    books = [bytearray() for _ in sites]
    hand = first[:]
    stock = budget + [0]
    quiet = 0
    while quiet < 2:
        sent = set()
        for i, u in enumerate(sites):
            if u % 2 != lane:
                continue
            for _ in range(min(3, stock[i])):
                d = hand[i]
                hand[i] = (d + 1) % 3
                books[i].append(d)
                v = doors[i][d]
                stock[i] -= 1
                stock[v] += 1
                sent.add((i, v))
        for v, peers in enumerate(incoming):
            for j, u in enumerate(peers):
                if (u, v) in sent:
                    books[v].append(3 + j)
        quiet = 0 if sent else quiet + 1
        lane = 1 - lane
    assert stock[-1] == sum(budget)
    return [w.hex() for w in books], hand, lane


def check(row, witness, hits, controls):
    sites = row["sites"]
    chart = R["contacts"](row)
    near, _, ext = chart
    assert len(sites) == 5 and ext in (U, D)
    assert witness["sites"] == sites and witness["priority"] == row["priority"]
    _, hands = R["purchase"](sites, chart, row["first"], [1] * 5, row["prime"])
    primer, init, lane = replay(sites, chart, row["first"], [1] * 5, 0)
    assert primer == row["prime"] and init == hands
    # Test the inverse in the actual door charts and both pure-source records.
    for source, column, train in zip((U, D), columns(ext), row["trains"], strict=True):
        for i in range(5):
            assert 3 * column[i] - sum(column[v] for v in near[i] if v < 5) == 144 * (
                i == source
            )
        for log in (row["full"][source], train):
            assert stamps(log) == (3 * column[B], 3 * column[W])
    seen = set()
    for u, d, books in witness["trials"]:
        assert (u, d) not in seen
        seen.add((u, d))
        budget = [u, 0, 0, d, 0]
        logs, end, _ = replay(sites, chart, hands, budget, lane)
        assert logs == books
        bill = [sum(z < 3 for z in bytes.fromhex(word)) for word in logs]
        other, alt, _ = replay(sites, chart, hands, budget, 1 - lane)
        assert alt == end and stamps(other) == stamps(logs)
        controls[lane, other != logs] += 1
        turns = predict(ext, u, d)
        assert (end == hands) == all(t.denominator == 1 for t in turns)
        assert (end == hands) == ((u, d) in MIXES)
        if end == hands:
            assert tuple(bill) == tuple(3 * t for t in turns)
            assert stamps(books) == (3 * turns[B], 3 * turns[W])
            hits[u, d, ext, stamps(books)] += 1
    assert seen == MIXES | CONTROLS


def main():
    arithmetic()
    base = decompress((R["HERE"] / "books.json.gz").read_bytes())
    assert (
        sha256(base).hexdigest()
        == "e6e0724d2d59501e392aeccaa7b3147fb6f6b6b7539b1f7007ffdd76fa326b75"
    )
    tape = decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(tape).hexdigest()
        == "122b2336937195788560f44e6f1c89e993781b4847a9d6c9d7d54bbcbf047cbe"
    )
    rows = [r for r in json.loads(base) if len(r["sites"]) == 5]
    hits, controls = Counter(), Counter()
    for row, witness in zip(rows, json.loads(tape), strict=True):
        check(row, witness, hits, controls)
    assert controls == {(0, True): 96, (1, True): 48}
    print("Next lane, changes with opposite lane", controls)
    assert len(hits) == 6 and set(hits.values()) == {12}
    print(
        "72 mixed purchases and 72 shorter controls. U,D doses, E location, B,W receipts"
    )
    for u, d, ext, bw in sorted(hits):
        print(u, d, "UBWD"[ext], bw)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
