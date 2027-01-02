"""Read 28's two-credit comparison using the signed archive only."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXITS = HERE.parents[1]
X = run_path(str(EXITS / "read.py"))
FRONTS = run_path(str(EXITS / "switch/fronts.py"))["replay"]
V = 28
A, B, AB, BA, AA, BB = [34], [37], [34, 37], [37, 34], [34, 34], [37, 37]
CORE = [[], A, B, AB]
ORDERS = [[32, 33], [33, 32]]


def menu():
    for n in (108, 48, 72, 102, 120):
        yield AB, [], n
    for p in [[], *([v] for v in range(38)), AB, BA, AA, BB]:
        yield p, [], 96
    for p in CORE:
        for order in ORDERS:
            yield p, order, 96


def extra():
    for p, order, n in menu():
        if n == 96 and (p != AB or order):
            yield p, order, 108


def readout(samples):
    # Only 28's own comparisons. Neither elapsed time nor an expected period.
    past = {}
    first, second = [], []
    for j, (x, y) in samples:
        if past.get(j - 2) == (x, y - 3):
            first.append(j)
        if past.get(j - 3) == (x - 1, y - 4):
            second.append(j)
        past[j] = (x, y)
    return first, second


def pages(words):
    return [bytes.fromhex(x) for x in words]


def verify(flip, initial, row):
    p, order, n, (prefix, start, release, end, probe), samples = row
    slots, hand, lane, marks = initial

    def segment(grants, recorded):
        nonlocal hand, lane, marks
        hand, lane, books = X["replay"](hand, slots, grants, lane)
        assert recorded == [books.get(str(v), "") for v in range(38)]
        marks, _, points = FRONTS(flip, pages(recorded), marks)
        return points[V]

    # Verify all setup and preparation grants and their cleared cuts.
    blocks = [[v] for v in p]
    target = X["RUN"](X["DOORS"], slots, hand, p + [26])
    ready = X["RUN"](X["DOORS"], slots, hand, p)[0]
    if order:
        blocks.extend([[34, 35, 36, 37], [order[0]], [order[1]]])
    for grants, words in zip(blocks, prefix, strict=True):
        segment(grants, words)
    assert hand == ready
    if order:
        assert lane == order[0] % 2 and start[:2] == [79, [101, 99]]
    seen = sum(b >= 251 for z in prefix for b in bytes.fromhex(z[V]))
    assert start == [76 + seen, list(marks[V]), lane]
    points = segment([0, 1] * n, release)
    assert [[j, list(m)] for j, m in points] == samples
    assert list(marks[V]) == end and hand == ready
    assert sum(b < 251 for z in pages(release) for b in z) == 70 * n
    segment([26], probe)
    assert probe == [target[1][-1][1].get(str(v), "") for v in range(38)]

    first, second = readout(samples)
    pair = max(len(first), len(second)) >= 2
    # Compare with the separately read job at 26 after clearance.
    third = all(sum(b >= 251 for b in bytes.fromhex(probe[u])) >= 3 for u in (13, 16))
    assert pair == third == (p in [AB, BA])
    if pair:
        assert sum(len(w) for w in probe) == 2 * 239
        if start[-1] == 0:
            assert first == [24 + 9 * r for r in range(n // 6 - 4)] and not second
            channel, lag, base = first, 2, (138, 135)
        else:
            assert second == [44 + 9 * r for r in range(n // 6 - 6)] and first == [12]
            channel, lag, base = second, 3, (170, 166)
        for r, j in enumerate(channel):
            assert dict(points)[j - lag] == tuple(
                x + 15 * r + 3 * bool(order) for x in base
            )
    return first, second


def audit():
    panels = [
        (
            "marks",
            menu,
            "0ba7cf30ac6f4c2e2793af720e5648a94f1a4db3a08d73098b272a3ed51ea3ef",
        ),
        (
            "extra",
            extra,
            "33a1c3f5456db48b00ebe9d7f13affba1bde7b7531928393b414b1154b43d754",
        ),
    ]
    rows, observed = {}, {}
    for name, cases, digest in panels:
        raw = decompress((HERE / (name + ".json.gz")).read_bytes())
        assert sha256(raw).hexdigest() == digest
        for expected, (flip, cold, panel) in zip(
            (False, True), json.loads(raw), strict=True
        ):
            assert flip is expected
            opening = X["initial"](1744, flip, dict(zip(map(str, range(38)), cold)))
            marks, _, _ = FRONTS(flip, pages(cold), [(0, 0)] * 38)
            assert sum(b % 8 >= 3 for b in bytes.fromhex(cold[V])) == 76
            for case, row in zip(cases(), panel, strict=True):
                assert tuple(row[:3]) == case
                p, order, n = case
                key = tuple(p), tuple(order), n
                assert (flip, key) not in rows
                rows[flip, key] = row[3]
                hits = verify(flip, (*opening, marks), row)
                assert observed.setdefault(key, hits) == hits
    for flip in (False, True):
        for n in (96, 108):

            def get(p, o=()):
                return rows[flip, (tuple(p), tuple(o), n)]

            # The same signed release and clock endpoints at 28 can hide the repeats.
            for p in (B, AB, BB):
                prefix, start, z, end, _ = get(p)
                assert not any(w[V] for w in prefix)
                assert start[:2] == [76, [98, 95]] and end == get(B)[3]
                assert z[V] == get(B)[2][V] and len(z[V]) == 6 * n
            for p in CORE:
                left, right = (get(p, o) for o in ORDERS)
                # The last two grants act on disjoint sets of workers.
                for before in (left[0], right[0]):
                    a, b = [{v for v, w in enumerate(t) if w} for t in before[-2:]]
                    assert a.isdisjoint(b)
                assert list(map("".join, zip(*left[0]))) == list(
                    map("".join, zip(*right[0]))
                )
                assert left[-1] == right[-1] == get(p)[-1]
                assert left[0][-2:] == right[0][-2:][::-1]
                for before in (left[0], right[0]):
                    assert (
                        sum(b < 251 for z in before[-3:] for w in pages(z) for b in w)
                        == 114
                    )
    print(
        len(rows), "releases. Both priorities agree. 28 predicts both third receipts."
    )
    for (p, order, n), (a, b) in observed.items():
        if p in [tuple(AB), tuple(BA)]:
            print(p, order, n, "hits", len(a), len(b), "last", max(a + b))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
