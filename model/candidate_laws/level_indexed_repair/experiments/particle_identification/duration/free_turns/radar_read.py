"""Two local records, a withheld contact, and separate working clocks."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import accumulate, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "vacancy_read.py"))["read"]
JOIN = run_path(str(HERE / "exchange_read.py"))["joined"]
EXTENT = run_path(str(HERE / "dose_extent.py"))


def groups(blocks, marks):
    """Report the last mark and first payer bringing a new mark in each intake."""
    end = []
    first = []
    i = previous = 0
    for block in blocks:
        payer = None
        for h, bits in block:
            assert marks[i] >= previous
            if marks[i] > previous:
                if payer is None:
                    payer = h
                previous = marks[i]
            i += 1
        end.append(previous)
        first.append(payer)
    return end, first


def promise(t, priority, a):
    """0's side predicts W from its own received contacts. No W credits."""
    end = list(accumulate(map(len, a)))
    assert all(t+1 in dict(block) for block in a)
    return [0, 0, *end[:4]], [None, None]+[2*t+6 if priority else 4]*4


def returns(home, peer, credit):
    """First completed intake at 0 that knows W has confirmed this credit."""
    return next(i for i, j in enumerate(home, 1) if j and peer[j-1] >= credit)


def reverse_check(chart, row, w, left, right, end):
    """The opposite direction is a follow-up on the same books."""
    incoming = READ(chart, w, row["words"][str(w)], 8)[1]
    f, g = row["marks"]
    peer, _ = groups(incoming, g)
    assert list(map(len, incoming)) == [3]*8
    assert peer == [0, 0, *end]
    for start in (2, 3, 4):
        assert returns(peer, f, 3*start)-start == 3 + (left == right == start+1)


def check(t, priority, chart, row, left, right):
    w, d, v = 2*t+3, 2*t+1, t+1
    books = {h: READ(chart, h, row["words"][str(h)]) for h in chart}
    # Close the last comparison from 0's sixth intake to V's seventh.
    out = READ(chart, 0, row["words"]["0"], 7)[0][6]
    inc = READ(chart, v, row["words"][str(v)], 7)[1][6]
    assert list(dict(out)) == list(dict(books[0][0][0])) and len(out) == 3
    assert dict(inc)[0] == dict(out)[v]
    a, b = books[0][1], books[w][1]
    predict = promise(t, priority, a)
    f, g = row["marks"]
    received, direction = groups(a, f)
    actual = groups(b, g)
    assert actual == predict
    assert [len(r) for r in b] == [3]*6
    end = list(accumulate(map(len, a)))
    for i, block in enumerate(a, 1):
        wanted = [u for u in chart[0][1] if (u != 7 or i != left) and (u != d or i != right)]
        assert list(dict(block)) == wanted and len(block) == len(wanted)
        routes = [u for u in wanted if u != v]
        first = routes[0] if routes and i > 1 else None
        assert direction[i-1] == first
        assert received[i-1] == 3*(i-1-bool(i == left == right))

    prices = []
    for start in (1, 2):
        price = returns(received, g, end[start-1])-start
        prices.append(price)
        assert price == 3 + (left == right == start+3)
    reverse_check(chart, row, w, left, right, end)
    counts, _ = JOIN((f[:end[-1]], g[:18]))
    assert [counts[i] for i in end] == [0, 1, 1, 1, 1 if left == right == 5 else 2, 2]
    return prices, direction, actual, books


def calibration(t, books):
    """Match both quiet reference clocks and find a pair of full passages."""
    v, w = t+1, 2*t+3
    for u in (v, 3*t, w, 2*t+24, 4):
        out, inc = books[u]
        for rows in (out, inc):
            assert all(len(group) == 3 and list(dict(group)) == list(dict(rows[0]))
                       for group in rows)
    # A payment on W -> 4 in intake i-1 leads to 4 -> 7, 7 -> 0.
    # At 0 compare the shared outgoing payment to V to cancel the last delay.
    # Between two unaffected intakes the hand at 7 may have turned.
    intact = {}
    for i in range(1, 6):
        at0 = books[0][1][i]
        at7 = books[7][1][i]
        reply = books[7][0][i]
        if len(at0) == len(at7) == len(reply) == 3:
            signature = tuple(tuple(dict(r)) for r in (at0, at7, reply))
            if signature in intact:
                return intact[signature], i+1
            intact[signature] = i+1
    raise AssertionError("No matching bridge")


def audit(t, chart, books, left, right):
    """Match signed books, including both paths of lost payments."""
    x = 4*t
    route1 = (0, 7, 2, 25, 12, 15, 10, 27, 30, 29, 18)
    route2 = (0, 2*t+1, x, x+7, x+2, x+25, x+12, x+15, x+10, x+27, x+30)
    losses = set()
    for path, target in ((route1, left), (route2, right)):
        for i in range(2*target):
            losses.add((path[2*target-i], path[2*target-1-i], i//2))
    if t == 128:
        # At 275 the collector never pays back. The missing reply at 524
        # on intake six is a separate effect, traced in the follow-up.
        sink = 2560
        assert chart[275][0] == [284, sink, 524]
        losses.update((sink, 275, i) for i in range(6))
        losses.update({(275, sink, 3), (275, 284, 4), (284, 275, 5),
                       (275, sink, 5), (275, 524, 5)})
    for u, (out, inc) in books.items():
        doors, priority = chart[u]
        cursor = doors.index(out[0][0][0])
        if u == 275 and t == 128:
            assert cursor == 2 and list(dict(inc[0])) in ([284, 524], [524, 284])
        for i, (sent, received) in enumerate(zip(out, inc, strict=True)):
            forward = [doors[(cursor+j)%3] for j in range(len(sent))]
            assert forward == [v for v, _ in sent]
            assert sorted(forward) == sorted(v for v in doors if (u, v, i) not in losses)
            cursor += len(sent)
            assert [v for v, _ in received] == [v for v in priority if v >= 0 and (v, u, i) not in losses]
            for v, bits in sent:
                if v in books:
                    assert dict(books[v][1][i])[u] == bits
            for v, bits in received:
                if v in books:
                    assert dict(books[v][0][i])[u] == bits
    return calibration(t, books)


def load(name, expected):
    data = (HERE / name).read_bytes()
    assert sha256(data).hexdigest() == expected
    return json.loads(gzip.decompress(data))


def main():
    data = load("radar.json.gz", "54c627cdec2553b204a59e9dde8b82f962c36c025ec0326a1f77287aa44b626f")
    extra = load("collector.json.gz", "f80c68bd4a7cf12dccf1ca696ede68bb819e71faa05e064a0d47633b9a61bdc2")
    assert set(extra) == {"3/0", "3/1"}
    assert set(data) == {f"{level}/{p}" for level in (2, 3, 4) for p in (0, 1)}
    calls, passages, changes = Counter(), Counter(), Counter()
    plans = list(product((0, 3, 4, 5), repeat=2))
    first = {}
    for key, d in sorted(data.items()):
        level, p = map(int, key.split("/"))
        t = 2*4**level
        chart = {int(k): v for k, v in d["chart"].items()}
        assert len(chart) == 27 and len(d["rows"]) == 16
        for u, (near, priority) in chart.items():
            assert tuple(near) == EXTENT["contacts"](level, u)
            assert priority == sorted(near, reverse=bool(p))
        if level == 4:
            EXTENT["collar"](chart, size=757)
        routes = {(v, x) for v in chart[0][0] for x in chart[2*t+3][0]
                  if v in EXTENT["contacts"](level, x)}
        assert routes == {(7, 4), (2*t+1, 2*t+6)}
        if level == 3:
            assert set(extra[key]["chart"]) == {"275", "284"}
            chart.update({int(k): v for k, v in extra[key]["chart"].items()})
        for left, right in plans:
            name = f"{left}/{right}"
            row = d["rows"][name]
            if level == 3:
                other = extra[key]["rows"][name]
                for field in ("sha256", "events", "marks"):
                    assert row[field] == other[field]
                assert set(other["words"]) == {"275", "284"}
                row = dict(row, words=row["words"] | other["words"])
            prices, direction, actual, books = check(t, p, chart, row, left, right)
            calls[tuple(prices)] += 1
            passages[audit(t, chart, books, left, right)] += 1
            index = level, name
            if not p:
                first[index] = prices, direction, actual
                continue
            old, before, previous = first[index]
            assert prices == old and actual[0] == previous[0]
            assert all(x != y for x, y in zip(actual[1][2:], previous[1][2:], strict=True))
            for x, y in zip(direction[1:], before[1:], strict=True):
                assert (x is None) == (y is None)
                changes["absent" if x is None else "same" if x == y else "changed"] += 1
    assert calls == {(3, 3): 84, (4, 3): 6, (3, 4): 6}
    assert changes == {"changed": 177, "same": 54, "absent": 9}
    print("Return pairs", dict(calls), "first contact", dict(changes), "bridges", dict(passages))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
