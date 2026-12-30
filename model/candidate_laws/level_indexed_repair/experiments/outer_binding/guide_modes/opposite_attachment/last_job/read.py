"""Check the preparation balances and follow the only free job from its buyer to its catcher."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "read.py"))
# These are the held forecasts registered before opening the native books.
HELD = {
    (202, 301): ([2, 44], 46, 117),
    (202, 355): ([2, 46, 48, 54], 66, 547),
    (202, 583): ([8, 12, 14, 36, 92, 100], 105, 150),
    (3, 535): ([2, 14, 16, 22, 54, 78, 96], 113, 580),
    (3, 643): ([2, 4, 6, 12, 28, 62, 78], 90, 1349),
}


def decode(raw):
    return {int(u): bytes.fromhex(w) for u, w in raw.items()}


def balances(books, chart, stock, hands, sink):
    sent, received = Counter(), Counter()
    opening_total = sum(stock.values())
    collected = 0
    for u, tape in books.items():
        for w in tape:
            assert 0 <= w < 6
            if w < 3:
                assert stock[u] > 1 and w == hands[u]
                stock[u] -= 1
                hands[u] = (w + 1) % 3
                v = chart[u][0][w]
                if v != sink:
                    sent[u, v] += 1
                else:
                    collected += 1
            else:
                stock[u] += 1
                received[chart[u][1][w - 3], u] += 1
    assert sent == received and sum(stock.values()) + collected == opening_total


def track(books, buyer, chart, stock, hands, stop=None):
    position = Counter()
    u = buyer
    path = [u]
    while stock[u] > 1 and u != stop:
        assert stock[u] == 2
        w = books[u][position[u]]
        assert w == hands[u]
        position[u] += 1
        hands[u] = (w + 1) % 3
        v = chart[u][0][w]
        r = books[v][position[v]]
        assert 3 <= r < 6 and chart[v][1][r - 3] == u
        position[v] += 1
        stock[u] -= 1
        stock[v] += 1
        path.append(v)
        u = v
    assert all(position[v] == len(tape) for v, tape in books.items())
    assert all(n <= 1 or (n == 2 and v == stop) for v, n in stock.items())
    return path


def sale(raw, u, chart, stock, hands, size):
    # A fresh grant is admitted only after a refusal. Check what each one bought.
    assert len(raw["fresh"]) == size
    books = decode(raw["books"])
    want = {}
    for fresh in raw["fresh"]:
        assert fresh == max(0, 2 - stock[u])
        stock[u] += fresh - 1
        w = hands[u]
        v = chart[u][0][w]
        hands[u] = (w + 1) % 3
        stock[v] += 1
        want.setdefault(u, bytearray()).append(w)
        want.setdefault(v, bytearray()).append(3 + chart[v][1].index(u))
    assert books == want


def check_gate(case, stopped, buyer, chart, stock, hands, n):
    first = decode(stopped["before_reopening"])
    second = decode(stopped["after_reopening"])
    joined = {
        u: first.get(u, b"") + second.get(u, b"") for u in first.keys() | second.keys()
    }
    assert joined == decode(case["release"])
    path = track(first, buyer, chart, stock, hands, stop=628)
    assert (path[-1], path.count(buyer) - 1) == ((628, 1) if n == 354 else (547, 4))
    for u, price in zip(
        (buyer, 628, 547), (1, 0, 2) if n == 354 else (1, 1, 1), strict=True
    ):
        bid = stopped["prices"][str(u)]
        assert bid["fresh"] == [price]
        sale(bid, u, chart, stock.copy(), hands.copy(), 1)
    if n == 354:
        assert track(second, 628, chart, stock, hands)[-1] == 547
    else:
        assert not second


def verify(level):
    d = json.loads(gzip.decompress((HERE / f"level{level}.json.gz").read_bytes()))
    source, buyer = d["source"], d["buyer"]
    chart = {int(u): v for u, v in d["chart"].items()}
    old = PRIOR["F"]["books"](level)
    j = old["sites"].index(source)
    t, workers = PRIOR["setup"](old, j, True)
    late = json.loads((HERE.parent / "late.json").read_text())[str(level)]
    assert old["sites"][t] == buyer
    assert set(d["residents"]) == {old["sites"][i] for i in workers}
    initial = dict(zip(old["sites"], late["hands"][:-1], strict=True))
    assert all(row[2] == initial.get(u, 0) for u, row in chart.items())
    gate = (
        json.loads(gzip.decompress((HERE / "intercept.json.gz").read_bytes()))
        if level == 202
        else {}
    )
    paths = {}
    for key, case in d["cases"].items():
        n = int(key)
        stock = Counter(d["residents"])
        stock[source] += n
        hands = {u: v[2] for u, v in chart.items()}
        balances(decode(case["preparation"]), chart, stock, hands, d["sink"])
        assert stock[buyer] == 2 and all(u == buyer or s <= 1 for u, s in stock.items())
        start, first = stock.copy(), hands.copy()
        if key in gate:
            check_gate(case, gate[key], buyer, chart, start.copy(), first.copy(), n)
        path = track(decode(case["release"]), buyer, chart, stock, hands)
        end = path[-1]
        assert end != buyer and start[end] == 0
        prices = case["prices"]
        assert [p["fresh"] for p in prices] == [[0, 1], [2], [1], [1]]
        for p, u, cut, door, size in zip(
            prices,
            (buyer, end, buyer, end),
            (start, start, stock, stock),
            (first, first, hands, hands),
            (2, 1, 1, 1),
            strict=True,
        ):
            sale(p, u, chart, cut.copy(), door.copy(), size)
        assert prices[1]["books"] == prices[3]["books"]
        returns = [i for i, u in enumerate(path) if i and u == buyer]
        if (level, n) in HELD:
            assert (returns, len(path) - 1, end) == HELD[level, n]
            print(level, n, "returns", returns, "last", len(path) - 1, end)
        paths[n] = path
    assert all(str(n) in d["cases"] for lev, n in HELD if lev == level)
    if level == 202:
        assert set(gate) == {"354", "355"}
        for part in ("preparation", "release"):
            assert (
                d["cases"]["354"][part][str(buyer)]
                == d["cases"]["355"][part][str(buyer)]
            )
        assert source not in paths[354] and source not in paths[355]
        assert paths[354][-1] == paths[355][-1] == 547
        for n, expected in ((354, [2, 62, 64, 70]), (355, [2, 46, 48, 54])):
            assert [i for i, u in enumerate(paths[n]) if i and u == buyer] == expected
        # Removing the two extra closed excursions gives the shorter route in full.
        long = paths[354].copy()
        for root, span in ((415, 2), (419, 14)):
            pos = long.index(root)
            assert long[pos + span] == root
            del long[pos + 1 : pos + span + 1]
        assert long == paths[355]
        left, right = (d["cases"][str(n)] for n in (354, 355))
        assert left["release"]["547"] == right["release"]["547"]
        assert left["prices"] == right["prices"]
    return paths


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for lev in (3, 202):
        verify(lev)
