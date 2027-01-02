from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
X = R["X"]
D = R["D"]
V = range(38)


def records():
    raw = decompress((HERE / "fuel.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "ad5370f0c19fb9c8344cc6d62dc6e7f1ae373608e06c15853ab36c4c351d88b5"
    )
    return json.loads(raw)


def interval(w, letter, x):
    i = 0
    for _ in range(200):
        i = w.index(letter, i) + 1
    j = i
    for _ in range(x):
        j = w.index(letter, j) + 1
    return w[i - 1 : j - 1]


def compare(pages, slots, x):
    a, b = (bytes.fromhex(pages[str(u)]) for u in (11, 18))
    issue = 248 + D[11].index(18)
    receipt = 251 + slots[18].index(11)

    def read(v, w):
        return (
            sum(w.count(251 + j) for j in range(len(slots[v])))
            if v == 11
            else sum(w.count(248 + j) for j in range(3))
        )

    first, second = interval(a, issue, x), interval(b, receipt, x)
    return (read(11, first), read(18, second), first.count(251 + slots[11].index(0))), (
        read(11, a),
        read(18, b),
    )


def prediction():
    a = [
        [F(3 * (u == v) - (u in D[v])) for v in V] + [F(3 * (u == i)) for i in (11, 18)]
        for u in V
    ]
    for i in V:
        row = [x / a[i][i] for x in a[i]]
        a[i] = row
        for j in V:
            if i != j and a[j][i]:
                a[j] = [x - a[j][i] * y for x, y in zip(a[j], row)]
    for i, j in ((11, 38), (18, 39)):
        w = [row[j] for row in a] + [0]
        assert all(3 * w[v] - sum(w[u] for u in D[v]) == 3 * (v == i) for v in V)
        base = 4000 * (w[0] + w[1])
        slope = sum(w[u] for u in R["EXTRA"]) - (i == 11)
        radius = sum(
            max(abs(w[u] - sum(w[k] for k in D[v]) / 3) for u in D[v]) for v in V
        )
        yield base, slope, radius


def totals(books, slots, funds):
    out = []
    for v in V:
        w = bytes.fromhex(books[str(v)])
        counts = tuple(w.count(j) for j in range(248, 254))
        assert sum(counts) == len(w)
        assert sum(counts[:3]) - sum(counts[3:]) == funds.get(v, 0)
        out.append(counts)
    for v in V:
        for j, u in enumerate(slots[v]):
            assert out[v][3 + j] == out[u][D[u].index(v)]
    return out


def different_order(slots, hand, lane, pair):
    """Counterfactual serial payment order. Double 11 alone, outside native service."""
    hand = hand.copy()
    if pair:
        for v in (34, 37):
            hand, lane, _ = X["replay"](hand, slots, [v], lane)
    stock = [4000 if v < 2 else 1260 if v in R["EXTRA"] else 0 for v in V]
    matched = issued = received = 0
    for _ in range(400):
        for v in range(lane, 38, 2):
            for _ in range(min(stock[v], 6 if v == 11 else 3)):
                u = D[v][hand[v]]
                hand[v] = (hand[v] + 1) % 3
                stock[v] -= 1
                if u < 38:
                    stock[u] += 1
                issued += v == 18
                received += u == 11
                if v == 11 and u == 18:
                    matched += 1
                    if matched == 200:
                        early = (received, issued)
                    if matched == 381:
                        return received - early[0], issued - early[1]
        lane ^= 1
    raise AssertionError("Missing transfer")


def check():
    bound = list(prediction())
    assert bound == [(10000, F(34, 9), F(2389, 180)), (8000, F(59, 18), F(26381, 2160))]
    full = {}
    for panel, (flip, cold, group) in zip(records(), R["archive"](), strict=True):
        slots, hand, lane = X["initial"](1744, flip, cold)
        for p in (False, True):
            assert different_order(slots, hand, lane, p) == (273, 273)
        for alternatives, (pair, k, m, (_, prefix)) in zip(panel, group, strict=True):
            t, x, y, z = R["TABLE"][k, m]
            extra = 4000 if not m else k * (R["N"] // m)
            funds = {0: 4000, 1: 4000, **{v: extra for v in R["EXTRA"]}}
            assert all(alternatives[0][v].startswith(w) for v, w in prefix.items())
            assert len(alternatives) == 3
            accounts = [totals(book, slots, funds) for book in alternatives]
            assert accounts[0] == accounts[1] == accounts[2]
            directed = tuple(row[:3] for row in accounts[0])
            assert full.setdefault((pair, k, m), directed) == directed
            (marked, whole), (later, g), (early, h) = [
                compare(book, slots, x) for book in alternatives
            ]
            assert whole == g == h
            assert marked == (t + 2 * (x + y + z) // 3, x + y + z, t)
            assert (marked != later) == (marked != early) == (m > 0 and 0 < k < 4)
            for n, (base, slope, radius) in zip(whole, bound, strict=True):
                assert abs(n - (base + slope * extra)) <= radius
            if (k, m) == (1, 2):
                assert whole == (14759, 12129)
                assert later == ((451, 405, 181) if pair else (450, 405, 181))
                assert early == ((450, 403, 181) if pair else (451, 404, 181))
            if not flip:
                print(pair, k, m, marked, whole, later, early)
    assert len(full) == 14
    # On complete fuel the payer table need not retain rank two.
    u, v, w = [
        tuple(full[False, k, 7][i][D[i].index(18)] for i in (11, 17, 31))
        for k in range(3)
    ]
    assert (u, v, w) == ((3332, 2666, 1999), (3906, 2993, 2280), (4479, 3320, 2560))
    assert (
        sum(u[i] * (v[i - 2] * w[i - 1] - v[i - 1] * w[i - 2]) for i in range(3))
        == 345247
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check()
