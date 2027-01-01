"""One price table and one monotone conversion for three continuing openings."""

from pathlib import Path
from runpy import run_path
from collections import Counter, defaultdict
from hashlib import sha256
import json

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "separate.py"))
C = S["C"]
PRICES = {
    7: {"04": 4, "05": 8, "14": 3, "15": 5, "25": 8, "52": 4},
    18: {"03": 6, "05": 4, "13": 5, "23": 6, "42": 4},
}


def clock(book, prices):
    out = [0]
    amount = 0
    for i, c in enumerate(book):
        key = "".join(map(str, book[max(i - 1, 0) : i + 1]))
        amount += prices.get(key, 2)
        if c >= 3:
            out.append(amount)
    return out


def receipts(book, n):
    stop = [i for i, t in enumerate(book, 1) if t >= 3][n - 1]
    c = Counter(book[:stop])
    return tuple(c[i] for i in range(6))


def record():
    orders = []
    earlier = []
    for label, long, books, _, pairs in C["sources"]():
        assert len(pairs) == 1789 and max(pairs.values()) == 302
        assert pairs[(-1 if long else 1), 292, 278] == (87 if long else 88)
        assert receipts(books[7], 292) == (127 - int(long), 126, 126, 108, 91, 93)
        assert receipts(books[18], 278) == (93, 92, 93, 126, 81, 71)
        earlier.append((books[7][:188], books[18][:153]))
        one = S["priced"](books, S["replacement"](long))
        for h, k, v in (
            (7, 5, (1439725, 433020) if long else (717912, 7030121)),
            (18, 3, (7711895, 5451255) if long else (5761172, 7334940)),
        ):
            t = one[h]
            assert (t[k] - t[k - 1], t[k + 1] - t[k]) == v
        x, y = (clock(books[h], PRICES[h]) for h in (7, 18))
        for i, j, s, u, v in (
            [(305, 295, -1, 2031, 1727), (850, 920, 1, 6023, 5295)]
            if long
            else [(305, 294, 1, 2029, 1723), (850, 919, -1, 6020, 5294)]
        ):
            assert (s, i, j) in pairs and (x[i], y[j]) == (u, v)
        assert (x[292], y[278]) == ((1928, 1633) if long else (1933, 1636))
        orders.extend((x[i], s, y[j]) for s, i, j in pairs)
        print(label, x[292], y[278], x[-1], y[-1])
    assert all(t == earlier[0] for t in earlier)
    assert len(orders) == 5367
    return sorted(orders)


def limits(orders):
    below, above = {}, {}
    for x, s, y in orders:
        if s < 0:
            below[x] = max(below.get(x, y), y)
        else:
            above[x] = min(above.get(x, y), y)
    return below, above


def sharp(below, above):
    # Test both limiting slopes by exact cross multiplication.
    assert below[6020] == 5294 and above[6023] == 5295
    assert below[2031] == 1727 and above[2029] == 1723
    for left, v in below.items():
        for u, w in above.items():
            if left < u:
                assert 3 * (w - v) >= u - left
            elif left > u:
                assert v - w <= 2 * (left - u)
            else:
                assert w > v


def convert(t, below, above):
    """Eight times the frozen comparison reading. Unit of the output is 1/8."""
    low = max(4 * y + min(t - x, 9 * (t - x)) for x, y in below.items())
    high = min(4 * y + max(t - x, 9 * (t - x)) for x, y in above.items())
    assert low < high
    return low + high


def grants():
    # Predict complete signed words on two unmodified B openings.
    forecast = C["F"]
    prior = forecast["PRIOR"]
    label = forecast["LONG"]
    opening = prior["load"]("books.json.gz", prior["DIGEST"])[label]
    prefix = C["load"](
        "gateway_prefix.json.gz",
        "f55636e5dae5a9c1e484e27cc1f25e041381d1658ec7cd4703c91b793488bdd9",
    )[label]
    roster = {int(u): s for u, s in opening["roster"].items()}
    base = {int(u): s[:4] for u, s in opening["opening"].items()}
    result = {}
    for root in (0, 16):
        stocks, hands, credits, debits = forecast["zipcols"](base)
        grant = [root, credits[root] + debits[root], 1]
        u = root
        words = defaultdict(bytearray)
        while stocks[u]:
            words[u].append(hands[u])
            v = roster[u][0][hands[u]]
            hands[u] = (hands[u] + 1) % 3
            if v == opening["sink"]:
                break
            words[v].append(3 + roster[v][1].index(u))
            credits[v] += 1
            u = v
        signed = {str(i): w.hex() for i, w in words.items()}
        result[root] = dict(books=signed, credit18=credits[18], grant=grant)
        books = C["C"]["joined"](prefix, [signed])
        gaps, _, _ = C["C"]["past"](books, roster, opening["sink"])
        yield root, books, gaps
    # Native grants at both service traversals give these same bytes.
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    assert (
        sha256(raw).hexdigest()
        == "4888fcc08c4c15bccf663b687650ada6dff8acfe01835518340e5cbe57e85250"
    )


def transfer(orders, below, above):
    more = []
    for root, books, gaps in grants():
        x, y = (clock(books[h], PRICES[h]) for h in (7, 18))
        assert x[98] == (484 if root == 0 else 486) and y[56] == 346
        assert (1 if root == 0 else -1, 98, 56) in gaps
        assert convert(x[98], below, above) == (2768 if root == 0 else 2786)
        more.extend((x[i], s, y[j]) for s, i, j in gaps)
    assert len(more) == 300
    sharp(*limits(orders + more))
    # Keep the conversion fitted to the first 5367 orders fixed.
    f = {x: convert(x, below, above) for x, _, _ in more}
    extra = [(s * (8 * y - f[x]), s) for x, s, y in more]
    assert [(v, s) for v, s in extra if v <= 0] == [(0, 1)]
    assert min(v for v, s in extra if s < 0) == 18
    assert min(2 * v + s for v, s in extra) > 0  # shift of -1/16
    print("One tie at grant 0. Offset strictly between -1/8 and 0 fits all 5667.")


def check():
    orders = record()
    below, above = limits(orders)
    sharp(below, above)
    f = {t: convert(t, below, above) for t in sorted(set(below) | set(above))}
    for (x, u), (z, v) in zip(list(f.items()), list(f.items())[1:]):
        assert 2 * (z - x) <= v - u <= 18 * (z - x)
    gaps = [s * (8 * y - f[x]) for x, s, y in orders]
    assert min(gap for gap, (_, s, _) in zip(gaps, orders, strict=True) if s > 0) == 1
    assert min(gap for gap, (_, s, _) in zip(gaps, orders, strict=True) if s < 0) == 1
    transfer(orders, below, above)
    assert convert(1933, below, above) == 13081 and convert(1928, below, above) == 13071
    print(
        "Shared table passes", len(gaps), "comparisons, minimum margin", min(gaps), "/8"
    )
    print("Strict slope bounds 1/3 and 2. Infimum of distortion 6.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
