"""Read bilateral tickets and prices, then cancel arbitrary directed currents exactly."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
prior = run_path(str(HERE.parent / "read.py"))
earlier, q = prior["EARLIER"], prior["WEIGHT"]
contacts, ball, panel, offsets = (
    earlier[k] for k in ("contacts", "ball", "panel", "B")
)
HOMES = (33360944, 32674410, 32674382, 32674326, 32676866, 32676882)


def audit(case, roster, length, gap=None):
    """Recover the measured guide without consulting the planned path."""
    traffic, credits, debits = Counter(), Counter(), Counter()
    cold = panel(case["cold"], roster, traffic, credits)
    (source,) = case["grants"]
    assert source in cold
    assert gap is None or gap in cold
    assert all(n == int(u != gap) for u, (n, _) in cold.items())
    stock = Counter({u: n for u, (n, _) in cold.items()})
    stock[source] += 1
    route = [source]
    ledger = Counter({source: q.get(source, 0)})
    prices = []

    def observe(data):
        readings = panel(data, roster, traffic, credits)
        assert cold.keys() == readings.keys()
        changes = {}
        for u, (balance, hand) in readings.items():
            n, h = cold[u]
            assert balance == stock[u] and hand == (h + debits[u]) % 3
            offset = offsets.get(u, (0, 0, 0))
            value = (q.get(u, 0) * (balance - n) + offset[hand] - offset[h]) % 3
            if value:
                changes[u] = value
        assert changes == {j: n % 3 for j, n in ledger.items() if n % 3}
        assert changes.keys() <= ball(route[-1], 4)
        assert sum(changes.values()) % 3 == q.get(source, 0) % 3
        prices.append(readings[source])
        return {u for u, n in stock.items() if n > 1}

    assert observe(case["admission"]) == {source}
    assert len(case["cuts"]) >= length
    for index, cut in enumerate(case["cuts"][:length], 1):
        sent, got = [], []
        for key, raw in cut["entries"].items():
            u = int(key)
            assert u in cold
            doors, payers = roster[key]
            (word,) = bytes.fromhex(raw)
            assert word < 6
            if word < 3:
                assert word == (cold[u][1] + debits[u]) % 3
                sent.append((u, doors[word]))
                debits[u] += 1
            else:
                got.append((payers[word - 3], u))
                credits[u] += 1
        assert sent == got
        ((u, v),) = sent
        assert u == route[-1] and stock[u] == 2
        route.append(v)
        traffic[u, v] += 1
        stock[u] -= 1
        stock[v] += 1
        ledger[u] -= q.get(v, 0)
        ledger[v] += q.get(v, 0)
        assert observe(cut["panel"]) == (set() if v == gap else {v})
        if v == gap:
            assert index == length == len(case["cuts"])
    if gap is None:
        (word,) = bytes.fromhex(case["cuts"][length]["entries"][str(route[-1])])
        assert word == (cold[route[-1]][1] + debits[route[-1]]) % 3
    return route, prices


def row(path, station, include_admission):
    result = Counter()
    if include_admission and path[0] == station:
        result[()] = q.get(station, 0)
    for u, v in zip(path, path[1:]):
        if u == station:
            result[u, v] -= 1
        if v == station:
            result[u, v] += 1
    return result


def rank(rows):
    pivots = {}
    for raw in rows:
        r = {k: Fraction(n) for k, n in raw.items() if k and n}
        while r:
            k = min(r)
            if k not in pivots:
                pivots[k] = {a: n / r[k] for a, n in r.items()}
                break
            scale = r[k]
            for a, n in pivots[k].items():
                r[a] = r.get(a, 0) - scale * n
                if not r[a]:
                    del r[a]
    return len(pivots)


def signed_sum(terms):
    total = Counter()
    for sign, r in terms:
        assert abs(sign) == 1
        for k, n in r.items():
            total[k] += sign * n
    return {k: n for k, n in total.items() if n}


def roster_for(archive):
    roster = archive["roster"]
    for k, (doors, payers) in roster.items():
        assert tuple(doors) == tuple(contacts(int(k)))
        assert payers == sorted(
            (u for u in doors if earlier["working"](u)), reverse=archive["reverse"]
        )
    return roster


def check(archive, guides):
    roster = roster_for(archive)
    terms = []
    for spec, case in zip(guides, archive["flights"], strict=True):
        p, _ = audit(case, roster, len(spec["guide"]) - 1)
        assert p == spec["guide"]
        j = spec["station"]
        assert j in ball(p[-2], 4) - ball(p[-1], 4) and j in p
        terms.append((spec["sign"], row(p, j, True)))
    assert len(terms) == 28
    turns = {}
    assert len(archive["turns"]) == 18
    for u in HOMES:
        neighbours = contacts(u)
        assert all(v not in q for v in neighbours)
        for h in range(3):
            run, broken = archive["turns"][f"{u}/{h}"]
            p, prices = audit(run, roster, 6)
            assert p[::2] == [u] * 4
            assert p[1::2] == [neighbours[(h + i) % 3] for i in range(3)]
            assert prices == [(2 - i % 2, (h + (i + 1) // 2) % 3) for i in range(7)]
            assert prices[0] == prices[6] and prices[0] not in prices[1:6]
            short, control = audit(broken, roster, 5, p[-2])
            assert short == p[:6] and control == prices[:6]
            balance = row(p, u, False)
            assert turns.setdefault(u, balance) == balance
    full = terms[:23] + [(q[u], turns[u]) for u in HOMES[:4]]
    assert signed_sum(full) == {(): -6}
    rows = [r for _, r in full]
    assert len({k for r in rows for k in r if k}) == 47
    assert rank(rows) == 26
    assert sum(bool(r[()]) for r in rows) == 6
    # The smaller comparison keeps the three exceptional directed amounts explicit.
    a, b = HOMES[-2:]
    d, u, v = 32676894, 32676889, 32676893
    small = terms[23:] + [(-1, turns[a]), (-1, turns[b])]
    assert signed_sum(small) == {(): 3, (d, 32676891): 1, (a, u): -1, (b, v): -1}
    assert [q[k] for k in (a, b, d)] == [1, 1, -1]
    assert all(k not in q for k in (u, v, 32676891))
    # All neutral receipts carry zero in the bounded integer specialization.
    from itertools import product

    candidates = set()
    edges = sorted({k for _, r in small for k in r if k and k[1] in q})
    for factors in product((1, -2), repeat=len(edges)):
        values = {k: f * q[k[1]] for k, f in zip(edges, factors)}
        values[()] = 1
        balances = [sum(n * values.get(k, 0) for k, n in r.items()) for _, r in small]
        if not any(balances[:5]):
            candidates.add(tuple(balances[5:]))
    assert candidates == {(-3, 0), (0, -3)}
    return full, small


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    guides = json.loads((HERE / "guides.json").read_text())
    books = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert [b["reverse"] for b in books] == [False, True]
    assert check(books[0], guides) == check(books[1], guides)
    print(
        "23 exterior balances and four returns. All 47 directed amounts cancel, leaving -6."
    )
    print(
        "Rank 26. Sharp common error 2/9. With exact exteriors one return changes by at least 3/2."
    )
    print(
        "At bounded integer magnitude two, the last two returns give (-3,0) or (0,-3)."
    )
