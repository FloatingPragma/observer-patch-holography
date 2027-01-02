"""Infer the response before consulting a solitary departure."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE.parent / "headline.py"))
N = 38
U = range(N)
ARMS = ((4,), (2, 2), (3,), (3, 1))


def invoices():
    trials = {}
    for file, digest, policies in (
        (
            "books.json.gz",
            "9799c36c2f01d87a73b0bb3c3c124c8125f2501855c47601180fb22bfbb31f61",
            (0, 1),
        ),
        (
            "hand.json.gz",
            "4068d4c5b515fbc96f92f50b72a6e81d3888fd7b9cae0da57e8c2b55e441a226",
            (2,),
        ),
    ):
        data = decompress((HERE / file).read_bytes())
        assert sha256(data).hexdigest() == digest
        design = product((False, True), U, range(3), policies, ARMS)
        for key, (f, u, d, c, g, pages) in zip(design, json.loads(data), strict=True):
            assert key == (f, u, d, c, tuple(g))
            trials[key] = {int(v): bytes.fromhex(s) for v, s in pages.items()}
    return trials


def target(trials):
    # Differencing the two sets of peer receipts between 3 and 3+1
    # identifies the third door. Nothing here reads the old wiring.
    contacts = {}
    for flip, u, d in product((False, True), U, range(3)):
        a, b, c, e = [trials[flip, u, d, 0, arm] for arm in ARMS]
        assert a == b == e and a[u][:2] == c[u] and len(a[u]) == 3 and len(c[u]) == 2
        assert all(a.get(v) == w for v, w in c.items() if v != u)
        added = set(a) - set(c)
        assert len(added) <= 1
        v = next(iter(added), N)
        assert contacts.setdefault((u, (d + 2) % 3), v) == v
    doors = [[contacts[u, d] for d in range(3)] for u in U]
    assert all(len(set(out)) == 3 and u not in out for u, out in enumerate(doors))
    assert sum(N in out for out in doors) == 6
    priority = [sorted(v for v in out if v != N) for out in doors]
    assert all(u in priority[v] for u in U for v in priority[u])
    return doors, priority


def check(trials, doors, priority):
    wrong = Counter()
    for (flip, u, d, mode, arm), pages in trials.items():
        paid, heard = Counter(), Counter()
        for w, page in pages.items():
            assert w in U and page
            slots = priority[w][::-1] if flip else priority[w]
            for k in page:
                op = k % 8
                if op < 3:
                    v = doors[w][op]
                    if v != N:
                        paid[w, v, k // 8] += 1
                else:
                    assert op < 3 + len(slots)
                    heard[slots[op - 3], w, k // 8] += 1
        assert paid == heard
        out = [k % 8 for k in pages[u] if k % 8 < 3]
        assert out == [(d + j) % 3 for j in range(len(out))]
        changed = (
            arm in ((2, 2), (3, 1))
            and mode == 1
            or arm == (3, 1)
            and mode == 2
            and d == 1
        )
        if changed:
            assert len(out) == 4
            assert all(k % 8 < 3 for k in pages[u][:4])
            wrong[mode, arm] += 1
        else:
            assert pages == trials[flip, u, d, 0, arm]
            assert all(x % 8 < 3 for x in pages[u])
            assert all(
                len(p) == 1 and p[0] % 8 >= 3 for v, p in pages.items() if u != v
            )
            assert len(out) == (2 if arm == (3,) else 3)
    assert wrong == {(1, (2, 2)): 228, (1, (3, 1)): 228, (2, (3, 1)): 76}
    print(
        "Native panels including controls and repeats",
        len(trials),
        "control failures",
        wrong,
    )


def isolated(rule, hand, grants):
    stock = total = 0
    for g in grants:
        stock += g
        while m := rule[hand][stock]:
            assert m <= stock
            stock -= m
            total += m
            hand = (hand + m) % 3
    return total


def force():
    # Independently check the finite implications. Allow different hand
    # policies, spend the last unit, idle at 2 or pay several units at 3.
    def policies(n):
        return product(*(range(min(k, 3) + 1) for k in range(n + 1)))

    balance = [
        t
        for t in policies(4)
        if t[2] > 0 and all(isolated([t] * 3, 0, g) == 3 for g in ARMS[:2])
    ]
    assert balance and {(t[1], t[2]) for t in balance} == {(0, 1)}
    by_hand = [
        rule
        for rule in product(policies(3), repeat=3)
        if all(
            isolated(rule, d, g) == k
            for d in range(3)
            for g, k in (((3,), 2), ((3, 1), 3))
        )
    ]
    assert by_hand and {t[1:3] for rule in by_hand for t in rule} == {(0, 1)}
    print(
        "Compatible rules through stock 4 (balance), 3 (hand)",
        len(balance),
        len(by_hand),
    )


def journeys(doors, priority):
    raw = H["read"](
        "arrival/books.json.gz",
        "fcc5b232301ad7cf4b86bbcc6f33ee2ad089d4d7f54be82483309b15abbd6ac7",
    )
    opening = raw["opening"]
    assert len(opening) == N
    # Use all the opening debits for the hand, no visit decomposition.
    # Positivity at two is an optional input to the weaker first test only.
    hands = []
    active = set()
    for u, rows in enumerate(opening):
        n, d = rows[0]["stock"], rows[0]["hand"]
        for j, r in enumerate(rows[1:], 1):
            if r["kind"] == "credit":
                n += 1
                continue
            assert r["kind"] == "debit" and r["contact"][1] == d
            if n == 2 and rows[j - 1]["kind"] == "credit":
                active.add(u)
            n -= 1
            d = (d + 1) % 3
        assert n == 1
        hands.append(d)
    assert active == set(U)
    routes = []
    for launch in U:
        v = launch
        ready = hands.copy()
        route = [v]
        while v != N:
            assert len(route) < 10000
            out = doors[v][ready[v]]
            ready[v] = (ready[v] + 1) % 3
            route.append(out)
            v = out
        routes.append(route)
    # Reveal only after all the predictions are fixed.
    for route, (books, _, _) in zip(routes, raw["flights"], strict=True):
        words = [bytes.fromhex(books[str(u)]) for u in U]
        assert H["positions"](words, route[0], doors, priority) == route
    lengths = [len(route) - 1 for route in routes]
    assert (sum(lengths), min(lengths), max(lengths)) == (1879, 13, 81)
    print("Solitary journeys", len(lengths), "payments", sum(lengths))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    trials = invoices()
    doors, priority = target(trials)
    check(trials, doors, priority)
    force()
    journeys(doors, priority)
