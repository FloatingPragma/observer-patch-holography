"""Check the minimum by prefix enumeration, and verify the paid books separately."""

from collections import Counter, defaultdict
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ACQ = run_path(str(HERE / "acquire.py"))
LAB, Q = ACQ["LAB"], ACQ["Q"]
ORDERS_HASH = "d8fe014f6bfd332e43c54745450f953271f8918d996dba2cd69413a6a6bd33c9"


def deficit(x, y, p, q, r):
    return (
        p - 1 - x - r // 3,
        q - 1 - y - (r + 1) // 3,
        r - (p + 1 - x) // 3 - (q + 2) // 3,
    )


def minimum(x, y, p, q, r):
    a, b, w = deficit(x, y, p, q, r)
    cycle = (r > 0 and r % 3 == 0 and p % 3 == (2 + x) % 3 and p > 0 and a >= 0) or (
        r % 3 == 2 and q % 3 == 1 and b >= 0
    )
    return max(0, a) + max(0, b) + max(0, w) + int(cycle and w >= 0)


@cache
def frontier(x, y, p, q, r):
    """All undominated grant vectors over all interleavings, without a cycle test."""
    if p + q + r == 0:
        return ((0, 0, 0),)
    a, b, w = deficit(x, y, p, q, r)
    possible = set()
    for i, j, k in ((p - 1, q, r), (p, q - 1, r), (p, q, r - 1)):
        if min(i, j, k) >= 0:
            for s, t, u in frontier(x, y, i, j, k):
                possible.add((max(s, a), max(t, b), max(u, w)))
    return tuple(
        v
        for v in possible
        if not any(
            other != v and all(low <= high for low, high in zip(other, v, strict=True))
            for other in possible
        )
    )


def sweep():
    cross = []
    checked = 0
    for length in range(34):
        for p in range(length + 1):
            for q in range(length - p + 1):
                r = length - p - q
                bills = []
                for x, y in product(range(2), repeat=2):
                    fare = min(map(sum, frontier(x, y, p, q, r)))
                    assert fare == minimum(x, y, p, q, r)
                    bills.append(fare)
                checked += 1
                if bills[0] + bills[3] != bills[1] + bills[2]:
                    cross.append((p, q, r, bills))
    assert cross == [(20, 4, 8, [17, 17, 17, 16])]
    print("Workloads through 33 payments", checked, "unequal pair sums", cross)


def recover(chart, words, initial, roles, x, y):
    local = {}
    for w in roles:
        n, d = initial[w]
        n -= 1
        for z in words[w]:
            assert z < 6
            if z < 3:
                assert z == d and n >= 1
                n -= 1
                d = (d + 1) % 3
            else:
                n += 1
        local[w] = n, d
    a, b, w = roles
    assert [v[0] for v in local.values()] == [1 + x, 1 + y, 0]
    for v, route in (
        (a, (None, w, None) if x == 0 else (None, None, w)),
        (b, (w, None, None)),
        (w, (None, b, a)),
    ):
        d = local[v][1]
        dest = [chart[v][0][(d + j) % 3] for j in range(3)]
        assert tuple(z if z in roles else None for z in dest) == route
    return local


def companion(chart, words, books, reader, k):
    """Read at the kth primary intake, with its closing issue on the free copy."""
    u, neighbor, primary, _ = reader
    answers = []
    for incoming, group in groupby(words[u], lambda b: b % 8 >= 3):
        if incoming:
            contacts = [chart[u][1][b % 8 - 3] for b in group]
            if primary in contacts:
                answers.append(int(neighbor in contacts))
    assert len(answers) == k and primary in contacts
    assert words[u][-1] % 8 >= 3 and books[u][len(words[u])] % 8 < 3
    return answers[-1]


def review(chart, words, roles, local, p, sample):
    ledger = local.copy()
    a, b, w = roles
    log, changes = sample
    entries = iter(log)
    fresh = defaultdict(bytes)
    paid = Counter()
    grants = Counter()

    def offer(v):
        n, d = ledger[v]
        assert next(entries) == [v, 0, 8 if n == 0 else 0]
        if n == 0:
            return False
        u = chart[v][0][d]
        slot = 3 + chart[u][1].index(v)
        assert (words[v] + fresh[v]).count(d) == (words[u] + fresh[u]).count(slot)
        fresh[v] += bytes([d])
        fresh[u] += bytes([slot])
        paid[v] += 1
        ledger[v] = n - 1, (d + 1) % 3
        if u in ledger:
            spare, door = ledger[u]
            ledger[u] = spare + 1, door
        return True

    def buy(v):
        if not offer(v):
            assert next(entries) == [v, 1, 0]
            grants[v] += 1
            ledger[v] = 1, ledger[v][1]
            assert offer(v)

    for worker, count in ((a, p - 2), (b, 1), (w, 6), (a, 2), (b, 2), (w, 1)):
        for _ in range(count):
            buy(worker)
    finished = offer(w)
    buy(b)
    if not finished:
        assert offer(w)
    assert next(entries, None) is None and paid == {a: p, b: 4, w: 8}
    assert {str(v): page.hex() for v, page in fresh.items()} == changes
    return tuple(grants[v] for v in roles)


def check():
    raw = decompress(ACQ["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == ORDERS_HASH
    trials = iter(json.loads(raw))
    originals = ACQ["originals"]()
    free = Q["load"]()
    layouts = {level: Q["LAB"]["layout"](level) for level in (202, 5)}
    assert [r[:3] for r in originals] == [
        [n, d, "".join(m)]
        for n in (202, 5)
        for d in (0, 1)
        for m in product("fo", repeat=3)
    ]
    results = Counter()
    for level, rev, setting, start, marks in originals:
        _, readers, circuits, chart, _ = layouts[level]
        keys = sorted(chart)
        initial = dict(zip(keys, start, strict=True))
        books, _ = Q["validate_release"](
            chart, circuits, setting, free[f"{level}/{rev}"][setting]
        )
        u, _, primary, _ = readers[1]
        slot = 3 + chart[u][1].index(primary)
        assert len(marks) == Q["LAB"]["COUNT"][level]
        buyers = LAB["appointments"](readers, circuits)
        assert all(not set(chart[v][0]).intersection(buyers[1]) for v in buyers[0])
        previous = None
        for k, (lengths, _) in enumerate(marks, 1):
            words = {v: books[v][:j] for v, j in zip(keys, lengths, strict=True)}
            assert [len(w) for w in words.values()] == lengths
            assert sum(z % 8 == slot for z in words[u]) == k
            assert words[u][-1] % 8 >= 3 and books[u][len(words[u])] % 8 < 3
            bits = [companion(chart, words, books, reader, k) for reader in readers]
            assert bits == [int(c == ("o" if k % 2 else "f")) for c in setting]
            payment = []
            for j, group in enumerate(buyers):
                *key, samples = next(trials)
                assert key == [level, rev, setting, k, j]
                x, y = bits[j : j + 2]
                local = recover(chart, words, initial, group, x, y)
                for p, sample in zip(ACQ["LOADS"], samples, strict=True):
                    paid = review(chart, words, group, local, p, sample)
                    assert paid in frontier(x, y, p, 4, 8)
                    assert (
                        sum(paid)
                        == minimum(x, y, p, 4, 8)
                        == {19: 17 - x - y, 20: 17 - x * y, 21: 18 - x}[p]
                    )
                    results[level, p, x, y] += 1
                    if p == 20:
                        payment.append(sum(paid))
            if previous is not None:
                for j, (old, new) in enumerate(zip(previous, payment, strict=True)):
                    assert old + new == 33 + int(bits[j] != bits[j + 1])
            previous = payment
    assert next(trials, None) is None
    assert results == {
        (n, p, x, y): count
        for n, count in ((202, 48), (5, 32))
        for p in ACQ["LOADS"]
        for x, y in product(range(2), repeat=2)
    }
    print("Native orders at the minimum", sum(results.values()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    sweep()
    check()
