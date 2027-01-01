"""Decode by local book. Audit frequencies and the finite response on the full panel."""

from collections import Counter
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "plan.py"))
V = run_path(str(HERE.parent / "passive/chart.py"))
ports = V["ports"]
h, a = V["h"], V["a"]
account = V["check"]["account"]
SHA = "3e9bb54f265f6919dbc6971e56539745c9865b082cce78dfdd3613aef5108e86"


def coord(s):
    return account(s, a, 8, ports), account(s, h, 10, ports)


@cache
def both(s, drive):
    active = [0] * 7
    for i in (1, drive):
        active[i] += 1
    active[2] += s[6]
    active[4] += s[7]
    active[6] += s[8]
    hand = list(s[:6])
    paid = []
    for i in (2, 4, 6, 1, 3, 5):
        assert active[i] <= 3
        for _ in range(active[i]):
            u = ports[i][hand[i - 1]]
            if u > 0:
                active[u] += 1
            hand[i - 1] = (hand[i - 1] + 1) % 3
            paid.append((i, u))
        active[i] = 0
    return tuple(hand) + (active[2], active[4], active[6]), tuple(paid)


def orbit(s, drive):
    seen = {}
    while s not in seen:
        seen[s] = len(seen)
        s, _ = both(s, drive)
    return list(seen)[seen[s] :]


def cycles(pending):
    unique = {}
    for initial in product(range(3), repeat=9 if pending else 6):
        o = orbit(initial if pending else initial + (0,) * 3, 4)
        unique[min(o)] = o
    return unique.values()


def chan(o, d, pay):
    return tuple(int(pay in both(s, d)[1]) for s in o)


def period(x):
    assert sum(x) == 2
    return 2 if x[:2] == x[2:] else 4


def difference(left, right):
    assert sum(left) == sum(right) == 1
    return (right.index(1) - left.index(1)) % 4


def table():
    """After both sponsors pay in turn, record both phase differences and two return periods."""

    def classify(o):
        assert len(o) == 4 and len(set(map(coord, o))) == 1

        def bits(i, j):
            return chan(o, 4, (i, j))

        return (
            difference(bits(2, 1), bits(6, 1)),
            difference(bits(3, 4), bits(5, 4)),
            period(bits(1, 0)),
            period(bits(4, -1)),
        )

    for i in range(1, 7):
        for values, m in ((a, 8), (h, 10)):
            assert (3 * values[i] - sum(values[x] for x in ports[i])) % m == 0
    assert coord(V["starts"][0]) == (2, 6)
    clean = {}
    for o in cycles(False):
        k = coord(o[0])
        assert k not in clean
        clean[k] = classify(o)
    assert len(clean) == 80
    funded = clean.copy()
    changed = set()
    for o in cycles(True):
        k = coord(o[0])
        if classify(o) != clean[k]:
            assert k not in changed
            changed.add(k)
            funded[k] = classify(o)
    assert len(changed) == 8
    return clean, funded


def label(k, grants):
    u, v = k
    for target in grants:
        index = P["IDS"].index(target)
        u += a[index]
        v += h[index]
    return u % 8, v % 10


def forecast(plan, pair, chart):
    base = label((2, 6), plan)
    q = [label(base, pair * j) for j in range(5)]
    assert q[4] == base
    return base, [chart[k] for k in q + [label(base, (8,)), base]]


def intakes(book, pr, v):
    # Count work from the number of actual issues. Check sender identities separately.
    blocks = iter(groupby(book, lambda b: b >= 3))
    sponsor, left, right = [
        3 + P["slots"](pr)[v].index(u)
        for u in ((19, 21, 3) if v == 8 else (40, 38, 10))
    ]
    out = []
    for inc, records in blocks:
        if not inc:
            assert not out
            continue
        pending = tuple(records)
        assert pending.count(sponsor) == 1
        issue, jobs = next(blocks, (False, ()))
        assert not issue
        out.append((int(left in pending), int(right in pending), len(tuple(jobs))))
    assert len(out) == P["TURNS"]
    return out


def payer(book, first):
    # A turn is the worker's own three issues. It can get one reply before the next.
    pos = 0
    bits = []
    for j in range(P["TURNS"]):
        while book[pos] >= 3:
            assert not j
            pos += 1
        assert tuple(book[pos : pos + 3]) == tuple((first + i) % 3 for i in range(3))
        pos += 3
        hit = int(pos < len(book) and book[pos] >= 3)
        bits.append(hit)
        pos += hit
    assert pos == len(book)
    return bits


def read(pr, books):
    homes = [intakes(books[j], pr, v) for j, v in [(1, 8), (4, 23)]]
    payers = (payer(books[0], 0), payer(books[7], 1))
    result = []
    for block in range(7):
        t = block * 64 + 24
        phases = []
        for home in homes:
            left, right, cost = zip(*home[t : t + 20], strict=True)
            assert (
                left == left[:4] * 5 and right == right[:4] * 5 and cost == cost[:4] * 5
            )
            assert all(
                v == 1 + x + y for x, y, v in zip(left, right, cost, strict=True)
            )
            d = difference(left[:4], right[:4])
            wins = sum(x + y >= 4 for x, y in zip(cost[:16], cost[1:17], strict=True))
            assert wins == 4 * (2, 1, 0, 1)[d]
            phases.append(d)
        assert all(b[t : t + 20] == b[t : t + 4] * 5 for b in payers)
        result.append((*phases, *(period(b[t : t + 4]) for b in payers)))
    return result


def load():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    return json.loads(raw)


def trials(full=False):
    clean, funded = table()
    seen = set()
    good = Counter()
    misses = Counter()
    for pr, plan, pair, log, raw in load():
        pair = tuple(pair)
        id_ = (pr, tuple(plan), pair)
        assert id_ not in seen
        seen.add(id_)
        books = tuple(bytes.fromhex(x) for x in raw)
        obs = read(pr, books)
        assert P["triggers"](books, pr, pair) == log
        if full:
            assert P["simulate"](plan, pair, pr)[0] == books
        base, expected = forecast(plan, pair, funded)
        old = forecast(plan, pair, clean)[1]
        misses[pr] += sum(t[0] != e[0] for t, e in zip(obs, old, strict=True))
        assert obs == expected, (pr, plan, pair, base, obs, expected)
        x, y = base
        if x % 2 == 0 and y in (0, 6):
            step = (1, -1, 0)[P["COMMANDS"].index(pair)]
            d = (2 - x // 2) % 4
            assert [v[0] for v in obs[:5]] == [(d + i * step) % 4 for i in range(5)]
            assert obs[4] == obs[0] == obs[-1]
            if y == 6:
                assert obs[0][2] == (4, 2, 2, 4)[d]
                assert obs[0][3] == obs[5][2] == (4, 2, 4, 2)[d]
            else:
                assert obs[0][2] == (2, 2, 2, 4)[d]
            good[pr, y] += 1
    assert seen == set(product((False, True), P["plans"](), P["COMMANDS"]))
    assert all(
        misses[p] == 641 and good[p, 6] == 120 and good[p, 0] == 102 for p in (0, 1)
    )
    print(
        "From funded openings",
        len(seen),
        "designated",
        good,
        "clean-chart misses",
        misses,
    )


def clear(full=False):
    raw = decompress((HERE / "clear.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "7b665a94c0a5e6474cf772ce728560e44f021423378ebf6a6580a4e7c1a85066"
    )
    pair = (8, 23)
    seen = set()
    clean, funded = table()
    tally = Counter()
    errors = Counter()
    examples = {}
    for pr, opening, log, data in json.loads(raw):
        key = (pr, tuple(opening))
        assert key not in seen
        seen.add(key)
        books = tuple(bytes.fromhex(x) for x in data)
        assert P["triggers"](books, pr, pair) == log
        first = (0, *opening, 1)
        if full:
            assert P["simulate"]((), pair, pr, first)[0] == books
        obs = read(pr, books)
        norm = tuple(
            (u - v) % 3 for u, v in zip(opening, V["offsets"][1:], strict=True)
        ) + (0, 0, 0)
        k = coord(norm)
        expected = [clean[k]] + [funded[k]] * 4 + [funded[label(k, (8,))], funded[k]]
        if obs != expected:
            errors[k, tuple(obs), tuple(expected)] += 1
        for j in (0, 1, 2, 3):
            if obs[0][j] != obs[4][j]:
                tally[pr, j] += 1
                examples.setdefault((pr, j), (opening, obs, k))
    assert seen == set(product((False, True), product(range(3), repeat=6)))
    assert not errors and tally == {(pr, j): 27 for pr in (0, 1) for j in (0, 1)}
    print("From clear openings", len(seen), "phase switches", tally)
    return examples


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    trials("--full" in sys.argv)
    clear("--full" in sys.argv)
