"""Predict Y's signed future and conditional table from X's receipts."""

from bisect import bisect_left
from collections import Counter, defaultdict
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
THREE = HERE.parents[2] / "experiments/tidal_shape/reply_area/three"
ORBITS = run_path(str(THREE / "orbits.py"))
R = run_path(str(THREE / "read.py"))
X, Y = 0, 3
N = 865


def pay(d, slots, last, sources):
    """One extra unit at a time, writing the local received and issued sides."""
    words = [bytearray() for _ in d]
    hand = list(last)
    for u in sources:
        while u != -1:
            t = hand[u] = (hand[u] + 1) % 3
            words[u].append(t)
            v = d[u][t]
            if v != -1:
                words[v].append(slots[v][u])
            u = v
    return tuple(hand), list(map(bytes, words))


def distribution(tour, d, centre):
    peers = R["CENTRES"][centre]
    rows = Counter()
    joint = Counter()
    for s in tour:
        key = tuple(s[i] for i in peers)
        rows[key] += 1
        joint[key, d[centre][s[centre]]] += 1
    # Exact exp(N times conditional entropy). No floating-point comparison.
    h = Fraction(prod(k**k for k in rows.values()), prod(k**k for k in joint.values()))
    cond = tuple(sorted((k, Fraction(n, rows[k[0]])) for k, n in joint.items()))
    return tuple(sorted(rows.items())), tuple(sorted(joint.items())), cond, h


def readings(tour, d):
    xs, x, _, hx = distribution(tour, d, X)
    _, y, cond, hy = distribution(tour, d, Y)
    marks = [d[Y][s[Y]] == X for s in tour]
    bit = sum(a and b for a, b in zip(marks, marks[1:] + marks[:1], strict=True)) % 2
    assert hx != hy
    return xs, x, y, cond, bit, hy > hx


def forecasts(d, slots, words, n, wrap):
    """The first X payment to Y after n complete receipt and issue pairs."""
    x, y = words[X], words[Y]
    target = d[X].index(Y)
    sends = [i for i, v in enumerate(x[1::2]) if v == target]
    receipts = [i for i, v in enumerate(y[::2]) if v == slots[Y][X]]
    assert len(sends) == len(receipts) == (161 if wrap else 483)
    bits = bytes(v == slots[X][1] for v in x[::2])
    if wrap:
        x, y, bits = x * 3, y * 3, bits * 3
    for k in range(483):
        end = k + n
        turn, step = divmod(end, 483) if wrap else (0, end)
        j = bisect_left(sends, step)
        if wrap and j == len(sends):
            turn += 1
            j = 0
        wait = turn * 483 + sends[j] - end
        pos = turn * 216 + receipts[j]
        line = y[2 * pos : 2 * (pos + 216)]
        assert 0 <= wait < 3 and len(line) == 432
        yield bits[k:end], (wait, line)


def catalogue(d, slots):
    """Construct the prediction from the contact map before reading any trial."""
    left = ORBITS["openings"](d)
    assert len(left) == 108990
    # Just before a grant that pays X, 1's last door is the collector
    # door preceding its X door. This is a copy of the grounded graph.
    preceding = (d[1].index(X) - 1) % 3
    assert d[1][preceding] == -1 and d[1][(preceding + 2) % 3] == -1
    grounded = [[-1 if v == 1 else v for v in row] for row in d]
    cuts = {s for s in left if s[1] == preceding}
    assert len(cuts) == 43092
    result = []
    for start in sorted(left):
        if start not in left:
            continue
        state = start
        tour = []
        for _ in range(N):
            left.remove(state)
            tour.append(state)
            state = pay(d, slots, state, [1])[0]
        incoming = [s for s in tour if s[1] == preceding]
        assert len(incoming) == 342
        for a, b in zip(incoming, incoming[1:] + incoming[:1], strict=True):
            cuts.remove(a)
            assert pay(grounded, slots, a, [X])[0] == b
        end, words = pay(d, slots, start, [1] * N)
        assert end == state == start
        assert len(words[X]) == 966 and len(words[Y]) == 432
        result.append((readings(tour, d), words))
    assert not left and not cuts and len(result) == 126
    return result


def rules(level, d, slots):
    result = catalogue(d, slots)
    marg = defaultdict(set)
    full = defaultdict(set)
    joint = {}
    ranks = {}
    codes = {}
    ids = {}
    for (xs, x, y, cond, bit, up), words in result:
        marg[xs].add(y)
        full[x].add(y)
        assert joint.setdefault((xs, bit), y) == y
        assert ranks.setdefault(xs, up) == up
        assert codes.setdefault(y, cond) == cond
        ids.setdefault(xs, len(ids))
    assert len(codes) == len(set(codes.values())) == 56
    assert len(joint) == 84
    assert Counter(map(len, marg.values())) == Counter({1: 78, 2: 3})
    assert Counter(map(len, full.values())) == Counter({1: 78, 2: 3})
    assert sum(meta[-1] for meta, _ in result) == {2: 12, 202: 25}[level]
    rules = {156: {}, 123: {}}
    for n, db in rules.items():
        for (xs, _, y, _, _, _), words in result:
            tag = ids[xs] if n == 123 else None
            for key, line in forecasts(d, slots, words, n, True):
                answer = (codes[y], line)
                assert db.setdefault((tag, key), answer) == answer
        assert len(db) == {156: 27048, 123: 40572}[n]
    print(
        level,
        len(marg),
        "X histograms,",
        len(codes),
        "Y tables. Window counts",
        *[len(db) for db in rules.values()],
    )
    return joint, ranks, codes, ids, rules


def replay(d, slots, start, sources, raw):
    """Match issues to receipts by directed ordinal. Return reports before each grant."""
    it = [iter(w) for w in raw]
    last = list(start)
    tour = []
    for u in sources:
        tour.append(tuple(last))
        while u != -1:
            t = next(it[u])
            assert t == (last[u] + 1) % 3
            last[u] = t
            v = d[u][t]
            if v != -1:
                assert next(it[v]) == slots[v][u]
            u = v
    assert all(next(i, None) is None for i in it)
    return tuple(last), tour


def transfer(level, d, slots, lookup):
    # Original inlet at 7 is a different protocol. The test cases feed 1.
    counts = Counter()
    for name in ("moved", "phase", "books"):
        rows = json.loads(decompress((THREE / (name + ".json.gz")).read_bytes()))
        for r in rows:
            if r["level"] != level or r["kind"] != "long":
                continue
            source = 7 if name == "books" else 1
            doors, actual = R["contacts"](r, source)
            assert [[v if v < 12 else -1 for v in z] for z in doors[:12]] == d
            start = 100 if source == 7 else 500
            x = bytes.fromhex(r["words"][X])
            at = [i for i, v in enumerate(x) if v >= 3]
            cut = at[start + 155] + 2
            window = x[at[start] : cut]
            assert len(window) == 312 and all(w < 3 for w in window[1::2])
            bits = bytes(w == actual[X][1] for w in window[::2])
            if (None, bits) not in lookup:
                counts[name, "absent"] += 1
                continue
            _, (wait, line) = lookup[None, bits]
            target = doors[X].index(Y)
            sent = x.index(target, cut)
            assert sent == cut + 2 * wait + 1
            j = x[:sent].count(target)
            y = bytes.fromhex(r["words"][Y])
            labels = {v: slots[Y][u] for u, v in actual[Y].items()}
            receipts = [i for i, v in enumerate(y) if v == actual[Y][X]]
            at_y = receipts[j]
            observed = bytes(labels.get(c, c) for c in y[at_y : at_y + 432])
            assert observed == line
            shifted = receipts[j + 1]
            shift = bytes(labels.get(c, c) for c in y[shifted : shifted + 432])
            if len(shift) == 432:
                counts[name, "shift" if shift != line else "same"] += 1
            counts[name, "pass"] += 1
    assert counts == {
        ("phase", "pass"): 28,
        ("phase", "shift"): 28,
        ("moved", "pass"): 2,
        ("moved", "shift"): 2,
        ("books", "absent"): 2,
    }
    print("Transfer", level, counts, flush=True)


def trial(level, base, rows):
    doors, slots = R["contacts"](base)
    d = [[v if v < 12 else -1 for v in row] for row in doors]
    initial = tuple(
        next(v for v in reversed(bytes.fromhex(w)) if v < 3) for w in base["words"]
    )
    joint, ranks, codes, ids, db = rules(level, d, slots)
    transfer(level, d, slots, db[156])
    seen = set()
    short = {155: {}, 122: {}}
    fails = {}
    matches = 0
    for j, a, b in product(range(14), range(3), range(3)):
        primer, *runs = rows[level, j, a, b]
        start, _ = replay(
            d,
            slots,
            initial,
            [7] * j + [4] * a + [10] * b,
            list(map(bytes.fromhex, primer)),
        )
        words = list(map(bytes.fromhex, runs[0]))
        end, tour = replay(d, slots, start, [1] * N, words)
        assert end == start and len(set(tour)) == N and not seen.intersection(tour)
        seen.update(tour)
        assert len(runs) == 4 and runs[0] == runs[1] == runs[2] == runs[3]
        continuous = [
            b"".join(bytes.fromhex(x) for x in row)
            for row in zip(*runs[1:], strict=True)
        ]
        xs, _, y, cond, bit, up = readings(tour, d)
        assert joint[xs, bit] == y and ranks[xs] == up and codes[y] == cond
        for n in db:
            tag = ids[xs] if n == 123 else None
            for bits, line in forecasts(d, slots, continuous, n, False):
                assert db[n][tag, bits] == (cond, line)
                matches += 1
            if n - 1 in fails:
                continue
            for k, (bits, line) in enumerate(
                forecasts(d, slots, continuous, n - 1, False)
            ):
                signed = continuous[X][2 * k : 2 * (k + n - 1)]
                key = tag, signed
                if n == 156:
                    key = key, k, continuous[X][: 2 * k].count(d[X].index(Y))
                old = short[n - 1].setdefault(key, ((j, a, b, k), cond, line[1]))
                if old[1] != cond and old[2] != line[1]:
                    p, q = dict(old[1]), dict(cond)
                    cell = next(
                        key
                        for key in sorted(set(p) | set(q))
                        if p.get(key, 0) != q.get(key, 0)
                    )
                    first = next(
                        i
                        for i, (s, t) in enumerate(zip(old[2], line[1], strict=True))
                        if s != t
                    )
                    assert first == 1
                    fails[n - 1] = (
                        old[0],
                        (j, a, b, k),
                        cell,
                        str(p.get(cell, 0)),
                        str(q.get(cell, 0)),
                        first,
                        old[2][first],
                        line[1][first],
                    )
                    break
    assert len(seen) == 108990 and len(fails) == 2 and matches == 2 * 483 * 126
    print(level, matches, "forecasts confirmed. Shorter counterexamples", fails)


def main():
    books = (THREE / "books.json.gz").read_bytes()
    assert (
        sha256(books).hexdigest()
        == "4645899efee68908c465c866411e183e7ccc843b5b8af90556201440b6e9986d"
    )
    baseline = json.loads(decompress(books))
    data = decompress((HERE / "four_cycles.gz").read_bytes())
    assert (
        sha256(data).hexdigest()
        == "2ec18911ea03ee5f65a0322fa38a65bc95ee36dbc84ec91b715b34c7fde8efcc"
    )
    raw = json.loads(data)
    rows = {tuple(w[:4]): w[4:] for w in raw}
    assert len(rows) == len(raw) == 252
    for level in (2, 202):
        base = next(
            r
            for r in baseline
            if r["kind"] == "work" and r["level"] == level and not r["priority"]
        )
        trial(level, base, rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
