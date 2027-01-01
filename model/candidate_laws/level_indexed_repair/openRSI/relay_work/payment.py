"""Predict the cost at receipt 71 using sixteen early local issue counts."""

from collections import Counter, defaultdict
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "three.py"))
R, M, D, P, IDS = (T[k] for k in ("R", "M", "D", "P", "IDS"))
NEAR = dict(zip(IDS, P["NEAR"], strict=True))
SHA = "4a0ef0495d42d1054fe949da25ae81558bfc4b764bafa0b42883535a5aaaec26"
AMOUNTS = (1, 5, 9)
PICKS = ((1, 2, 3), (), (3, 4), (), (3, 4, 5, 8), (1,), (2, 3, 6), (3, 4, 5))
USE = tuple(8*j+t-1 for j, row in enumerate(PICKS) for t in row)
SLOTS = M["slots"](D)


def roles(pair):
    h, n, l, c, q, f = D["outside"](pair)
    return h, n, *pair, l, f, c, q


def counts(word):
    return tuple(j-i for i, j in enumerate(k for k, v in enumerate(word) if v >= 3))


def early(pair, raw):
    words = dict(zip(IDS, map(bytes.fromhex, raw), strict=True))
    flat = tuple(x for u in roles(pair) for x in counts(words[u])[:8])
    assert len(flat) == 64
    return flat


def read(flat):
    return tuple(flat[k] for k in USE)


def project(key, amount, short=False):
    pair, doors, first, prep = key
    order = roles(pair)
    h, _, _, w, _, f, _, _ = order
    stock = {u: int(u not in pair or u == pair[prep-1]) for u in IDS}
    stock[h] += 600
    stock[f] += 357 - short
    hand = dict(zip(IDS, doors, strict=True))
    words = {u: bytearray() for u in IDS}
    issued, ticks, flags = Counter(), Counter(), Counter()
    masks = {(u, t): 1 << (8*j+t-1) for j, u in enumerate(order) for t in range(1, 9)}
    path, at, boundary, refill = None, None, None, None

    def books():
        return [words[u].hex() for u in IDS]

    def pay(u):
        assert stock[u] > 1
        d = hand[u]
        hand[u] = (d + 1) % 3
        words[u].append(d)
        issued[u] += 1
        stock[u] -= 1
        return NEAR[u][d]

    def credit(u, v):
        words[v].append(3 + SLOTS[v].index(u))
        stock[v] += 1
        ticks[v] += 1
        flags[v] |= flags[u] | masks.get((v, ticks[v]), 0)

    def summary():
        # Complete sponsor triples erase the effect of the sponsor door
        # on counts. Other cyclic lists must agree starting at the next door.
        def future(u):
            d = hand[u]
            return tuple(order.index(v) if v != 42 else 8 for v in NEAR[u][d:]+NEAR[u][:d])
        return (tuple(stock[u] for u in order),
                tuple(future(u) for u in order if u not in (h, f)),
                issued[h], issued[f], ticks[h], ticks[f], ticks[w])

    # The second sponsor cannot act or be paid in the lead service.
    for step in range(320):
        due = defaultdict(list)
        for u in IDS:
            if (u - first - step) % 2:
                continue
            n = min(3, max(0, stock[u]-1))
            if u in (h, f) and n != 3:
                assert short and u == f and issued[f] == 423 and ticks[f] == 69 and n == 2
            for _ in range(n):
                v = pay(u)
                if v != 42:
                    assert (v-u) % 2
                    due[v].append(u)
        for v, row in due.items():
            for u in sorted(row, key=SLOTS[v].index):
                credit(u, v)
                if v == w and path is None and flags[w] == (1 << 64)-1:
                    path = ticks[w]
        if at is None and ticks[w] >= 51:
            assert path is not None and (first + step - h) % 2 == 0
            boundary = summary()
            at = len(words[w])
            stock[w] += amount
        if ticks[f] == 70 and refill is None:
            assert at is not None
            if short:
                assert issued[f] == 425
                return [at, issued[f], books()]
            refill = issued[f] - 408
            assert refill in range(0, 19, 3)
            stock[f] += refill
            assert stock[f] == 20
        if ticks[f] == 71:
            break
    assert ticks[f] == 71 and refill is not None
    prices = []
    for _ in range(15):
        prices.append(int(stock[f] == 1))
        stock[f] += prices[-1]
        v = pay(f)
        if v != 42:
            credit(f, v)
    return boundary, path, [at, refill, prices, books()]

def minimal(observed, use=USE):
    # A fixed set must hit every difference between opposite price vectors.
    masks = set()
    for (a, u), (b, v) in combinations(observed.items(), 2):
        if u != v:
            masks.add(sum(1 << i for i, (r, s) in enumerate(zip(a, b)) if r != s))
    assert 0 not in masks
    core = []
    for mask in sorted(masks, key=int.bit_count):
        if not any(mask & m == m for m in core):
            core.append(mask)
    if use == USE:
        assert len(masks) == 42122 and len(core) == 537
    chosen = sum(1 << i for i in use)
    assert chosen.bit_count() == len(use) and all(m & chosen for m in masks)
    hits = [sum(1 << j for j, m in enumerate(core) if m >> i & 1) for i in range(64)]

    @cache
    def possible(left, k):
        if not left:
            return True
        if k == 0:
            return False
        choices = core[(left & -left).bit_length()-1]
        while choices:
            bit = choices & -choices
            if possible(left & ~hits[bit.bit_length()-1], k-1):
                return True
            choices -= bit
        return False

    all_rows = (1 << len(core))-1
    assert not possible(all_rows, len(use)-1)
    possible.cache_clear()
    if use != USE:
        return
    # Even all eight readings at any five sites fail.
    for group in combinations(range(8), 5):
        take = sum(255 << (8*i) for i in group)
        assert any(not m & take for m in core)


def train():
    lookup = {}
    keys = set()
    for name in ("source", "others"):
        for pr, pair, hands, first, prep, m, _, raw, _, _ in R["load"](name):
            if m != 48 or pr or pair != [21, 38]:
                continue
            key = tuple(pair), tuple(hands), first, prep
            keys.add(key)
            sig = read(early(key[0], raw))
            result = []
            for amount in AMOUNTS:
                boundary, _, (_, refill, prices, books) = project(key, amount)
                assert read(early(key[0], books)) == sig
                result.append((refill, sum(prices)))
            answer = boundary, tuple(result)
            assert lookup.setdefault(sig, answer) == answer
    print("Training", len(keys), len(lookup), len(set(x[0] for x in lookup.values())))
    assert len(keys) == 324 and len(lookup) == 316
    assert len(set(x[0] for x in lookup.values())) == 220
    return lookup



def separate(lookup, runs):
    raw = decompress((HERE / "jobs.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "954d61791e751f77586fd499cfa488b70c6de1722256f075e992fc5a144f0473"
    groups, converse, examples = {}, {}, {}
    remaining = set(M["menu"](D))
    for pair, doors, first, prep, at, bills, books in json.loads(raw):
        key = tuple(pair), tuple(doors), first, prep
        remaining.remove(key)
        order = roles(key[0])
        h, n, a, w, l, f, c, q = order
        workers = (n, w, c, a, l, q)
        # Each triple sends once to each working neighbour. Each sponsor
        # receives once. Each other worker issues three and receives twice.
        words = dict(zip(IDS, map(bytes.fromhex, books), strict=True))
        prefix = {u: word[:-1 if u in (h, f) else -5] for u, word in words.items()}
        assert len(prefix[w]) == at
        for amount in AMOUNTS:
            pos, _, _, full = runs[key, amount]
            assert pos == at
            for u, book in zip(IDS, full, strict=True):
                assert bytes.fromhex(book).startswith(prefix[u])
        boundary, _ = lookup[read(early(key[0], books))]
        stock, destinations, ih, jf, rh, rf, rw = boundary
        assert [len(counts(prefix[u])) for u in (h, f, w)] == [rh, rf, rw]
        assert len(prefix[h]) == ih+rh and len(prefix[f]) == jf+rf
        assert ih % 3 == jf % 3 == 0
        cycles = dict(zip((n, a, w, l, c, q), destinations, strict=True))
        pages = {u: bytearray(prefix[u]) for u in IDS}
        observations = [ih//3, jf//3]
        for u, prices in zip(workers, bills, strict=True):
            added = len(pages[u])-len(prefix[u])
            assert added == (0 if u in (n, w, c) else 2)
            cost = sum(prices)
            assert prices == [0]*(3-cost) + [1]*cost
            assert 1 <= cost <= 3 and stock[order.index(u)] == 4-cost-added
            if added:
                assert cost == 1
            row = words[u][len(pages[u]):][:3]
            assert len(row) == 3 and all(d < 3 for d in row)
            last = next(d for d in reversed(prefix[u]) if d < 3)
            assert tuple(row) == tuple((last+i) % 3 for i in (1, 2, 3))
            for d in row:
                pages[u].append(d)
                v = NEAR[u][d]
                if v != 42:
                    pages[v].append(3+SLOTS[v].index(u))
            route = tuple((order+(42,)).index(NEAR[u][d]) for d in row)
            assert route == cycles[u]
            observations.append((cost, route[0]))
        assert pages == words
        full = tuple(observations)
        examples[key] = (full, len(counts(prefix[n])), len(counts(prefix[q])),
                         NEAR[h][doors[IDS.index(h)]] == n)
        assert groups.setdefault(full, boundary) == boundary
        assert converse.setdefault(boundary, full) == full
    assert not remaining and len(groups) == len(converse) == 220
    x, y, z = (examples[pair, tuple(map(int, hand)), roles(pair)[0], 1]
               for pair, hand in (((21, 38), "20020010"), ((21, 38), "22020000"),
                                  ((10, 3), "20202120")))
    assert x[0] == y[0] == z[0] and x[0][:2] == (70, 69)
    assert (x[1:], y[1:], z[1:]) == ((102, 50, True), (103, 51, True), (103, 51, False))
    assert len({x[2:] for x in groups}) == 88
    sizes = [len({x[:k]+x[k+1:] for x in groups}) for k in range(8)]
    assert sizes == [154, 154, 207, 215, 177, 220, 220, 186]
    assert len({x[:5]+x[7:] for x in groups}) == 220
    print("Six jobs and two turns", len(groups), "omissions", sizes)


def prior(runs):
    raw = decompress((HERE / "mixed.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == T["SHA"]
    answers = defaultdict(set)
    cases = {}
    for pair, doors, first, prep, at, books, f, g, _ in json.loads(raw):
        key = tuple(pair), tuple(doors), first, prep
        channels, starts = T["measure"](key[0], books, f, g)
        sig = T["signature"](channels)
        prices = tuple(sum(runs[key, a][2]) for a in AMOUNTS)
        answers[sig].add(prices)
        cases[key] = sig, prices
        assert (starts == 8) == (prices[1] == 1)
        pos, _, _, new = runs[key, 5]
        assert at == pos
        _, _, l, _, _, far = D["outside"](key[0])
        for u, old, fresh in zip(IDS, books, new, strict=True):
            cut = len(fresh) - 2*{far: 15, l: 5}.get(u, 0)
            assert old.startswith(fresh[:cut])
    assert len(cases) == 648 and len(answers) == 255
    assert [sum(len({t[j] for t in q}) > 1 for q in answers.values())
            for j in range(3)] == [1, 0, 9]
    (a, p), (b, q) = [cases[(21, 38), tuple(map(int, d)), 19, 1]
                      for d in ("22021020", "22022020")]
    assert a == b and (p, q) == ((1, 4, 1), (1, 4, 0))


def check():
    lookup = train()
    raw = decompress((HERE / "spend.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    data, control = json.loads(raw)
    remaining = {(key, a) for key in M["menu"](D) for a in AMOUNTS}
    observed = defaultdict(dict)
    runs = {}
    bills, paths = Counter(), Counter()
    for pair, doors, first, prep, a, at, refill, prices, books in data:
        key = tuple(pair), tuple(doors), first, prep
        remaining.remove((key, a))
        runs[key, a] = at, refill, prices, books
        flat = early(key[0], books)
        boundary, answers = lookup[read(flat)]
        assert answers[AMOUNTS.index(a)] == (refill, sum(prices))
        state, path, expected = project(key, a)
        assert state == boundary and expected == [at, refill, prices, books]
        f = roles(key[0])[5]
        marks = counts(bytes.fromhex(books[IDS.index(f)]))
        assert len(marks) == 71 and marks[69] - 408 == refill
        gap = marks[70] - marks[69]
        assert gap in (3, 6, 9)
        cost = max(0, gap-5)
        assert prices == [0]*(15-cost) + [1]*cost
        assert observed[flat].setdefault(a, cost) == cost
        bills[a, cost] += 1
        assert 12 <= path <= 16
        if a == 5:
            paths[path] += 1
    assert not remaining
    i, *short = control
    pair, doors, first, prep, a, pos, refill, _, _ = data[i]
    assert refill == 18 and short[:2] == [pos, 425]
    assert project((tuple(pair), tuple(doors), first, prep), a, True) == short
    vectors = {k: tuple(v[a] for a in AMOUNTS) for k, v in observed.items()}
    print("Bills", bills, "paths", paths, flush=True)
    assert [[bills[a, p] for p in (0, 1, 4)] for a in AMOUNTS] == [
        [146, 392, 110], [124, 384, 140], [176, 370, 102]
    ]
    assert len(vectors) == 322 and len(set(vectors.values())) == 15
    assert paths == {12: 118, 13: 242, 14: 190, 15: 88, 16: 10}
    minimal(vectors)
    for j, use in enumerate((
        (7, 19, 23, 34, 39, 40, 42, 43, 49, 50, 53, 57, 58, 62),
        (1, 11, 12, 18, 34, 36, 39, 40, 41, 49, 50, 53, 57, 58, 62),
        (1, 19, 21, 34, 36, 38, 40, 42, 47, 49, 50, 53, 58, 59, 60),
    )):
        minimal({k: v[j] for k, v in vectors.items()}, use)
    separate(lookup, runs)
    prior(runs)
    print("1944 complete histories, one short control, 16 counts at six observers")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
