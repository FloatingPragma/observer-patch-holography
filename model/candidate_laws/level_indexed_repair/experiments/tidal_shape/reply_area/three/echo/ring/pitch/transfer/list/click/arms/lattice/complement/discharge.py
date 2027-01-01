"""Predict both periods from two sets of untimed outlet counts. No native imports."""

from collections import Counter, deque
from functools import cache
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "closure.py"))
G = run_path(str(HERE / "cadence.py"))
E, P, IDS = (L[k] for k in ("E", "P", "IDS"))
DIGEST = "40c7e66543a94ffd96b26c9e3cf1fd0f97ee1d1cebd27927616fcd92c955b80e"
ACTIVE = (0, 3)
DOORS = E["doors"]


def discharge(s):
    h, load = list(s[:6]), list(s[6:])
    bill = [0] * 18
    while any(load):
        for i, x in enumerate(load):
            if x:
                load[i] -= 1
                target = DOORS[i][h[i]]
                bill[3 * i + h[i]] += 1
                h[i] = (h[i] + 1) % 3
                if target in IDS:
                    load[IDS.index(target)] += 1
    return tuple(h), tuple(bill)


@cache
def fire(h, i):
    return discharge(h + tuple(int(j == i) for j in range(6)))


def add(a, b):
    return tuple(map(int.__add__, a, b))


def probe(h, g):
    bill = (0,) * 18
    for i in g:
        h, w = fire(h, i)
        bill = add(bill, w)
    return bill


def dynamic(s):
    # Generate the next local readings by the service rule on a separate short continuation.
    plan = tuple(u for i, u in enumerate(IDS) for _ in range(s[6 + i]))
    hand = (P["FIRST"][0],) + s[:6] + (P["FIRST"][-1],)
    results = set()
    for pr in (False, True):
        b, grants = G["P"]["simulate"](plan, (), pr, hand)
        assert not grants
        d = G["decode"](pr, b, None)
        results.update(G["reading"](d, (4, 0, 0, i, i), 0) for i in range(12, 16))
    assert len(results) == 1, results
    return results.pop()


@cache
def catalog():
    recovered = {}
    periods = L["prove"](recovered=recovered)
    assert len(recovered) == 332 and sum(recovered.values()) == 320
    G["V"]["tune"](40, 0)
    rows = {}
    table = {}
    initial = {}
    for s, active in sorted(recovered.items()):
        k = L["account"](s)
        h, w = discharge(s)
        z = probe(h, ACTIVE)
        assert (w, z) not in rows
        rows[w, z] = k, periods[k], h
        result = dynamic(s)
        assert result[0] == periods[k]
        initial[w, z] = result
        if active:
            assert table.setdefault(k, result) == result
    assert len(rows) == 332 and len(table) == 80
    missed = Counter(k for key, (k, _, _) in rows.items() if initial[key] != table[k])
    assert missed == Counter({(7, 8): 4, (2, 5): 4, (0, 8): 4})
    assert table[7, 8][1] == (6, 6)
    assert {initial[key][1] for key, (k, _, _) in rows.items() if k == (7, 8)} == {
        (10, 12),
        (6, 6),
    }
    return rows, initial, table


def counts(w):
    return tuple(sum(w[i : i + 3]) for i in range(0, 18, 3))


def commands(hands):
    # A command acts on all possible empty workers. Extend it by any single grant.
    index = {h: i for i, h in enumerate(hands)}
    moves = [tuple(index[fire(h, i)[0]] for h in hands) for i in range(6)]
    root = tuple(range(len(hands)))
    queue = deque([(root, ())])
    seen = {root}
    while queue:
        action, g = queue.popleft()
        yield g
        for i, m in enumerate(moves):
            new = tuple(m[j] for j in action)
            if new not in seen:
                seen.add(new)
                queue.append((new, g + (i,)))
    assert len(seen) == len(hands) == 320


def solves(values):
    answers = {}
    return all(answers.setdefault(key, x) == x for key, x in values)


def exhaustive(rows):
    hands = tuple(sorted({h for _, _, h in rows.values()}))
    winner = []
    coarse = []
    n = 0
    lengths = Counter()
    for g in commands(hands):
        response = {h: probe(h, g) for h in hands}
        merged = [(add(w, response[h]), p) for (w, _), (_, p, h) in rows.items()]
        assert not solves(merged)
        if solves(((w, response[h]), p) for (w, _), (_, p, h) in rows.items()):
            winner.append(g)
        if solves(
            ((counts(w), counts(response[h])), p) for (w, _), (_, p, h) in rows.items()
        ):
            coarse.append(g)
        n += 1
        lengths[len(g)] += 1
    assert [lengths[i] for i in (0, 1, 2)] == [1, 6, 21]
    assert (
        len(winner) == 85
        and winner[0] == ACTIVE
        and all(len(g) > 2 for g in winner[1:])
    )
    assert coarse == [(1, 2, 2, 4, 5, 5)]
    print(
        n,
        "classes, two bills work for",
        len(winner),
        "with outlets,",
        len(coarse),
        "without",
    )


def bill(pages, pr):
    slots = P["slots"](pr)
    assert set(pages) <= {str(u) for u in P["IDS"]}
    result = tuple(pages.get(str(u), []).count(j) for u in IDS for j in range(3))
    expected = Counter()
    for i, w in enumerate(result):
        v = DOORS[i // 3][i % 3]
        if v != 42:
            expected[v, 3 + slots[v].index(IDS[i // 3])] += w
    actual = Counter((int(v), c) for v, w in pages.items() for c in w if c >= 3)
    assert actual == expected
    assert sum(result) == sum(c < 3 for w in pages.values() for c in w)
    return result


def records():
    raw = decompress((HERE / "stops.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def check_sum(contrasts):
    # Each tuple is a separate copy. Both sides pool the same opening inventory.
    def shared(pair, i):
        a, b = (contrasts[j] for j in pair)

        def how_many(bit):
            return sum((code >> bit) & 1 for code in (a[0], b[0]))

        return (add(a[1], b[1]), add(a[2], b[2])), how_many(i), how_many(1 - i)

    for i, faster, slower in (
        (0, ((38,), (21, 10)), ((21,), (38, 10))),
        (1, ((38,), (23, 3)), ((23,), (38, 3))),
    ):
        assert Counter(faster[0] + faster[1]) == Counter(slower[0] + slower[1])
        w, x, p = shared(faster, i)
        v, y, q = shared(slower, i)
        assert w == v and (x, y, p, q) == (2, 0, 1, 1)


def audit(rows, initial, table):
    tests = Counter()
    contrasts = {}
    seen = set()
    samples = iter(records())
    for m in (59, 83):
        for pr, actual, data in G["load"](m):
            n, priority, plan, cases = next(samples)
            assert n == m and pr == priority and G["C"]["label"]((2, 6), plan) == actual
            assert len(cases) == 4
            for t, (cuts, pages) in enumerate(cases, 24):
                assert len(cuts) == 8 and all(x > 0 for x in cuts)
                w, z = (bill(v, pr) for v in pages)
                k, p, _ = rows[w, z]
                assert k == actual
                seen.add((w, z))
                # None of the prefix words, lengths or t go into the prediction.
                observed = G["reading"](data, (4, 0, 0, 36, 36), 0)
                assert initial[w, z] == observed
                if t == 24:
                    first = k
                    tests["exception"] += int(table[first] != observed)
                    if not pr and m == 59:
                        contrasts[tuple(plan)] = (p, w, z)
                tests["copies"] += 1
            # Only the first assay and the planned commands are used from here.
            later = G["path"](first, G["V"]["PULSES"])
            frames = (4, m, m, m // 2, m // 2)
            for j in range(1, 100):
                a = table[later[j]]
                b = G["reading"](data, frames, j)
                assert a == b, (actual, m, pr, j, a, b)
                tests["windows"] += 1
        print(m, tests, flush=True)
    assert next(samples, None) is None
    assert tests == Counter(copies=1280, windows=31680, exception=12)
    assert len(seen) == 320
    check_sum(contrasts)
    x, y = contrasts[21, 21, 10, 10], contrasts[8, 21, 21, 10, 10]
    assert (x[0], y[0]) == (2, 3) and x[1] == y[1] and x[2] != y[2]
    x, y = contrasts[38, 10], contrasts[23, 10]
    assert (x[0], y[0]) == (0, 2) and add(*x[1:]) == add(*y[1:])
    assert not solves(((sum(w), sum(z)), p) for p, w, z in contrasts.values())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows, initial, table = catalog()
    exhaustive(rows)
    audit(rows, initial, table)
