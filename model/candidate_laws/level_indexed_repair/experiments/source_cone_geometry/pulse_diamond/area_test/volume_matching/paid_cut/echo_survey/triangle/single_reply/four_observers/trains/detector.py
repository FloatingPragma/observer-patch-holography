"""Finite distinguishability bounds for identical, reset relay readers."""

from collections import defaultdict
from itertools import product

SELECT = (7, 8, 9, 11, 13)
DESIGN = tuple(product((1499, 1500, 1501), range(16)))


def phase(word):
    a = b = 0
    for wait in word:
        a, b = a ^ b ^ ((wait >> 1) & 1), a ^ (wait & 1)
    return 2 * a + b


def vector(values):
    return "".join(str(values[i - 1]) for i in SELECT)


def ties(rows):
    groups = defaultdict(list)
    for m, record in enumerate(rows):
        groups[record].append(m)
    return [v for v in groups.values() if len({m % 2 for m in v}) > 1]


def lower_bounds(words):
    # For each opposite-source pair, even sending whole wait strings can
    # only help if at least one of the differing requests is sampled.
    witnesses = [(1499, 2, 11), (1500, 6, 5), (1499, 0, 1),
                 (1500, 6, 7), (1499, 4, 13)]
    used = set()
    supports = []
    for seed, x, y in witnesses:
        a, b = words[seed, x], words[seed, y]
        diff = {i + 1 for i in range(13) if a[i] != b[i]}
        assert x % 2 != y % 2 and diff and used.isdisjoint(diff)
        supports.append(sorted(diff))
        used.update(diff)

    # A rule with at most three states embeds in a three-state rule with
    # initial state zero. A fixed alphabet suffices because the histories
    # under test contain exactly the following intervening credit counts.
    alphabet = sorted({w for row in words.values() for word in row for w in word})
    assert alphabet == [0, 1, 2]
    distinct = sorted({word for row in words.values() for word in row})
    ids = {w: i for i, w in enumerate(distinct)}
    rows = [tuple(ids[w] for w in words[key]) for key in DESIGN]
    for table in product(range(3), repeat=9):
        result = []
        for word in distinct:
            state = 0
            for wait in word:
                state = table[3 * state + wait]
            result.append(state)
        seen = set()
        for row in rows[::2]:
            seen.add(tuple(result[i] for i in row))
        assert any(tuple(result[i] for i in row) in seen for row in rows[1::2])
    return supports


def compare(studies):
    words = {key: tuple(w for _, w in row["sequence"]) for key, row in studies.items()}
    codes = {}
    for key, row in studies.items():
        assert len(words[key]) == 13
        assert [phase(w) for w in words[key]] == row["values"] == row["echoes"]
        codes[key] = vector(row["values"])
    decoder = {}
    for key in DESIGN:
        bit = key[1] % 2
        assert decoder.setdefault(codes[key], bit) == bit
    supports = lower_bounds({k: words[k] for k in DESIGN})
    results = {}
    for seed in range(1499, 1503):
        keys = [(seed, m) for m in range(16)]
        rows = [studies[k] for k in keys]
        frozen = [decoder.get(codes[k]) for k in keys]
        results[seed] = dict(
            vectors=[codes[k] for k in keys],
            decoded=frozen,
            correct=sum(v == m % 2 for m, v in enumerate(frozen)),
            unknown=frozen.count(None),
            changed=sum(r["changed"] for r in rows),
            late=[(m, r["late"]) for m, r in enumerate(rows) if r["late"]],
            vectorTies=ties(codes[k] for k in keys),
            allMarkTies=ties(tuple(r["values"]) for r in rows),
            waitTies=ties(words[k] for k in keys),
            lastWaitTies=ties(words[k][-1] for k in keys),
        )
        if seed != 1502:
            results[seed]["firstDecoder"] = [
                None if len(r["pair"]) < 2 else int(r["pair"][0] != 3)
                for r in rows
            ]
    return dict(supports=supports, decoder=decoder, openings=results)


def discovery(studies):
    a, b = (studies[1501, m] for m in (10, 11))
    changes = []
    segment = None
    for h, k in a["routes"]:
        for n, (left, right) in enumerate(zip(a["routes"][h, k], b["routes"][h, k], strict=True)):
            if left == right:
                continue
            x, y = left[0], right[0]
            p = next(i for i, (u, v) in enumerate(zip(x, y)) if u != v)
            q = next(i for i, (u, v) in enumerate(zip(x[::-1], y[::-1])) if u != v)
            changed = x[p:len(x)-q], y[p:len(y)-q]
            assert x[p][0] == y[p][0] == 78 and x[-q][0] == y[-q][0] == 81
            assert list(map(len, changed)) == [17, 29]
            if segment is None:
                segment = changed
            assert segment == changed
            assert sum(right[1]) - sum(left[1]) == 5
            changes.append([h, k, n + 1, len(x), len(y), sum(left[1]), sum(right[1])])
    parity = [studies[1501, m]["parity"] for m in range(16)]
    return dict(changes=changes, parity=parity)
