"""Predict three later reports from two local prefixes, then compare the pair laws."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

ARCHIVE = (
    Path(__file__).resolve().parents[2]
    / "openwave/clock_response/paired/interval.json.gz"
)
DIGEST = "94d1baa2acb86b977dee5a408ce55f47a63c9734d9105c5a8998ab99a1f645de"
DATES = (68, 75, 122)
WORDS = tuple(product((0, 1), repeat=3))


def read(lab, run):
    p, h, _, _, _, f, _ = lab["sites"]
    # P groups its intakes between consecutive triples of issues.
    groups = bytes.fromhex(run["words"][str(p)]).split(bytes(range(3)))[1:65]
    incoming = lab["chart"][str(p)][1]
    assert len(groups) == 64 and all(
        g.count(3 + incoming.index(h)) == 1 for g in groups
    )
    got = [g.count(3 + incoming.index(f)) for g in groups]
    assert max(got) == 1 and sum(got[60:]) == 3
    r = got[60:].index(0)
    fallback = 1 + (sum(got[:36]) // 3) % 3

    # H compares successive reports carried by P. Keep all intervening local entries.
    door = 3 + lab["chart"][str(h)][1].index(p)
    marks = iter(run["marks"][1])
    book, cuts, y = [], {}, []
    for op in bytes.fromhex(run["words"][str(h)]):
        mark = next(marks) if op >= 3 else None
        book.append((op, mark))
        if op == door:
            y.append(mark)
            if len(y) in (64, 94, 95):
                cuts[len(y)] = tuple(book)
    assert next(marks, None) is None and len(y) >= 136
    assert all(a <= b for a, b in zip(y, y[1:]))
    return r, fallback, cuts, y


def changes(y, start):
    return tuple(i for i in range(4) if y[start + i - 1] != y[start + i - 2])


def forecast(mount, bit, early, program):
    """Only a bit from P, H's first 64 reports, placement and scheduled program."""
    assert len(early) == 64
    (c,) = changes(early, 61)
    offsets = ((2, 3), (0, 2))[mount]
    (r,) = (x for x in range(4) if (c - x) % 4 in offsets and x >> mount & 1 == bit)
    fallback = 1 + (early[-1] // 3 - int(c > 2 * mount)) % 3
    first = (c + (fallback if r == 0 else -r)) % 4
    last = {
        "AAI": c,
        "AIA": (c + (fallback - r if r else 0)) % 4,
        "AAA": first,
    }[program]
    # At 68 the first intervention can already affect the answer.
    one_to_y = r == 3 or (r == 0 and fallback == 1)
    repeat = r == 2 or (one_to_y and (c == 2 or (mount == 1 and c == 1)))
    return r, fallback, tuple(map(int, (repeat, first != 2, last != 1)))


def check():
    raw = decompress(ARCHIVE.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    labs = json.loads(raw)
    assert [lab["sites"][:2] for lab in labs] == [[662994, 662999], [1728332, 1728345]]
    pooled = Counter()
    for mount, lab in enumerate(labs):
        tables = defaultdict(Counter)
        prefixes = defaultdict(set)
        missing = defaultdict(set)
        no_change_errors = 0
        extras = []
        for q in range(24):
            answers = {}
            for program in ("AAI", "AIA", "AAA"):
                r, fallback, cuts, y = read(lab, lab["runs"][f"{q}.{program}"])
                guess = forecast(mount, (r >> mount) & 1, y[:64], program)
                actual = tuple(int(y[t - 1] == y[t - 2]) for t in DATES)
                assert guess == (r, fallback, actual)
                answers[program] = actual
                if program == "AIA":
                    missing[cuts[64]].add(actual[-1])
                    no_change_errors += int(actual[-1] != answers["AAI"][-1])
                for t in (94, 95):
                    prefixes[program, t].add(cuts[t])
                if len(changes(y, 121)) != 1:
                    extras.append((program, q, changes(y, 121)))
                tables[program][actual] += 1
            assert len({x[:2] for x in answers.values()}) == 1
        assert no_change_errors == 8
        assert sum(len(s) > 1 for s in missing.values()) == (5, 6)[mount]
        assert prefixes["AAI", 94] & prefixes["AIA", 94]
        assert prefixes["AAI", 95].isdisjoint(prefixes["AIA", 95])
        assert extras == (
            [
                ("AAA", 7, (0, 3)),
                ("AIA", 11, (0, 3)),
                ("AAA", 15, (0, 3)),
                ("AAA", 23, (0, 3)),
            ]
            if mount == 0
            else []
        )
        a, b = tables["AAI"], tables["AIA"]
        for i, j in combinations(range(3), 2):

            def pairs(table):
                return Counter((w[i], w[j]) for w in table.elements())

            assert pairs(a) == pairs(b)
        delta = tuple(b[w] - a[w] for w in WORDS)
        assert delta == tuple((-1) ** (1 + mount + sum(w)) for w in WORDS)
        assert sum(abs(x) for x in delta) == 8
        assert (a[1, 1, 1], b[1, 1, 1]) == ((4, 5), (4, 3))[mount]
        pooled.update(b)
        pooled.subtract(a)
        print(
            "H",
            lab["sites"][1],
            "72 triples predicted, ambiguous prefixes",
            sum(len(s) > 1 for s in missing.values()),
        )
        for program, table in tables.items():
            print(program, tuple(table[w] for w in WORDS))
    assert all(value == 0 for value in pooled.values())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
