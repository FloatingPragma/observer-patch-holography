"""Check the frozen purchases and the minimum grant policy."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SRC = run_path(str(HERE / "acquire.py"))
Q = SRC["Q"]


def load(name, expected):
    data = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(data).hexdigest() == expected
    return json.loads(data)


def check_prefix(chart, books, lengths, primary, k):
    pages = {}
    for p, n in zip(sorted(chart), lengths, strict=True):
        assert 0 <= n <= len(books[p])
        pages[p] = books[p][:n]
        assert all(v < 6 for v in pages[p])
    u, _, payer, _ = primary
    symbol = 3 + chart[u][1].index(payer)
    assert pages[u].count(symbol) == k
    assert pages[u][-1] >= 3 and books[u][len(pages[u])] < 3
    assert symbol in list(
        next(g for b, g in groupby(reversed(pages[u]), lambda z: z >= 3) if b)
    )
    for p, page in pages.items():
        for door, q in enumerate(chart[p][0]):
            if q in chart:
                assert page.count(door) == pages[q].count(3 + chart[q][1].index(p))
    return pages


def recover(pages, chart, initial, group, x, y):
    a, b, w = group
    counters = {}
    for u in group:
        n, d = initial[u]
        n -= 1
        for op in pages[u]:
            if op < 3:
                assert op == d and n > 0
                n -= 1
                d = (d + 1) % 3
            else:
                n += 1
        counters[u] = (n, d)

    def position(u, v):
        n, d = counters[u]
        return n, (chart[u][0].index(v) - d) % 3

    assert b not in chart[a][0] and a not in chart[b][0]
    assert position(a, w) == (1 + x, 1 + x)
    assert position(b, w) == (1 + y, 0)
    assert position(w, a) == (0, 2) and position(w, b) == (0, 1)
    return counters


def audit(chart, group, balances, sample, bonus):
    """Consume only recorded bids. A funding decision cannot use a launch."""
    a, b, w = group
    log, edits = sample
    lines = iter(log)
    state = balances.copy()
    fresh = defaultdict(bytearray)
    paid = Counter()

    def apply(p, grant=0):
        n, d = state[p]
        code = 8 if grant == 0 and n == 0 else 0
        assert next(lines) == [p, grant, code]
        if grant:
            state[p] = (n + grant, d)
            paid[p] += grant
        elif not code:
            v = chart[p][0][d]
            fresh[p].append(d)
            fresh[v].append(3 + chart[v][1].index(p))
            state[p] = (n - 1, (d + 1) % 3)
            if v in state:
                m, i = state[v]
                state[v] = (m + 1, i)
        return code

    def buy(p):
        if apply(p):
            apply(p, 1)
            assert not apply(p)

    if bonus is not None:
        apply(a, 1)
        apply(b, 2 + bonus)
    for p in (a, a, b, b, b):
        buy(p)
    pending = apply(b)
    buy(w)
    buy(w)
    short = paid[w]
    if pending:
        assert not apply(b)
    eight = paid.total()
    buy(w)
    assert next(lines, None) is None
    assert edits == {str(p): page.hex() for p, page in fresh.items()}
    return short, paid[w], (eight, paid.total()), bool(pending)


def main():
    assert (
        sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
        == "4fd3a575d2e48926b243223eb79995c64d74ac5fb97ab41d630e1c391b27804c"
    )
    rows = load(
        "jobs", "87590b19fa711ab90c446b2d58aa548eba7993b1a9c4c394210dd57465600c16"
    )
    extra = iter(
        load(
            "minimum",
            "5f6ba23c2b80d7003ef5d4c0327c7260264b9182d0b6b082c1c1dab24fb02983",
        )
    )
    raw = Q["load"]()
    panel = product((202, 5), (0, 1), map("".join, product("fo", repeat=3)))
    counts = Counter()
    for row, case in zip(rows, panel, strict=True):
        level, rev, setting, initial, samples = row
        assert (level, rev, setting) == case
        _, readers, circuits, chart, _ = Q["LAB"]["layout"](level)
        groups = SRC["appointments"](readers, circuits)
        assert all(v not in chart[u][0] for u in groups[0] for v in groups[1])
        original = raw[f"{level}/{rev}"][setting]
        books, _ = Q["validate_release"](chart, circuits, setting, original)
        start = dict(zip(sorted(chart), initial, strict=True))
        assert len(samples) == Q["LAB"]["COUNT"][level]
        old = [0] * len(chart)
        prices = [[], []]

        for k, (lengths, offers) in enumerate(samples, 1):
            assert len(offers) == 4 and all(
                p <= q for p, q in zip(old, lengths, strict=True)
            )
            old = lengths
            pages = check_prefix(chart, books, lengths, readers[1], k)
            for j, group in enumerate(groups):
                c, d = setting[j : j + 2]
                assert [start[v] for v in group] == [
                    [2 + (c == "f"), (2, 0)[j]],
                    [2 + (d == "o"), ((2, 0)[j] - (d == "o")) % 3],
                    [1, (2, 1)[j]],
                ]
                x, y = (int(t == ("o" if k % 2 else "f")) for t in (c, d))
                state = recover(pages, chart, start, group, x, y)
                first, full, budget, wait = audit(chart, group, state, offers[2 * j], 0)
                assert (first, full, budget, wait) == (
                    x * (1 - y),
                    x,
                    (3 + first, 3 + x),
                    not y,
                )
                assert audit(chart, group, state, offers[2 * j + 1], 1) == (
                    0,
                    x,
                    (4, 4 + x),
                    False,
                )
                short, total, bills, pending = audit(
                    chart, group, state, next(extra), None
                )
                assert (short, total, bills, pending) == (x, x, (3 - y, 3 - y), True)
                prices[j].append((first, full, bills[0]))
                counts[level, "buyers"] += 1
                counts[level, "second"] += first
        for j, history in enumerate(prices):
            for odd, even in zip(history[::2], history[1::2], strict=True):
                assert tuple(m + n for m, n in zip(odd, even, strict=True)) == (
                    int(setting[j] != setting[j + 1]),
                    1,
                    5,
                )
            # Retrospective comparison to a separate untouched book.
            target = (50, 62)[j] + history[1][0] - history[0][0]
            groups_at_receiver = [
                len(list(g))
                for b, g in groupby(books[circuits[j][3]], lambda op: op % 8 >= 3)
                if b
            ]
            end = (34, 42)[j]
            assert len(groups_at_receiver) >= end
            counts[level, "late"] += sum(groups_at_receiver[:end]) == target
    assert next(extra, None) is None
    assert counts == {
        (202, "buyers"): 192,
        (5, "buyers"): 128,
        (202, "second"): 48,
        (5, "second"): 32,
        (202, "late"): 32,
        (5, "late"): 0,
    }
    for level in (202, 5):
        print(
            level,
            counts[level, "buyers"],
            "appointments x three tariffs,",
            counts[level, "second"],
            "second-job grants,",
            counts[level, "late"],
            "of 32 later readings",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
