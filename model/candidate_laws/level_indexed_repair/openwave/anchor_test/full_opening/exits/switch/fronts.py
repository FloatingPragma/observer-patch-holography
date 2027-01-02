"""Reconstruct delivered 0/11 credit marks, separately from local signed bytes."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "blind.py"))
D = B["R"]["D"]
assert D[0][1] == 11
WATCH = (0, 7, 26, 31, 34, 37)


def replay(flip, pages, initial):
    """Follow only the sender's prefix at the instant of each matched issue."""
    sent = defaultdict(list)
    rcv = [[] for _ in D]
    for v, word in enumerate(pages):
        for j, b in enumerate(word):
            op = b % 8
            if op < 3:
                u = D[v][op]
                if u != 38:
                    sent[v, u].append((len(rcv[v]), b // 8))
            else:
                payers = sorted(set(D[v]) - {38}, reverse=flip)
                rcv[v].append((j, payers[op - 3], b // 8))
    previous = {}
    seen = Counter()
    for v, book in enumerate(rcv):
        for i, (_, u, mask) in enumerate(book, 1):
            n, payload = sent[u, v][seen[u, v]]
            seen[u, v] += 1
            assert mask == payload
            previous[v, i] = u, n
    assert seen == {e: len(line) for e, line in sent.items()}

    @cache
    def pair(v, i):
        if not i:
            return initial[v]
        a, b = pair(v, i - 1)
        x, y = pair(*previous[v, i])
        return (a + 1 if v == 0 else max(a, x), b + 1 if v == 11 else max(b, y))

    full = [[pair(v, i) for i in range(1, len(book) + 1)] for v, book in enumerate(rcv)]
    end = [pair(v, len(book)) for v, book in enumerate(rcv)]
    # A receipt followed by an issue is at the end of an intake.
    checkpoints = [
        tuple(
            (i + 1, full[v][i])
            for i, (j, _, _) in enumerate(book)
            if j + 1 < len(pages[v]) and pages[v][j + 1] % 8 < 3
        )
        for v, book in enumerate(rcv)
    ]
    pair.cache_clear()
    return end, full, checkpoints


def combine(parts):
    return [bytes.fromhex("".join(xs)) for xs in zip(*parts, strict=True)]


def score(items):
    # Equal prior and two equiprobable inputs per class.
    same = Counter([items[0], items[3]])
    different = Counter([items[1], items[2]])
    return sum((same | different).values())


def verify(rows):
    for k in (2, 3):
        inputs = [(a, b, k) for a, b in product((2, 4), (1, 4))]

        def readings(v):
            return [rows[t][v] for t in inputs]

        signed = [score([r[0] for r in readings(v)]) for v in WATCH]
        richer = [score(readings(v)) for v in WATCH]
        assert signed == [2, 2, 2, 4 if k == 2 else 2, 2, 2]
        assert richer == ([2, 2, 4, 4, 3, 4] if k == 2 else [2, 2, 3, 3, 4, 3])
        assert len(set(readings(0))) == 1
        print(k, "correct of four, signed and enriched", signed, richer)
        marks = [dict(m) for _, m in readings(31)]
        assert [(m[6], m[7]) for m in marks] == (
            [
                ((104, 100), (108, 106)),
                ((104, 101), (105, 103)),
                ((104, 100), (108, 105)),
                ((104, 101), (108, 105)),
            ]
            if k == 2
            else [
                ((103, 100), (108, 106)),
                ((104, 101), (105, 102)),
                ((104, 101), (104, 102)),
                ((104, 101), (104, 102)),
            ]
        )
        if k == 2:
            assert [dict(m)[4][1] for _, m in readings(37)] == [106, 106, 105, 105]


def audit(native):
    B["check"]()
    for flip, cold, rows in B["archive"]():
        init, _, _ = replay(flip, combine([cold]), [(0, 0)] * 38)
        assert (init[0][0], init[11][1]) == (102, 99)
        by_first = defaultdict(dict)
        for jobs, data in rows:
            setup, rounds, _ = data
            marks = init
            snaps = []
            assert all(sum(len(w) for w in z) == 2 for z in setup)
            for j, (job, (cuts, *parts)) in enumerate(zip(jobs, rounds, strict=True)):
                pages = combine(parts)
                marks, full, points = replay(flip, pages, marks)
                n = sum(x % 8 >= 3 for x in bytes.fromhex(parts[0][31]))
                assert n == 12
                assert full[31][n - 1] == (114 + 24 * j, 111 + 24 * j)
                assert marks[31] == (125 + 24 * j, 123 + 24 * j)
                snaps.append((full, points))
                sample = {
                    v: (
                        (
                            tuple(cuts.get(str(v), [])),
                            pages[v],
                            tuple(y for _, y in full[v]) if v == 0 else (),
                        ),
                        points[v],
                    )
                    for v in WATCH
                }
                key = None if j == 0 else tuple(jobs[0])
                assert by_first[key].setdefault(tuple(job), sample) == sample
            if native and jobs[0] == jobs[1]:
                live(flip, jobs, data, snaps)
        print("Reversed" if flip else "Ordinary", WATCH)
        verify(by_first[None])
        for prior, samples in by_first.items():
            if prior:
                for t, z in samples.items():
                    for v, (book, m) in z.items():
                        expected, first = by_first[None][t][v]
                        assert book[:2] == expected[:2]
                        if v == 31:
                            for i in (6, 7):
                                x, y = dict(first)[i]
                                assert dict(m)[i] == (x + 24, y + 24)
                for k in (2, 3):
                    rows2 = [samples[a, b, k] for a, b in product((2, 4), (1, 4))]
                    assert len({s[0] for s in rows2}) == 1
                    assert score([s[31] for s in rows2]) == (4 if k == 2 else 3)


@cache
def instrument(flip):
    a = run_path(str(HERE / "acquire.py"))
    lab = a["LAB"]
    cold = lab["Settlement"](
        lab["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
    ).advance()
    assert cold.a.bea == 11
    return a, cold


def live(flip, jobs, data, snaps, workers=WATCH):
    """Check the intervention-free read of marks at committed intake ends."""
    a, cold = instrument(flip)
    lab = a["LAB"]
    step = lab["advance_reserved"]
    expected = {}
    for v in workers:
        count = int(cold.credit[v])
        for full, points in snaps:
            for i, m in points[v]:
                expected[v, count + i] = m
            count += len(full[v])
    for reverse in (False, True):
        observed = {}

        def watch(bank, grants=(), limit=-1, reverse=False):
            nonlocal final
            step(bank, grants, limit=0, reverse=reverse)
            while limit and not bank.settled:
                step(bank, limit=1, reverse=reverse)
                for v in workers:
                    key = (v, int(bank.credit[v]))
                    if key in expected:
                        observed[key] = tuple(map(int, bank.known[v]))
                if limit > 0:
                    limit -= 1
            final = bank
            return bank

        final = None
        lab["advance_reserved"] = watch
        try:
            assert a["trial"](cold, (37, 34), jobs, reverse, (0, 0), True) == data
        finally:
            lab["advance_reserved"] = step
        assert observed == expected
        for v in (0, 11, 31, 9, 24, 27):
            stamps = [
                x.get("latestForeignCredit")
                for x in final.journal(v)
                if x["kind"] == "credit"
            ]
            start = int(cold.credit[v])
            for full, _ in snaps:
                want = [
                    pair[1] if v == 0 else pair[0] if v == 11 else None
                    for pair in full[v]
                ]
                assert stamps[start : start + len(want)] == want
                start += len(want)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit(
            "Enable assertions. Optional --native checks committed intake ends."
        )
    audit(bool(sys.argv[1:]))
