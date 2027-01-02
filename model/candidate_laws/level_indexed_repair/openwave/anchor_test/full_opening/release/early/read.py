"""Future comparisons at W. Standard library, no native dependencies."""

from fractions import Fraction
from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import combinations, groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "control.py"))
R, B = C["R"], C["BASE"]
OLD = run_path(str(HERE.parent / "whole" / "read.py"))
EARLY = "b6877a04eac469b2486a167e31e61500243100b203590bc2bfb8e61bdc4824c6"
MATCH = "999a77bc1a139d2f0fbbf4c19f2821151a54dc7c279132a3a8da423dc967a1ee"
W = 35
LABELS = C["EXPECTED"]
REPS = (10, 3, 23, 16, 7, 14)
BIDS = tuple(sorted(LABELS))
assert BIDS == OLD["BIDS"]


def rows(path, digest):
    raw = decompress((HERE / path).read_bytes())
    assert sha256(raw).hexdigest() == digest
    table, entries = json.loads(raw)
    for f, n, b, t, d, p, h, r in entries:
        yield f, n, b, t, d, p, [table[i] for i in h], [table[i] for i in r]


def register(suffix, slots):
    """Read the first six receipts after admission. Check intake closures."""
    report = []
    for incoming, it in groupby(enumerate(suffix), lambda pair: pair[1] >= 251):
        if incoming:
            group = list(it)
            assert suffix[group[-1][0] + 1] < 251
            payers = tuple(sorted(slots[op - 251] for _, op in group))
            assert payers in ((22,), (28,), (22, 28))
            report.extend([payers] * len(group))
            if len(report) >= 6:
                return tuple(report[:6])
    raise AssertionError("six answers required")


def bits(suffix):
    """Only local issue versus receipt is visible here. Forget the prefix."""
    output = []
    for incoming, it in groupby(op >= 251 for op in suffix):
        if incoming:
            count = len(list(it))
            output.extend([int(count > 1)] * count)
            if len(output) >= 5:
                return tuple(output[:5])
    raise AssertionError("five answers required")


def proof_cut(h, lane, doors, slots, free):
    # One more block can be inserted before receipt 37.
    _, pg, _, (left, right, _) = R["service"](
        h, lane, doors, slots, (96, 96), 0, 0, (82, 96, 110)
    )
    assert pg == free
    assert left[0] == right[0]
    assert [x - y for x, y in zip(left[1], right[1], strict=True)] == [6, 6] + [0] * 36
    a, b = left[2][W], right[2][W]
    assert b - a == 12
    assert sum(v >= 251 for v in bytes.fromhex(pg[W])[:b]) == 36
    return left, right


def verify(setup, release, p, t, b, pair, f, paths, doors, slots):
    h, lane, prep = paths[f, b]
    assert setup == prep
    _, pg, mark, _ = R["service"](h, lane, doors, slots, pair, t, 3 if t else 0)
    assert pg == release and mark == p
    w = bytes.fromhex(pg[W])
    if t:
        assert p == 2 * t - 1 and w[p - 1] >= 251 and w[p] < 251
        assert sum(op >= 251 for op in w[:p]) == t
    return w


def equal_trials(paths, doors, orders):
    free102 = {
        (f, b): pg
        for f, n, b, t, d, p, h, pg in rows("../whole/books.json.gz", OLD["DIGEST"])
        if n == 102 and d == 0
    }
    data = {}
    for path, digest in (
        ("books.json.gz", EARLY),
        ("../whole/books.json.gz", OLD["DIGEST"]),
    ):
        for f, n, b, t, d, p, prep, pg in rows(path, digest):
            if not d and b in BIDS:
                h, lane, setup = paths[f, b]
                assert prep == setup
                if n == 96:
                    left, right = proof_cut(h, lane, doors, orders[f], pg)
                    for a, z, x, y in zip(
                        left[2], right[2], pg, free102[f, b], strict=True
                    ):
                        assert x[: 2 * a] + x[2 * a : 2 * z] + x[2 * a :] == y
            if d != 3:
                continue
            slots = orders[f]
            w = verify(prep, pg, p, t, b, (n, n), f, paths, doors, slots)
            assert w[:p] == bytes.fromhex(free102[f, b][W])[:p]
            item = (f, n, b, t)
            assert item not in data
            data[item] = w
    assert set(data) == {
        (f, n, b, t)
        for f in range(2)
        for n in (96, 102)
        for b in BIDS
        for t in range(25, 43)
    }
    return data


def profiles(data, orders):
    allrows = {}
    for f in range(2):
        for n in (96, 102):
            for b in BIDS:
                answers = []
                for t in range(25, 43):
                    suffix = data[f, n, b, t][2 * t - 1 :]
                    a = register(suffix, orders[f][W])
                    assert bits(suffix) == tuple(int(len(x) > 1) for x in a[:5])
                    answers.append(a)
                    key = (LABELS[b], (t - 25) % 6)
                    assert allrows.setdefault(key, a) == a
                assert answers[:6] * 3 == answers
                flags = tuple(int(len(a[1]) > 1) for a in answers[:6])
                assert R["period"](flags) == 6
    assert len(allrows) == 36
    # Every pair of dates up to five apart has a common future
    # binary question with different certain answers.
    for b in BIDS:
        for i, j in combinations(range(25, 37), 2):
            if j - i <= 5:
                assert any(
                    bits(data[False, 96, b, i + d][2 * (i + d) - 1 :])[1]
                    != bits(data[False, 96, b, j + d][2 * (j + d) - 1 :])[1]
                    for d in range(6)
                )

    def test(row, wait, length=5, groups=True):
        label, j = row
        a = allrows[label, (j + wait) % 6][:length]
        return tuple(int(len(x) > 1) for x in a) if groups else a

    def count(waits, length=5, groups=True):
        return len(
            {tuple(test(row, d, length, groups) for d in waits) for row in allrows}
        )

    assert count((0, 2, 4), 6) == 30 and count((0, 2, 4), 6, False) == 36
    assert count(range(6), 4) < 36 and count(range(6)) == 36
    assert all(count(waits) < 36 for waits in combinations(range(6), 5))
    assert all(
        len(
            {
                tuple(test((label, j), i) for i in range(6))
                for label in set(LABELS.values())
            }
        )
        == 6
        for j in range(6)
    )
    first = Counter(
        next(i for i in range(6) if test(a, i) != test(b, i))
        for a, b in combinations(allrows, 2)
    )
    assert first == {0: 534, 1: 71, 2: 17, 3: 4, 4: 3, 5: 1} and first.total() == 630
    print("First separating delay for each pair", sorted(first.items()))
    for b in REPS:
        print(b, "".join(str(test((LABELS[b], i), 0)[1]) for i in range(6)))
    return allrows


def matched_trials(paths, doors, orders, allrows):
    copies = defaultdict(dict)
    for f, pair, b, t, d, p, prep, pg in rows("matched.json.gz", MATCH):
        assert 96 <= min(pair) <= max(pair) <= 103 and b in REPS
        w = verify(prep, pg, p, t, b, tuple(pair), f, paths, doors, orders[f])
        assert d == (3 if t else 0)
        bucket = copies[f, tuple(pair), b]
        assert t not in bucket
        bucket[t] = w
    observed = Counter()
    for (f, pair, b), records in copies.items():
        free = records.pop(0)
        start = sum(x >= 251 for x in free) - 71
        assert sorted(records) == list(range(start, start + 6))
        observed[f, b, start] += 1
        for t, w in records.items():
            p = 2 * t - 1
            assert w[:p] == free[:p]
            assert bits(w[p:]) == tuple(
                int(len(g) > 1) for g in allrows[LABELS[b], (t - 25) % 6][:5]
            )
    assert observed == {
        (f, b, t): 1 for f in range(2) for b in REPS for t in range(25, 31)
    }
    print("71 free receipts remaining, matched cuts", observed.total())


def cutoffs(data, orders):
    wrong = Counter()
    for f in range(2):
        for n in (96, 102):
            for k in (4, 5, 6):
                for offset in range(1, 7):
                    t = 6 * k + offset
                    words = {b: data[f, n, b, t] for b in BIDS}
                    if offset in (3, 4, 5):
                        i, j = (16, 14) if offset == 5 else (10, 3)
                        assert LABELS[i] != LABELS[j] and words[i] == words[j]
                        continue
                    if offset == 6:
                        cut = 2 * n - 16 + f
                        i, j = 7, 14
                    else:
                        cut = 12 * k + 24 + f
                        i, j = 3, 23
                        for bid, w in words.items():
                            # Include enough of the book to close all groups.
                            pieces = [None]
                            for incoming, ops in groupby(w, key=lambda x: x >= 251):
                                if incoming:
                                    g = tuple(orders[f][W][op - 251] for op in ops)
                                    pieces.extend([g] * len(g))
                            g, h, late = (pieces[6 * k + i] for i in (3, 6, 11))
                            x = len(g) > 1
                            y = 28 in h if x else len(h) > 1
                            z = len(h) > 1 if x else y and len(late) > 1
                            assert (x, y, z) == LABELS[bid]
                            if x and (22 in h) != y:
                                wrong[bid] += 1
                    assert (
                        LABELS[i] != LABELS[j]
                        and words[i][: cut - 1] == words[j][: cut - 1]
                    )
                    book = {}
                    for b, w in words.items():
                        assert book.setdefault(w[:cut], LABELS[b]) == LABELS[b]
    assert wrong == {b: 24 for b in (16, 19, 29, 30, 34, 7, 20)}
    print("Earlier grant dates, sharp contacts 72, 84, 96 plus priority offset")


def longer(data):
    """On fresh copies of the same cuts, retain ten more company bits."""
    for f in (False, True):
        for n in (96, 102):
            classes = {}
            earlier = defaultdict(set)
            later = defaultdict(set)
            for b in BIDS:
                for t in range(25, 37):
                    profile = tuple(
                        bits(data[f, n, b, t + d][2 * (t + d) - 1 :]) for d in range(6)
                    )
                    suffix = data[f, n, b, t][2 * t - 1 :]
                    readings = []
                    for incoming, group in groupby(
                        enumerate(suffix), lambda p: p[1] >= 251
                    ):
                        if incoming:
                            entries = list(group)
                            assert suffix[entries[-1][0] + 1] < 251
                            readings.extend([int(len(entries) > 1)] * len(entries))
                            if len(readings) >= n - 34:
                                break
                    late = tuple(readings[n - 44 : n - 34])
                    assert len(late) == 10
                    assert classes.setdefault((profile, late), (LABELS[b], t)) == (
                        LABELS[b],
                        t,
                    )
                    j = 25 + (t - 25) % 6
                    pair = tuple(readings[n - j - k - 1] for k in (13, 9))
                    answers = earlier if j == t else later
                    answers[LABELS[b], j].add(pair)
            assert len(classes) == 82 and len(set(classes.values())) == 72
            assert len(earlier) == len(later) == 36
            for (code, j), reports in earlier.items():
                # The companion question is identical on both possible inputs.
                k = 1 if code == (1, 1, 0) else 0
                assert {r[k] for r in reports}.isdisjoint(
                    {r[k] for r in later[code, j]}
                )
    print("Longer test, 82 classes resolving all 72 row and date pairs")


def energy():
    # E times a gap in units of pi hbar. Bound using the shortest run.
    # Strict rational bounds on pi suffice for comparing the cases.
    a_low, a_high = (
        Fraction(16, 3) / Fraction(22, 7),
        Fraction(16, 3) / Fraction(314, 100),
    )
    assert 3 * a_low > 3 + a_high and 2 * a_low + Fraction(4, 3) > 3 + a_high
    assert 5 > 3 + a_high > 4
    # Six orthogonal positions of a uniform cycle give energy 5 pi / period.
    assert sum(Fraction(2 * i, 6) for i in range(6)) == 5
    assert 3 + Fraction(16, 3) / Fraction(22, 7) > Fraction(469, 100)


def check():
    doors, slots, hand, _ = B["opening"]()
    orders = (slots, [s[::-1] for s in slots])
    paths = {}
    for f in range(2):
        for b in BIDS:
            h, runs, _ = B["run"](doors, orders[f], hand, (25, b))
            paths[f, b] = h, runs[-1][0], R["pages"](runs)
    data = equal_trials(paths, doors, orders)
    cutoffs(data, orders)
    table = profiles(data, orders)
    longer(data)
    matched_trials(paths, doors, orders, table)
    energy()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
