"""Trace both orientations of the B–W exchange in recorded one-unit trains."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

EXT = (
    Path(__file__).resolve().parents[3] / "experiments/tidal_shape/reply_area/extension"
)
R = run_path(str(EXT / "read.py"))
U, B, W, D, E = range(5)


def trains(row, chart, buyer, logs):
    doors, incoming, ext = chart
    last = [[x for x in bytes.fromhex(w) if x < 3][-1] for w in row["prime"]]
    history, bill = R["train"](chart, last, buyer, 144, logs)
    assert len(set(history)) == (48 if ext == buyer else 144)
    tapes = [iter(bytes.fromhex(w)) for w in logs]
    receipts = Counter()
    for grant in range(1, 145):
        path = [(buyer, None)]
        while True:
            i = path[-1][0]
            j = doors[i][next(tapes[i])]
            if j == len(tapes):
                break
            assert next(tapes[j]) == 3 + incoming[j].index(i)
            receipts[j] += 1
            path.append((j, receipts[j]))
        yield grant, path
    assert all(next(t, None) is None for t in tapes)
    assert [receipts[j] + 144 * (buyer == j) for j in range(5)] == bill


EXAMPLES = {
    (D, U): [(11, 5, 2), (66, 29, 11), (100, 44, 17)],
    (D, D): [(5, 3, 1), (53, 27, 10), (101, 51, 19)],
    (U, U): [(28, 14, 5), (76, 38, 14), (124, 62, 23)],
    (U, D): [(7, 3, 1), (41, 18, 7), (96, 42, 16)],
}


def ratios(edges):
    """Largest inner gap count per enclosing tick of each outer reader."""
    result = {B: F(0), W: F(0)}
    for (outer, i), (inner, j) in edges:
        for (other, k), (back, end) in edges:
            if inner == other and j < k:
                assert outer == back and i < end
                result[outer] = max(result[outer], F(k - j, end - i))
    return result


def dates(word, fixed):
    """One rigid clock. The other uses the maximum of the lower bounds."""
    unit = 184000
    lo, hi = 63999, 529001
    # 3 times each quantity leaves an integer margin for strict order.
    lower = {}
    prev = -(10**10)
    for v, j in word:
        if v == fixed:
            prev = j * 3 * unit
        else:
            lower[j] = prev + 1

    def date(v, k):
        if v == fixed:
            return k * 3 * unit
        return max(x + 3 * (k - j) * (lo if k >= j else hi) for j, x in lower.items())

    times = [date(*s) for s in word]
    assert all(a < b for a, b in zip(times, times[1:]))
    assert hi * lo < unit**2
    return times


def test_dates(word):
    sets = [dates(word, fixed) for fixed in (B, W)]
    sets.append([b + w for b, w in zip(*sets, strict=True)])
    for fixed, times in zip((B, W, None), sets, strict=True):
        for v in (B, W):
            t = [u for (z, _), u in zip(word, times, strict=True) if z == v]
            gaps = [b - a for a, b in zip(t, t[1:])]
            lo, hi = (63999, 529001)
            if fixed == v:
                lo = hi = 184000
            if fixed is None:
                lo += 184000
                hi += 184000
                assert F(hi, lo) < F("2.8751")
            assert 3 * lo <= min(gaps) <= max(gaps) <= 3 * hi


def read(row):
    chart = R["contacts"](row)
    ext = chart[2]
    # Check the proposed common range against independent large purchases.
    m = [
        [F(sum(t < 3 for t in bytes.fromhex(s)), 3 * 144) for s in pay]
        for pay in row["full"]
    ]
    assert m[B][B] + m[W][W] - m[B][W] - m[W][B] == F(79, 144)
    for buyer, logs in zip((U, D), row["trains"], strict=True):
        start, x, y, turn = (U, B, W, D) if buyer == U else (D, W, B, U)
        assert (m[buyer][y], m[buyer][turn]) == (
            F(8 if buyer != ext else 9, 144),
            F(3, 144),
        )
        if buyer != ext:
            assert m[buyer][E] == F(1, 144)
        word, crossings = [], []
        counts = Counter()
        nests = []
        for grant, path in trains(row, chart, buyer, logs):
            word.extend((v, j) for v, j in path if v in (B, W))
            crossings.extend(
                (s, t) for s, t in zip(path, path[1:]) if {s[0], t[0]} == {B, W}
            )
            who, index = zip(*path, strict=True)
            # Keep all receipt dates under two distinct fixed flight prices.
            for e in (-3, 3):
                date = 0
                for step, ((a, _), (b, _)) in enumerate(zip(path, path[1:]), 1):
                    shift = e if {a, b} == {B, W} else 0
                    issue = date + 4 - shift
                    receipt = issue + 4 + shift
                    assert date < issue < receipt == step * 8
                    date = receipt

            for t in range(1, len(path) - 1):
                if who[t : t + 2] != (x, y) or x not in who[t + 2 :]:
                    continue
                end = who.index(x, t + 2)
                assert who[t - 1] == start and index[end] == index[t] + 1
                inside = who[t + 1 : end]
                assert inside in ((y,), (y, turn, y), (y, turn, E, turn, y))
                if len(inside) > 1:
                    assert index[end - 1] == index[t + 1] + 1
                    nests.append((grant, index[t], index[t + 1]))
                counts[len(inside)] += 1

        # A turn at y is followed by its issue to x or to the collector.
        # Only the first order lets a detour return to x.
        def follows(v, a, b):
            line = chart[0][v]
            return line[(line.index(a) + 1) % 3] == b

        far = ext != buyer
        detours = 3 * int(follows(y, turn, x))
        long = int(detours > 0 and far and follows(turn, E, y))
        assert counts == Counter(
            {1: (8 if far else 9) - detours, 3: detours - long, 5: long}
        )
        assert counts.total() == sum(s[0] == y for s, _ in crossings)
        for v in (B, W):
            dates = [i for z, i in word if z == v]
            assert dates == list(range(1, len(dates) + 1))
        if row["sites"][0] == 33:
            assert nests == EXAMPLES[ext, buyer]
        paid = ratios(crossings)
        expected = (F(1), F(23, 8)) if detours else (F(1, 2), F(20, 7))
        assert (paid[x], paid[y]) == expected
        # Keep the laboratory order too. Every adjacent cross-reader pair
        # gives another strict order comparison.
        ordered = ratios([(s, t) for s, t in zip(word, word[1:]) if s[0] != t[0]])
        assert (ordered[x], ordered[y]) == (F(1), F(23, 8))
        test_dates(word)
        yield counts, paid[B], paid[W]


def main():
    R["check"]()
    data = decompress((EXT / "books.json.gz").read_bytes())
    assert (
        sha256(data).hexdigest()
        == "e6e0724d2d59501e392aeccaa7b3147fb6f6b6b7539b1f7007ffdd76fa326b75"
    )
    totals = Counter()
    comparisons = Counter()
    for row in json.loads(data):
        if len(row["sites"]) == 5:
            for counts, b, w in read(row):
                totals.update(counts)
                comparisons[b, w] += 1
    assert sum(comparisons.values()) == 48 and sum(totals.values()) == 408
    assert totals == {1: 348, 3: 52, 5: 8}
    assert comparisons == {
        (F(1), F(23, 8)): 8,
        (F(23, 8), F(1)): 12,
        (F(1, 2), F(20, 7)): 16,
        (F(20, 7), F(1, 2)): 12,
    }
    print("48 trains. Direct and two detours:", totals)
    print("Sharp common spread threshold 23/8. All strict dates pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
