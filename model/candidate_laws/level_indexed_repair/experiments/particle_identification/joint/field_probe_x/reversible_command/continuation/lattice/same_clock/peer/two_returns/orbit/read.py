"""Read F's comparisons, match both payees, and test the phase calibration."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
VERIFY = run_path(str(HERE / "verify.py"))
OLD = run_path(str(HERE.parents[1] / "choice/trine/quarter/check.py"))
BILLS = run_path(str(HERE.parent / "susceptibility/read.py"))
DIGESTS = {
    "feedback": "b1e4c0881d385af66285045408647217ab787d200bd2cdc45fd84d398817cc8b",
    "books": "10c9500b4454cbdcfd36446685e637aecffb6b0402e76b544d6f0b882931aad8",
    "odd": "07afaac5827d7be8f08cc1f0ad2ce032b01cdf9cb2e0f57b62197d36d53cef1f",
}
ORDERS = ("", "FYYF", "YFFY", "FFFF", "f")


def archive(name):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGESTS[name]
    labs = json.loads(raw)
    assert [s["sites"][5] for s in labs] == [663005, 1727667]
    return labs


def read_f(word, doors, p, d, y):
    groups = [(is_in, tuple(g)) for is_in, g in groupby(word, lambda x: x >= 3)]
    pays = []
    for i in range(104):
        (start, incoming), (stop, outgoing) = groups[2 * i : 2 * i + 2]
        assert start and not stop and 2 <= len(outgoing) <= 3
        sources = sorted(doors[1][n - 3] for n in incoming)
        assert sources in (sorted([p, d]), sorted([p, d, y]))
        if i == 0:
            sign = -1 if y in sources else 1
        sent = [doors[0][n] for n in outgoing]
        assert len(set(sent)) == len(sent)
        pays.append((p in sent, d in sent))
    return sign, tuple(pays)


def payees(words, chart, sites):
    p, h, d, s, x, f, y = sites

    def received(u):
        groups = bytes.fromhex(words[str(u)]).split(bytes(range(3)))
        assert not groups[0] and len(groups) >= 106
        query = 3 + chart[u][1].index(f)
        for g in groups[1:105]:
            assert all(3 <= n < 6 for n in g) and len(g) == len(set(g))
            if u == p:
                assert 3 + chart[p][1].index(h) in g
            yield query in g

    return tuple(zip(received(p), received(d), strict=True))


def questions(sign, pays, j):
    """All eight signed answers from the same page. j is one-based."""
    assert 4 <= j <= len(pays) - 2

    def look(k):
        return sign if pays[k - 1][0] != pays[k + 1][1] else -sign

    left, m, r, n = (look(j - i) for i in range(4))
    return sign, left, r, sign * left * r, m, sign * left * m, sign * r * m, n


def prepared(index, native):
    """Compare individual products, including all later turns and both signs."""
    for axis, minus in product(OLD["ENROLLED"], range(2)):
        tickets = tuple(OLD["Q"]["enroll"](axis, minus))
        for v, first in tickets:
            z = first.bit_count() % 2
            for order in ORDERS[:-1]:
                split = v
                for stop in range(len(order) + 1):
                    if stop:
                        for _ in range(1 if order[stop - 1] == "F" else 3):
                            split = OLD["Q"]["rotate"](split)
                    assert index[z, v, order, stop] == native[split, first, 0]
        row = OLD["means"](native, tickets, 0)
        OLD["fit"](row)


def comparison(index, page):
    """Pool opposite poles and test which mixtures F can tell apart."""
    pools, records = {}, {}
    for axis in (0, 1):
        pool = [
            index[first.bit_count() % 2, v, "", 0]
            for minus in (0, 1)
            for v, first in OLD["Q"]["enroll"](axis, minus)
        ]
        assert all(sum(col) == 0 for col in zip(*pool, strict=True))
        records[axis] = Counter(pool)
        pools[axis] = Fraction(sum(row[1] == row[2] for row in pool), len(pool))
    assert pools == {0: Fraction(1, 2), 1: Fraction(1, 4)}
    assert (records[0] - records[1]).total() == 16 and records[0].total() == 64
    uniform = [questions(*page[z, q, ""], 17) for z, q in product(range(2), range(8))]
    for z in range(2):
        initial = Counter(row for row in uniform if row[0] == (-1) ** z)
        assert Counter({row: n * 4 for row, n in initial.items()}) == Counter(
            index[z, v, "", 0] for v, _ in OLD["Q"]["enroll"](0, z)
        )
    chosen = [r for r in uniform if r[1] == 1]
    assert len(chosen) == 8
    assert [sum(r[i] == 1 for r in chosen) for i in (0, 2)] == [2, 4]


def odd_test(page):
    """Compare entire late records of each stream under the two operations."""
    for z, parity in product(range(2), range(2)):
        counts = []
        singles = {}
        for order in ("", "f"):
            paths = [page[z, q, order][1][24:104] for q in range(parity, 8, 2)]
            for door in range(2):
                hist = Counter(tuple(pair[door] for pair in path) for path in paths)
                assert len(hist) == 4 and singles.setdefault(door, hist) == hist
            counts.append(sum(path[0][0] != path[2][1] for path in paths))
            assert all(
                sum(path[j][0] != path[j + 2][1] for path in paths) == counts[-1]
                for j in range(78)
            )
        assert sorted(counts) == [0, 2]
        for q in range(parity, 8, 2):
            old, new = (page[z, q, op][1] for op in ("", "f"))
            assert old[:16] == new[:16] and old[24:] != new[24:]


def reflection(pays):
    """Test a time-even squared difference on F's own receipt clock."""
    joint = tuple(int(pays[k][0]) - int(pays[k + 2][1]) for k in range(24, 102))
    w = tuple(t * t for t in joint)
    if not any(w):
        return False
    assert sum(w[:4]) == 2
    assert Counter(zip(w[:4], w[1:5], strict=True)) == Counter(
        product(range(2), repeat=2)
    )
    # Predict every further sample before counting origins on the later segment.
    assert all(w[k] == 1 - w[k - 2] for k in range(4, len(w)))
    origins = Counter(w[k : k + 4] for k in range(4, 8))
    assert Counter(x[::-1] for x in origins.elements()) == origins
    for k in range(5, len(w) - 6):
        assert Counter(w[k + i : k + i + 4] for i in range(4)) == origins
    for lag in range(69):
        centered = sum((2 * w[k] - 1) * (2 * w[k + lag] - 1) for k in range(4, 8))
        assert centered == (4, 0, -4, 0)[lag % 4]
    return True


def single_history(paid, fired):
    """Compare all four five-group windows before and after, with no wrap."""
    before, after = paid[13:21], paid[25:33]
    rotations = []
    for door in (0, 1):

        def words(block):
            return [tuple(pair[door] for pair in block[j : j + 5]) for j in range(4)]

        a, b = words(before), words(after)
        assert len(set(a)) == 4 and Counter(a) == Counter(b)
        shift = a.index(b[0])
        assert a[shift:] + a[:shift] == b
        rotations.append(shift)
    mismatch = [sum(u[k][0] != u[k + 2][1] for k in range(4)) for u in (before, after)]
    if fired:
        assert mismatch == [0, 2] and sorted(rotations) == [2, 3]
    else:
        assert before == after


def feedback(lab, page, native):
    """Use only the opening sign and paid prefix to partition the runs."""
    sites = lab["sites"]
    p, h, d, s, x, f, y = sites
    chart = {int(u): v for u, v in lab["chart"].items()}
    channels, baseline = {}, {}
    fires = 0
    assert len(lab["runs"]) == 16
    for z, q in product(range(2), range(8)):
        run = lab["runs"][f"{z}{q}auto"]
        sign, paid = read_f(bytes.fromhex(run["words"][str(f)]), chart[f], p, d, y)
        assert paid == payees(run["words"], chart, sites)
        pilot = paid[17:21]
        fired = any(not pilot[k][0] and not pilot[k + 2][1] for k in (0, 1))
        fires += fired
        single_history(paid, fired)
        reported = sign if pilot[0][0] != pilot[2][1] else -sign
        VERIFY["replay"](chart, sites, run, q, z, "auto", fired)
        oldsign, free = page[z, q, ""]
        assert oldsign == sign and free[:21] == paid[:21]
        before = questions(sign, free, 30)
        assert before[1] == reported
        baseline[z, q] = before
        for i, step in enumerate((0, 1, 2, 1, 0)):
            for offset in range(4):
                at = (step + offset) % 4
                row = questions(sign, paid, 30 + 16 * i + offset)
                assert row[(1, 4, 2, 7)[at]] == reported
                assert channels.setdefault((z, q, at), row) == row
        after = channels[z, q, 0]
        assert (after[1] != after[2]) == (fired or before[1] != before[2])
    assert fires == 4
    for i, axis in enumerate((1, 4, 2, 7)):
        for polarity in (1, -1):
            selected = Counter(
                channels[z, q, i] for (z, q), b in baseline.items() if b[1] == polarity
            )
            assert selected.total() == 8
            tickets = OLD["Q"]["enroll"](axis, polarity < 0)
            assert Counter({r: 4 * n for r, n in selected.items()}) == Counter(
                native[v, first, 0] for v, first in tickets
            )
    off = Counter(baseline.values())
    on = Counter(row for (_, _, k), row in channels.items() if k == 0)
    for hist in (off, on):
        assert all(sum(r[i] * n for r, n in hist.items()) == 0 for i in range(8))
    assert [
        sum(n for r, n in hist.items() if r[1] == 1 and r[2] == 1) for hist in (off, on)
    ] == [4, 2]
    assert [sum(n for r, n in hist.items() if r[1] == r[2]) for hist in (off, on)] == [
        8,
        4,
    ]
    assert (off - on).total() == 4
    # In the reduced two-dimensional fit, averaging over four positions
    # cancels transverse components but leaves opposite population biases.
    for pilot, plus in ((1, 8), (-1, 24)):
        rows = [r for (z, q, _), r in channels.items() if baseline[z, q][1] == pilot]
        assert len(rows) == 32 and sum(r[0] == 1 for r in rows) == plus
        assert sum(r[1] - r[2] for r in rows) == sum(r[4] - r[7] for r in rows) == 0


def audit(lab, odd, extra, base, native, prices, multiplier):
    sites = lab["sites"]
    assert sites == odd["sites"]
    p, h, d, s, x, f, y = sites
    chart = {int(u): v for u, v in lab["chart"].items()}
    for u, v in odd["chart"].items():
        assert chart.setdefault(int(u), v) == v
    cycle = VERIFY["cycles"](chart, sites)
    patterns = {tuple(cycle[(r + 2 * k) % 8] for k in range(4)): r for r in range(8)}
    assert [len({w[:i] for w in patterns}) for i in range(1, 5)] == [3, 6, 8, 8]
    page, index = {}, {}
    early = mismatches = steps = 0
    for z, q, order in product(range(2), range(8), ORDERS):
        run = (odd if order == "f" else lab)["runs"][f"{z}{q}{order}"]
        VERIFY["replay"](chart, sites, run, q, z, order)
        sign, pays = read_f(bytes.fromhex(run["words"][str(f)]), chart[f], p, d, y)
        assert sign == (-1) ** z and pays == payees(run["words"], chart, sites)
        page[z, q, order] = sign, pays
        assert pays[:16] == page[z, q, ""][1][:16]
        origin = (q + 9 * z) % 8
        assert patterns[pays[12:16]] == origin
        v = (6, 2, 1, 5)[origin // 2] if origin % 2 == base else 7
        start = questions(*page[z, q, ""], 17)
        assert start == native[v, z, 0]
        if not order:
            early += int(questions(sign, pays, 9) != start)
        if order in ("", "f"):
            assert reflection(pays) == ((origin + int(order == "f")) % 2 == base)
        if order != "f":
            assert index.setdefault((z, v, order, 0), start) == start
        w = 0
        for stop, letter in enumerate(order or "-", 1):
            amt = 0 if letter == "-" else 1 if letter == "f" else 2
            w += amt * prices[int(letter == "Y")]
            r = (origin + multiplier * w) % 8
            cut = 16 * stop if order else 0
            lo = cut + 4 if order else 12
            hi = cut + 16 if stop < len(order) else 104
            assert patterns[pays[lo : lo + 4]] == r
            assert all(sum(col) == 3 for col in zip(*pays[lo : lo + 4], strict=True))
            assert all(pays[k] == cycle[(r + 2 * k) % 8] for k in range(lo, hi))
            if letter == "f":
                mismatches += int((origin - w) % 8 != patterns[pays[24:28]])
            if letter in ("F", "Y"):
                row = questions(sign, pays, cut + 9)
                assert index.setdefault((z, v, order, stop), row) == row
            for j in range(lo + 4, hi - 1):
                split = (
                    (6, 2, 1, 5)[((r + 2 * (j - 1)) % 8) // 2] if r % 2 == base else 7
                )
                assert questions(sign, pays, j) == native[split, z, 0]
                steps += 1
    assert len(lab["runs"]) == 64 and len(odd["runs"]) == 16 and mismatches == 16
    prepared(index, native)
    comparison(index, page)
    odd_test(page)
    assert extra["sites"] == sites
    feedback(extra, page, native)
    return early, steps, mismatches


def check():
    native = OLD["R"]["check"]()
    _, _, _, prices, multiplier = BILLS["check"]()
    results = tuple(
        audit(lab, odd, extra, base, native, prices, multiplier)
        for lab, odd, extra, base in zip(
            archive("books"), archive("odd"), archive("feedback"), (1, 0), strict=True
        )
    )
    assert results == ((2, 5152, 16), (3, 5152, 16))
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
