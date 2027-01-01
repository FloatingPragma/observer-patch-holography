"""Two loop circulations in the ordered past of a local intake. No scheduler dates."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path

SOURCE = (
    Path(__file__).resolve().parents[1] / "same_clock/peer/two_returns/orbit/source"
)
DIGEST = "529d8abe5a77caa5ba10ad0486cdf199ab01bbcff1d1576206fb73bbe6632586"
WINDOW = range(40, 80)
PULSES = {2: "one", 4: "two", 8: "four"}


def faces(chart, sites):
    p, h, d, _, _, f, _ = sites
    ((u, v),) = [
        (u, v) for u in chart[d][0] for v in chart[h][0] if u != f and v in chart[u][0]
    ]
    central = (p, f, d, u, v, h)

    def complete(path):
        if len(path) == 6:
            if d in chart[path[-1]][0]:
                yield path
            return
        for w in chart[path[-1]][0]:
            if w in chart and w not in path and w not in central:
                yield from complete(path + (w,))

    (adjacent,) = complete((d, u))
    return central, adjacent


def tickets(chart, books):
    """The n-th debit through a door matches the n-th opposite credit."""
    issued = defaultdict(list)
    received = Counter()
    for i, word in books.items():
        for n, op in enumerate(word, 1):
            if op < 3:
                j = chart[i][0][op]
                if j >= 0:
                    issued[i, j].append(n)
            else:
                received[chart[i][1][op - 3], i] += 1
    assert received == Counter({k: len(v) for k, v in issued.items()})
    return issued


def project(chart, books, issued, loops, reader):
    """Minimum set of local prefixes closed under earlier entries and sender issues."""
    end = Counter()
    debits, credits = Counter(), Counter()

    def include(n):
        todo = [(reader, n)]
        while todo:
            i, stop = todo.pop()
            if stop <= end[i]:
                continue
            for op in books[i][end[i] : stop]:
                if op < 3:
                    debits[i, chart[i][0][op]] += 1
                else:
                    j = chart[i][1][op - 3]
                    todo.append((j, issued[j, i][credits[j, i]]))
                    credits[j, i] += 1
            end[i] = stop
        assert end[reader] == n

    def circulation(face):
        return sum(
            debits[i, j] - debits[j, i] for i, j in zip(face, face[1:] + face[:1])
        )

    rows = books[reader].split(bytes(range(3)))
    assert not rows[0] and len(rows) > 80
    n = 0
    values = {}
    for q in range(1, 80):
        assert all(c >= 3 for c in rows[q])
        n += 3 + len(rows[q])
        if q in WINDOW:
            include(n)
            values[q] = tuple(map(circulation, loops))
    return values, end


def measure(lab, chart, loops, name):
    p, _, d, _, _, f, _ = lab["sites"]
    books = {int(k): bytes.fromhex(w) for k, w in lab["runs"][name]["words"].items()}
    issued = tickets(chart, books)
    dp, de = project(chart, books, issued, loops, d)
    pp, pe = project(chart, books, issued, loops, p)
    code = 3 + chart[d][1].index(f)
    groups = books[d].split(bytes(range(3)))
    paid = {q: int(code in groups[q]) for q in WINDOW}
    # For the matched-local-history control, cover both readers' longest prefixes.
    prefixes = {}
    for v in loops[1]:
        raw = books[v][: max(de[v], pe[v])]
        assert v != d or len(raw) == sum(3 + len(row) for row in groups[1:80])
        if v == d:
            filtered = raw.replace(bytes([code]), b"")
            prefixes[v] = filtered, len(filtered)
        else:
            prefixes[v] = books[v], len(raw)
    return dp, pp, paid, prefixes


def compare(blank, test, dose, stats):
    db, pb, fb, old = blank
    dt, pt, ft, new = test
    for site in old:
        # Compare both local books through the longer prefix used by either reader.
        left, n = old[site]
        right, m = new[site]
        end = max(n, m)
        assert len(left) >= end and left[:end] == right[:end]
    signal = {}
    for q in WINDOW:
        a = dt[q][0] - db[q][0]
        b = dt[q][1] - db[q][1]
        assert (a, b) == (ft[q] - fb[q], 0)
        stats["changed at P", dose] += int(pb[q][1] != pt[q][1])
        signal[q] = a * a + b * b

    # Direct entries, including the ninth. No wraparound from the first cycle.
    training = tuple(signal[q] for q in range(40, 44))
    expected = {2: (0, 0, 1, 1), 4: (0, 1, 0, 1), 8: (0, 0, 0, 0)}[dose]
    assert training in {expected[j:] + expected[:j] for j in range(4)}
    assert all(signal[q] == training[q % 4] for q in range(44, 68))
    for q in range(68, 80):
        assert signal[q] == training[q % 4]
        stats["reserved"] += 1
    # All integer spacings modulo the measured period. Use the later interval.
    if dose != 8:
        for stride in range(1, 5):

            def lag(j):
                return sum(
                    (2 * signal[q] - 1) * (2 * signal[q + j * stride] - 1)
                    for q in range(68, 72)
                )

            first, second = lag(1), lag(2)
            assert (first, second) in ((0, -4), (-4, 4), (4, 4))
            assert (first == 4) == (stride % (4 if dose == 2 else 2) == 0)
            if first == 4:
                assert all(
                    signal[q] == signal[q + stride] for q in range(68, 80 - stride)
                )
    for start in (40, 68):

        def paths(offset, reverse=False):
            return Counter(
                tuple(
                    signal[q + offset + j]
                    for j in (reversed(range(8)) if reverse else range(8))
                )
                for q in range(start, start + 4)
            )

        assert paths(0) == paths(1) == paths(0, True)
        if dose == 8:
            continue
        # Mean 1/2, so twice the centered reading is a unit sign.
        z = {q: 2 * v - 1 for q, v in signal.items()}
        corr = tuple(
            sum(z[q] * z[q + lag] for q in range(start, start + 4)) for lag in range(5)
        )
        assert corr == {2: (4, 0, -4, 0, 4), 4: (4, -4, 4, -4, 4)}[dose]


def check():
    raw = decompress((SOURCE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    stats = Counter()
    support = defaultdict(set)
    for lab in json.loads(raw):
        chart = {int(i): row for i, row in lab["chart"].items()}
        loops = faces(chart, lab["sites"])
        for key in sorted({name[:2] for name in lab["runs"]}):
            blank = measure(lab, chart, loops, key + "free")
            for q, pair in blank[0].items():
                support[q].add(sum(v * v for v in pair))
            for dose, setting in PULSES.items():
                test = measure(lab, chart, loops, key + setting)
                compare(blank, test, dose, stats)
            stats["openings"] += 1
    assert support[40] == {2, 5, 8} and support[43] == {10, 13}
    assert stats["openings"] == 32 and stats["reserved"] == 1152
    assert [stats["changed at P", d] for d in PULSES] == [336, 336, 0]
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
