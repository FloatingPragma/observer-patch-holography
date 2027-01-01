"""Agreement of adjacent clocks from matched tickets and the three neighbouring books."""

from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "pair_time.py"))
SEATS = {1: (84, 87, (2, 37, 156)), 2: (282, 267, (2, 24, 584))}


def load(name):
    return json.loads(gzip.decompress((HERE / (name + ".json.gz")).read_bytes()))


def local(raw, charts, lane):
    """Check all subintervals by bounding the range of the cumulative error."""
    slots = [b % 8 - 3 for b in bytes.fromhex(raw) if b % 8 >= 3]
    assert slots[:3] == [0, 1, 2]
    assert len(charts) == 3
    for slot, marks in enumerate(charts):
        assert len(marks) == len(slots) and marks == sorted(marks)
        errors = [0]
        n = 0
        for source, mark in zip(slots, marks, strict=True):
            n += source == slot
            assert 0 <= 3*n - mark <= 5
            errors.append(mark - 3*n + 3*lane*int(n > 0))
        assert max(errors) - min(errors) <= (2 if lane else 5)
    return [0] + [i + sum(m) for i, m in enumerate(zip(*charts, strict=True), 1)]


def verify_pair(seed, level, pair, evidence):
    totals = Counter()
    sites = (0, 7 if level else 11)
    for h in (0, 1):
        a, b = [P["Reader"](pair[k]) for k in (h, 1-h)]
        cases = []
        counts = P["measure"](a, b, routes=cases)
        saved, witnesses = evidence[h]
        assert dict(counts) == saved
        for (request, answer, mark, active), item in zip(cases, witnesses, strict=True):
            assert item[:4] == [request, answer, mark, active]
            path = item[4]
            assert len(path) == 5 and path[0][0] == sites[h]
            assert all(row[0] not in sites for row in path[1:])
            assert all(incoming[4] < outgoing[3] for incoming, outgoing in zip(path, path[1:]))
            assert request < path[0][3] and path[-1][4] < answer
            assert a.credit[path[0][3]] == mark == b.mark(answer)
            assert a.word[path[0][3]] % 8 == path[0][1]
            assert b.word[path[-1][4]] % 8 >= 3
        totals.update(counts)
    return totals


def complete():
    pairs = load("pair_time")
    seats = load("nearby")
    results = {1477: Counter(), 74831: Counter()}
    keys = product(results, range(3), (False, True))
    for key, row, controls in zip(keys, pairs, seats, strict=True):
        seed, level, reverse, digest, pair, evidence = row
        assert (seed, level, reverse) == key and len(bytes.fromhex(digest)) == 32
        assert controls[:4] == row[:4]
        results[seed].update(verify_pair(seed, level, pair, evidence))
        for lane, ((_, slot, raw, stamps), charts) in enumerate(zip(pair, controls[4], strict=True)):
            assert charts[slot] == stamps
            local(raw, charts, lane)
        # Ordered by receiver priority, the first two partners to jump after
        # A receipt 1 agree at 1 and 3, yet give different answers at 2.
        assert [x[:4] for x in controls[4][0]] == [[3, 3, 3, 6], [0, 3, 3, 3], [0, 0, 3, 3]]
    return results


def triple(pair, numbers):
    """Only clock readings through issue and acceptance on each selected contact."""
    times = [local(item[2], item[3], h) for h, item in enumerate(pair)]
    a, b = [P["Reader"]([door, slot, raw, m[slot]]) for door, slot, raw, m in pair]
    rows = []
    for side, n in zip((1, 0, 1), numbers, strict=True):
        s, r = (b, a) if side else (a, b)
        p, q = s.sent[n-1], r.received[n-1]
        assert s.word[p] >> 3 == r.word[q] >> 3
        i, j = s.credit[p], r.credit[q]
        assert r.mark(q) == i and min(i, j) >= 3
        rows.append([[i, times[side][i]], [j, times[1-side][j]]])
    return rows


def exclusions(rows):
    (b, a), (c, d), (f, e) = rows
    ae, be = c[0] - a[0], d[0] - b[0]
    al, bl = e[0] - c[0], f[0] - d[0]
    assert min(ae, be, al, bl) > 4
    broad = (4*bl-6)*(4*ae-15) >= (4*be+6)*(4*al+15)
    exact = (f[1]-d[1])*(c[1]-a[1]) >= (d[1]-b[1])*(e[1]-c[1])

    def components(x, y):
        return y[0]-x[0], (y[1]-y[0]) - (x[1]-x[0])

    corners = [x*y - z*w
               for x, z in zip(components(a, c), components(c, e), strict=True)
               for y, w in zip(components(d, f), components(b, d), strict=True)]
    return broad, exact, min(corners) >= 0


def reserved():
    keys = product(SEATS, (1477, 74831, 93313, 93314), (False, True))
    for key, row in zip(keys, load("same_six"), strict=True):
        seed, level, reverse, digest, pair, recorded = row
        assert (level, seed, reverse) == key and len(bytes.fromhex(digest)) == 32
        numbers = SEATS[level][2]
        observed = triple(pair, numbers)
        for actual, expected in zip(recorded, observed, strict=True):
            assert [r[:2] for r in actual] == expected
            assert actual[1][2] > actual[0][2]
        yield key, exclusions(observed)
        if key == (2, 93314, True):
            assert exclusions(triple(pair, (2, 25, 584)))[2]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(complete())
    print(Counter((s == 1477, flags) for (_, s, _), flags in reserved()))
