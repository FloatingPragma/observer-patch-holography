"""Apply Mostaque's record criterion to the continuing Y,Y,F,F grant schedule."""

from collections import defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path

cycle = run_path(str(Path(__file__).resolve().parents[1] / "wheel.py"))["cycle"]


def trace(branch, phase, extra, driven):
    """Start just before intake 30. Grants are indexed by P's ordinary intakes."""
    states, step = branch
    z = states[phase]
    rows = {}
    for t in range(30, 89):
        z, rows[t] = step(z)
        q, r, i, j = z
        if driven:
            q += (t - 30) % 8 in (2, 3)
            r += (t - 30) % 8 in (0, 1)
        if t == 48:
            q += extra
        z = q, r, i, j
    return rows


def build(sites, chart, stable):
    """No archive answers or preparation choices enter the table."""
    p, h, d, s, x, f, y = sites
    slow = cycle(chart, p, s, x, 1)
    fast = cycle(chart, p, f, y, 2)
    offsets = {662994: (2, 8), 1728332: (0, 8)}[p]
    index = defaultdict(set)
    rivals = defaultdict(set)
    singles = [dict() for _ in range(16)]
    failed = set()
    for size in (0, 1, 2, 3, 24, 25, 26, 27):
        doors = [chart[p][0][k % 3] for k in range(size)]
        nf, nh, ns = (doors.count(u) for u in (f, h, s))
        times = (*range(41, 49), *range(81 - nh, 89 - nh))
        a = [trace(slow, i, ns, False) for i in range(8)]
        b = [trace(fast, i, nf, True) for i in range(8)]
        for left, right in product(a, b):
            totals = tuple(1 + left[t][0] + right[t][0] for t in times)
            assert totals[:8] not in stable and totals[8:] not in stable
            bits = tuple(right[t][1] for t in times)
            count = sum(right[t][0] for t in range(58 - nh, 66 - nh))
            assert count == 7 + (size >= 24)
            record = totals, tuple(bits[i] for i in offsets), count
            index[record].add((40 - nh, nf, nh, ns))
            rivals[totals, bits].add(size)
            for k, seen in enumerate(singles):
                if seen.setdefault((totals, bits[k], count), size) != size:
                    failed.add(k)
    assert len(failed) == 16 and any(len(v) > 1 for v in rivals.values())
    assert len(index) == {662994: 506, 1728332: 466}[p]
    assert all(len(v) == 1 for v in index.values())

    def read(first, last, answer, from_fast):
        bits = tuple(answer(k) for k in offsets)
        count = sum(from_fast(q) for q in range(58, 66))
        (result,) = index[first + last, bits, count]
        return result

    return read


def verify_opening(sites, chart, key, doors, intake, y_bits):
    """After inference, check each continuing arm, including entry to its cycle."""
    p, h, d, s, x, f, y = sites
    n, k = int(key[1]), int(key[2])
    for middle, leaf, rate in ((s, x, 1), (f, y, 2)):
        branch = cycle(chart, p, middle, leaf, rate)
        states, step = branch
        z = (0, 0, 0, 0)
        for t in range(1, 30):
            z = step(z)[0]
            q, r, i, j = z
            if t == 22:
                if middle == s:
                    q, r = q + k, r + n - k
                else:
                    r += 1
            if t == 23 and middle == f and key[0] == "W":
                q += 1
            z = q, r, i, j
        (phase,) = (a for a, candidate in states.items() if z == candidate)
        path = trace(branch, phase, doors.count(middle), middle == f)
        given = 3 + chart[p][1].index(middle)
        for t, (paid, back, _) in path.items():
            assert (given in intake[t - 1]) == paid
            if middle == f:
                assert back == y_bits[t - 1]
