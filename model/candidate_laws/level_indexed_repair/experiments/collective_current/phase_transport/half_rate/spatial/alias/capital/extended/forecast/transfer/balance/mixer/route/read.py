"""Match changed payments in the simultaneous two-grant experiment."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parents[1]
A = run_path(str(HERE / "acquire.py"))
R = run_path(str(HERE.parent / "read.py"))
Q = A["Q"]
DIGEST = "f37d6cf6fbd74036181fee5b96de1a822babae8a2129ced55875b543b06be91c"


def bit_inputs(cut, readers, rings, chart):
    def latest(v):
        return next(
            {chart[v][1][q % 8 - 3] for q in chunk}
            for inc, chunk in groupby(reversed(cut[v]), lambda q: q % 8 >= 3)
            if inc
        )

    left, z, r = [int(c in latest(u)) for u, c, _, _ in readers]
    y = len(latest(rings[1][6])) - 1
    assert y in (0, 1)
    return left, z, y, r


def signal(steps, d):
    return [bytes.fromhex(step.get(str(d), "")) for step in steps]


def detector(steps, d, chart):
    groups = [
        (inc, tuple(group))
        for inc, group in groupby(b"".join(signal(steps, d)), lambda q: q % 8 >= 3)
    ]
    return [
        frozenset(chart[d][1][q % 8 - 3] for q in group)
        for inc, group in groups[:-1]
        if inc
    ]


def edges(steps, chart):
    # Each selected transfer is present in both the payer and receiver books.
    result = []
    for block in steps[:22]:
        frame = R["frame"](chart, block)
        result.append(
            {
                (w, chart[w][0][d])
                for w, page in frame.items()
                for d in (q % 8 for q in page)
                if d < 3 and chart[w][0][d] in chart
            }
        )
    return result


def chains(old, new, first, last, d):
    """All walks to D with one added internal payment per consecutive service."""
    prev = None
    for k in range(first - 1, last):
        now = defaultdict(set)
        for x, y in new[k] - old[k]:
            for path in [(x,)] if prev is None else prev[x]:
                now[y].add((*path, y))
        prev = now
    return prev[d]


def trace(rings, z, y, r):
    d = rings[0][2]
    u, c, x, h, t, v, b, _ = rings[1]
    ur, cr, xr, hr, tr, vr, br, _ = rings[2]

    # The parts between C and B can differ by two four-transfer loops.
    def suffix(a, f, g):
        return (
            (cr, ur, cr, br) * a
            + (vr, x, c)
            + (x, h, t, v) * f
            + (b,)
            + (c, u, c, b) * g
            + (v, d)
        )

    sign = {(start, cr, ur, cr, br) + suffix(0, z, 1 - y) for start in (ur, br)}
    head = (xr,) + (cr, xr) * (1 - r) + (hr, tr, vr, br)
    if z and not y:
        variants = [(1, 1, 0), (0, 1, 1)]
    elif not z and y:
        variants = [(0, 0, 0)]
    else:
        variants = [(1, 0, 0), (0, int(z == r), int(z != r))]
    added = {head + suffix(*p) for p in variants}
    return sign, added


def gate(chart, rings, readers, cut, start, steps, r, grant):
    _, c, _, _, _, v, b, _ = rings[2]
    w = readers[1][2]
    wire = (w, c, v)
    page = signal(steps, b)
    for k in (4, 8):
        # At 4 the length depends on the right bit. At 8 the control swaps.
        m = r if k == 4 else 1 - r
        payers = {w, v} if not m else {w}
        if grant and (k == 8 or r):
            payers = set(wire)
        prior = cut[b] + b"".join(page[: k - 1])
        n, door = R["at_cut"](bytes(q % 8 for q in prior), start[b])
        assert n == 0 and chart[b][0][door] == w
        assert all(q % 8 >= 3 for q in page[k - 1])
        assert {chart[b][1][q % 8 - 3] for q in page[k - 1]} == payers
        assert tuple(chart[b][0][q % 8] for q in page[k]) == wire[: len(payers)]


def audit():
    raw = decompress(A["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    trials = iter(json.loads(raw))
    free = Q["load"]()
    layouts = {n: Q["LAB"]["layout"](n) for n in (202, 5)}
    swaps = defaultdict(dict)
    arrival = Counter()
    later = Counter()
    for n, scan, key, initial, marks in A["openings"]():
        _, readers, rings, chart, _ = layouts[n]
        books, _ = Q["validate_release"](chart, rings, key, free[f"{n}/{scan}"][key])
        d, w, _, _ = A["roles"](rings)
        c, v = rings[0][1], rings[1][5]
        start = dict(zip(sorted(chart), initial, strict=True))
        for k, (lengths, _) in enumerate(marks, 1):
            *labels, branches = next(trials)
            assert labels == [n, scan, key, k]
            cut = R["T"]["CHECK"](chart, books, lengths, readers[1], k)
            left, z, y, r = bit_inputs(cut, readers, rings, chart)
            m = 1 - z + y
            assert m == {"-": 0, "f": 1, "o": 1, "b": 2}[key[1]]
            assert (left == r) == (key[0] == key[2])
            assert A["FOUR"] == ((0, 0), (1, 0), (0, 1), (1, 1))
            for (_, g), steps in zip(A["FOUR"], branches, strict=True):
                assert len(steps) == 40
                gate(chart, rings, readers, cut, start, steps, r, g)
            # A right grant adds the first changed receipt from V alone.
            a = 5 - m - r
            when = 4 * a + 2
            observed = detector(branches[-1], d, chart)
            expected = [{c}] * left + [{v, w, c}] * a + [{v}, {c, w}] * 20
            assert len(observed) >= 10 and observed[:10] == expected[:10]
            for j, (x, t) in enumerate(zip(observed, expected), 1):
                if x != t:
                    assert (n, k) == (5, 4)
                    later[j] += 1
                    break
            assert detector(branches[1], d, chart)[:7] == [{c}] * left + [{v, w, c}] * (
                7 - left
            )
            old, new = [signal(branches[p], d) for p in (1, 3)]
            assert old[: when - 1] == new[: when - 1] and not old[when - 1]
            assert [q % 8 for q in new[when - 1]] == [3 + chart[d][1].index(v)]
            before, after = [edges(branches[p], chart) for p in (1, 3)]
            assert before[: 2 * (1 - r)] == after[: 2 * (1 - r)]
            _, added = trace(rings, z, y, r)
            assert chains(before, after, 3 - 2 * r, when, d) == added
            arrival[when] += 1
            pair = swaps[n, scan, k, key[:2]]
            assert r not in pair
            pair[r] = (z, y, cut[d], branches)
    assert next(trials, None) is None and len(swaps) == 160
    for (n, _, _, _), pair in swaps.items():
        _, _, rings, chart, _ = layouts[n]
        d = rings[0][2]
        z, y, prefix, b0 = pair[0]
        assert pair[1][:3] == (z, y, prefix)
        b1 = pair[1][3]
        when = 18 - 4 * (1 - z + y)
        sign, _ = trace(rings, z, y, 1)
        for (_, grant), old, new in zip(A["FOUR"], b0, b1, strict=True):
            a, b = signal(old, d), signal(new, d)
            if not grant:
                assert a == b
                continue
            assert a[: when - 1] == b[: when - 1] and a[when - 1] != b[when - 1]
            assert chains(edges(old, chart), edges(new, chart), 1, when, d) == sign
    assert arrival == {10: 40, 14: 120, 18: 120, 22: 40}
    assert later == {12: 2, 13: 8, 14: 12, 15: 8, 16: 2}
    print("First extra payment at D by service", dict(arrival))
    print("Right-bit pairs at each funding choice", len(swaps))
    print("First later departure by closed intake", dict(later))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
