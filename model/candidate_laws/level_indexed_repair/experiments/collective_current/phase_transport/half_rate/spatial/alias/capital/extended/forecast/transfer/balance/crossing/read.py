"""Trace differences in payments, including the responses hidden from the readers."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().parents[1] / "read.py"))
A, Q = R["A"], R["Q"]


def observations():
    raw = decompress(A["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    cases = iter(json.loads(raw))
    free = Q["load"]()
    layouts = {n: Q["LAB"]["layout"](n) for n in (202, 5)}
    for n, scan, key, initial, marks in A["openings"]():
        _, readers, rings, chart, _ = layouts[n]
        books, _ = Q["validate_release"](chart, rings, key, free[f"{n}/{scan}"][key])
        start = dict(zip(sorted(chart), initial, strict=True))
        for k in (1, len(marks)):
            prefix = R["T"]["CHECK"](chart, books, marks[k - 1][0], readers[1], k)
            bits = []
            for (u, c, _, _), ring in zip(readers[1:], rings[1:], strict=True):
                last = next(
                    list(g)
                    for inc, g in groupby(reversed(prefix[u]), lambda a: a >= 3)
                    if inc
                )
                b = ring[-2]
                bits += [
                    int(3 + chart[u][1].index(c) in last),
                    R["at_cut"](prefix[b], start[b])[0] - 1,
                ]
            assert set(bits) <= {0, 1}
            row = next(cases)
            assert row[:4] == [n, scan, key, k]
            c = readers[1][1]
            left_start = R["at_cut"](prefix[c], start[c])
            copies = []
            for history, _ in row[4]:
                steps = []
                rest, door = left_start
                for record in history:
                    frame = R["frame"](chart, record)  # checks both ends and payloads
                    assert all(
                        (v % 2 != len(steps) % 2) == (a % 8 >= 3)
                        for v, page in frame.items()
                        for a in page
                    )
                    if len(steps) % 2:
                        issued = frame[c]
                        assert len(issued) == min(3, rest)
                        for op in issued:
                            assert op % 8 == door
                            door = (door + 1) % 3
                        rest -= len(issued)
                        assert rest == 0
                    else:
                        rest += len(frame[c])
                    steps.append(
                        {
                            v: tuple(chart[v][a % 8 >= 3][(a % 8) % 3] for a in page)
                            for v, page in frame.items()
                        }
                    )
                assert len(steps) == 20
                copies.append(steps)
            yield readers, rings, bits, copies
    assert next(cases, None) is None


def route(base, changed, start, path):
    # Every arrow is an extra issue in this block, also seen by its recipient.
    for t, (v, w) in enumerate(zip(path, path[1:]), start):
        assert v % 2 == t % 2 and w % 2 != t % 2
        assert w not in base[t][v] and w in changed[t][v]


def check():
    delays, armed, joint = Counter(), Counter(), Counter()
    assert A["FOUR"] == ((0, 0), (1, 0), (0, 1), (1, 1))
    for readers, rings, bits, copies in observations():
        (_, _, w, _), (u, c, p, s), (r, d, _, _) = readers
        _, _, x, h, i, a, b, _ = rings[1]
        g, e = rings[2][-3:-1]
        z, y, zr, yr = bits
        free, left, right, both = copies
        for steps in copies:
            for step in steps:
                assert step[u] and step[r]

        def word(steps, v):
            return [step[v] for step in steps[1::2]]

        def first(base, other):
            return next(
                (
                    m
                    for m, (v, q) in enumerate(zip(word(base, u), word(other, u)), 1)
                    if v != q
                ),
                0,
            )

        # The first new payment to U in the absence of left funding.
        pulse = [yr, 1 - zr, 1, 1]
        drive = [e, g, x, c]
        candidates = []
        always_blocked = not z and y
        for j, hit in enumerate(pulse):
            if hit and (z or not y):
                tail = [b, c, u] if y else [x, h, i, a, b, c, u]
                candidates.append((2 * j + (3 if y else 5), 4 * j, drive + tail))
            z, y = 1 - y, 1 - z
        delay = min((m for m, _, _ in candidates), default=0)
        assert first(free, right) == delay
        if always_blocked:
            assert delay == 0
            route(free, right, pulse.index(1) * 4, drive + [b])
            assert all(
                (c in t[b]) == (c in v[b]) for t, v in zip(free[::2], right[::2])
            )
        for m, t, path in candidates:
            if m == delay:
                route(free, right, t, path)
        delays[delay] += 1

        # At the armed companion, an extra payment to U requires two arrivals.
        echo = [0, yr * (1 - z), yr * (1 - z) or (1 - zr), 1]
        for j, (f, returning) in enumerate(zip(pulse, echo, strict=True)):
            t = 4 * j
            if f:
                route(left, both, t, drive)
            if returning:
                route(left, both, t - 1, [c, b, w, b, c])
            assert left[t + 2][c] == (u,) and left[t + 3][c] == (x,)
            assert sorted(both[t + 2][c]) == sorted([u] + [x] * f + [b] * returning)
            assert both[t + 3][c] == (x,) + (b,) * (f or returning) + (u,) * (
                f * returning
            )
            joint[f, returning] += 1
            if f * returning:
                break
        m = 2 * j + 2
        assert first(left, both) == m
        assert left[2 * m - 1][u] == (p,) and set(both[2 * m - 1][u]) == {c, p}
        armed[m] += 1

        # Left grant alone. Then add it to the already funded right arm.
        assert all(o[e] == funded[e] for o, funded in zip(free, left))
        assert word(free, r) == word(left, r) and word(right, r) == word(both, r)
        route(right, both, 2 * m, [u, p, e, d, e])
        assert all((r in t[d]) == (r in v[d]) for t, v in zip(right[1::2], both[1::2]))
        for k, payers in enumerate(word(both, u), 1):
            expected = (s, p)[k % 2 == 0]
            clocks = set(payers) & {s, p}
            if k == m + 3:
                assert clocks == {p, s}
            elif k >= m + 4:
                assert clocks == {s, p} - {expected}
            else:
                assert clocks == {expected}
    assert delays == {0: 128, 3: 64, 5: 160, 7: 96, 9: 64}
    assert armed == {4: 64, 6: 256, 8: 192}
    assert joint == {(0, 0): 448, (1, 0): 640, (0, 1): 64, (1, 1): 512}
    print("Right alone", delays, "with left", armed, "two inputs", joint)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
