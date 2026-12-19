"""Check all reference clocks by propagating sets of origin bits through the slots."""

import json
from functools import reduce
from operator import and_

from ...chime import sphere
from .. import records
from . import read


def contacts(info, tape):
    """Process an exposed head at each end. Retain a second list of transfers."""
    n = len(info["faces"])
    words = sphere._codes(info).reshape(n, -1, 3).tolist()
    full, active = [], []
    for t, peers in enumerate(tape["lab"].tolist()):
        calls, moves = [], []
        slot = [0] * n
        stack = list(range(n))
        while stack:
            i = stack.pop()
            s = slot[i]
            if s == 3:
                continue
            j = peers[i][s]
            r = slot[j]
            if r == 3 or peers[j][r] != i:
                continue
            x, y = words[i][t][s], words[j][t][r]
            assert x // 27 == y // 9 % 3 and y // 27 == x // 9 % 3
            assert x // 3 % 3 == y % 3 and y // 3 % 3 == x % 3
            calls.append((i, j))
            if x // 27 != x // 3 % 3:
                moves.append((i, j))
            slot[i] += 1
            slot[j] += 1
            stack.extend([i, j])
        assert slot == [3] * n
        full.append(calls)
        active.append(moves)
    return full, active


def spread(bits, edges):
    for i, j in edges:
        bits[i] = bits[j] = bits[i] | bits[j]


def first(calls, n, reverse):
    T = len(calls)
    bits = [1 << i for i in range(n)]
    full = (1 << n) - 1
    times = [None] * n
    for t in reversed(range(T)) if reverse else range(T):
        spread(bits, reversed(calls[t]) if reverse else calls[t])
        for i, b in enumerate(bits):
            if b == full and times[i] is None:
                times[i] = t if reverse else t + 1
        if all(b == full for b in bits):
            break
    return times


def cover(calls, n, t, r):
    """Which clocks have a path to every station cut and back within r?

    For each station use any one of its cuts between the two reference labels.
    Take a union over cuts and an intersection over stations.
    """
    section = calls[max(t - r, 0) : t + r]
    back = [[1 << i for i in range(n)]]
    for visit in reversed(section):
        bits = back[-1].copy()
        spread(bits, reversed(visit))
        back.append(bits)
    joined = [0] * n
    bits = [1 << i for i in range(n)]
    for k, reverse in enumerate(reversed(back)):
        if k:
            spread(bits, section[k - 1])
        for i, b in enumerate(bits):
            joined[i] |= b & reverse[i]
    return reduce(and_, joined)


def check(first, last, row):
    if first is None or last is None:
        assert row is None
        return
    assert (first, last) == (row["first"], row["last"])
    assert ("span" in row) == (last > first)
    if last <= first:
        return
    d, r, s = last - first, row["r"], row["s"]
    assert row["span"] == d
    assert row["triangular"] == 2 * ((r * r + s * s) / d**2)
    assert row["uniform"] == (r + s) / d
    assert row["extra_radius"] == max(0, (d - r - s) / 2)
    expected = 0 if d <= r + s else 1 - r * r / (d - s) ** 2
    assert abs(row["outside"] - expected) < 1e-12


def verify(info, tape, panel):
    n, T = len(info["faces"]), info["passes"]
    for key, calls in zip(("all", "moves"), contacts(info, tape)):
        windows = {}
        rows = panel[key]["origins"]
        assert len(rows) == n
        for i, (lo, hi, row) in enumerate(
            zip(first(calls, n, False), first(calls, n, True), rows)
        ):
            check(lo, hi, row)
            if not row or "span" not in row:
                continue
            for t, r in ((lo, row["r"]), (hi, row["s"])):
                assert r > 0
                for radius in (r, r - 1):
                    if (t, radius) not in windows:
                        windows[t, radius] = cover(calls, n, t, radius)
                    # The claimed radius covers every station. One less fails.
                    assert bool((windows[t, radius] >> i) & 1) == (radius == r)
    # Commitments propagate one hop per version, irrespective of slot order.
    bits = [1 << i for i in range(n)]
    earliest = [None] * n
    for t in range(1, T + 1):
        bits = [
            bits[i] | bits[a] | bits[b] | bits[c]
            for i, (a, b, c) in enumerate(info["neighbors"])
        ]
        for i, b in enumerate(bits):
            if b == (1 << n) - 1 and earliest[i] is None:
                earliest[i] = t
    for r, row in zip(earliest, panel["versions"]["origins"], strict=True):
        check(r, None if r is None else T - r, row)
        if row and "span" in row:
            assert row["r"] == row["s"] == r


def test_all_clocks():
    data = json.loads((read.HERE / "bounds.json").read_bytes())
    assert data["manifest"] == records.booking.digest(read.ROOT / "manifest.json")
    seen = set()
    for name, info, tape in records.cases(read.ROOT):
        verify(info, tape, data["cases"][name])
        seen.add(name)
    assert len(seen) == len(data["cases"]) == 12
