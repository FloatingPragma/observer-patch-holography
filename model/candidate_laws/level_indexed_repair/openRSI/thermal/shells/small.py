"""Test local clock inputs on the eighteen early purchases. See SMALL.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = (96, 288, 189, 279, 648, 409, 579, 216)
SLOPE = (12, 36, 9, -9, -36, 17, -17, -12)


def past(paid, event):
    """Latest signed ordinal at each site, including the event itself."""
    latest = {}
    queue = [event]
    while queue:
        u, end = queue.pop()
        start = latest.get(u, 0)
        if end > start:
            latest[u] = end
            for i in range(start + 1, end + 1):
                if (u, i) in paid:
                    queue.append(paid[u, i])
    return latest


def records(early):
    lib, h = early["B"], early["F"]["H"]
    runs = {}
    assert tuple(h["D"]) == (19, 8, 21, 38, 23, 10, 3, 40)
    for key, *cases in early["read"]():
        rev = key[0]
        assert key == [rev, 0, 0, 0, 113, 118]
        for x, starts, opening, samples, (words, raw) in cases:
            assert starts == [121, 122] and opening == [363, 121]
            w = early["P"]["decode"](words, rev)
            paid = lib["payments"](w)
            pos = {
                u: [0] + [i for i, v in enumerate(row, 1) if v > 0]
                for u, row in w.items()
            }
            counts = {u: len(row) - 1 for u, row in pos.items()}
            corrected = {
                u: 104 * a + b * x for u, a, b in zip(w, BASE, SLOPE, strict=True)
            }
            if x % 104 == 0:
                assert all(104 * counts[u] == corrected[u] for u in w)
            assert min(counts.values()) >= 96 and min(corrected.values()) >= 104 * 96
            assert w[8][:8] == [3, -19, 3, -21, 3, -3, 3, -19]
            assert w[19][:3] == [8, 0, 8] and paid[19, 3] == (8, 8)
            assert samples == [
                [1, 121],
                [3, 123 if x < 3 else 121],
                [5, 123 if x < 6 else 121],
            ]
            marks = lib["propagate"](w, paid)
            assert [marks[19], marks[40]] == early["F"]["clip"](raw, starts)
            assert marks[8][:3] == [max(0, k - 122) for i, k in samples]
            assert marks[8][3] == max(0, raw[0][1] - 122)
            assert raw[0][0] <= 122
            assert (marks[8][3] > 1) == (x == 0)
            # Keys a,b at 8, c,d at 23. No use of the purchase as a mark.
            extra = {"a": (8, 2, samples[1][1] > 122), "b": (8, 4, marks[8][3] > 1)}
            for name, sender, window in (("c", 38, (7, 8)), ("d", 10, (11, 12))):
                for r in window:
                    k = pos[23][r]
                    if w[23][k - 1] == sender:
                        assert name not in extra
                        arrived = 19 in past(paid, (23, k))
                        extra[name] = (23, r, arrived)
            assert ("c" in extra) == (x < 1040)
            if "c" in extra:
                assert extra["c"][2] == (x >= 7)
            assert extra["d"][2] == (x >= 6)
            runs[rev, x] = w, paid, pos, raw, extra, (counts, corrected), samples
    xs = set(range(8)) | set(range(0, 1041, 104))
    assert set(runs) == {(r, x) for x in xs for r in (False, True)}
    return runs


def cycle(runs, rev, steps, observations):
    """Row (x,u,r) starts at u's r-th receipt and reaches the next row's event."""
    ratios = [Q(1), Q(1)]
    for j, (x, u, r) in enumerate(steps):
        y, v, s = steps[(j + 1) % len(steps)]
        w, paid, pos, raw, extra, counts, samples = runs[rev, x]
        w2, _, _, raw2, extra2, _, samples2 = runs[rev, y]
        stop = pos[v][s]
        assert past(paid, (v, stop)).get(u, 0) >= pos[u][r]
        assert w[v][:stop] == w2[v][:stop] and v not in (3, 10)
        if v in (19, 40):
            assert raw[v == 40][:s] == raw2[v == 40][:s]
        for name in observations:
            if name in extra:
                site, when, bit = extra[name]
                if v == site and when <= s:
                    assert extra2[name] == (site, when, bit)
        if v == 8:  # First three marks, except where testing omission of #2.
            for i in range(min(s, 3)):
                if i != 1 or "a" in observations:
                    assert samples[i] == samples2[i]
        for index, n in enumerate(counts):
            ratios[index] *= Q(n[v], n[u])
    return tuple(ratios)


def controls(runs):
    # Testing omission of the second mark. Keep the third.
    early = [(0, 23, 8), (5, 8, 3), (936, 23, 6), (1, 38, 2)]
    assert cycle(runs, True, early, "bcd") == (Q(3553, 2511), Q(27945256, 19864521))
    for rev in (False, True):
        fourth = [
            (0, 23, 11 + rev),
            (1, 8, 4),
            (7, 19, 2),
            (936, 38, 2 + rev),
            (6, 21, 3),
        ]
        pair = cycle(runs, rev, fourth, "ac")
        assert pair == (Q(897940, 451341), Q(4001948, 2021151))
        assert min(pair) > Q(7, 5) ** 2
        short = [(0, 23, 8), (2, 8, 3), (5, 19, 2), (7, 21, 2)]
        actual, corrected = cycle(runs, rev, short, "abd")
        assert actual == Q(2584, 2583) and corrected < 1


def fit(runs, lib, index, observations):
    out, trie, continuing, ends = [], {}, set(), {}
    total = 0
    for (_, x), (w, paid, pos, raw, extra, counts, _) in runs.items():
        n = counts[index]
        marks = {
            (u, pos[u][r]): bit
            for name, (u, r, bit) in extra.items()
            if name in observations
        }
        ids = {}
        for u, row in w.items():
            prev = (u, x if u in (3, 10) else None)
            receipt = 0
            for i, v in enumerate(row, 1):
                mark = marks.get((u, i))
                if v > 0:
                    receipt += 1
                    if u in (19, 40):
                        mark = raw[u == 40][receipt - 1]
                z = trie.setdefault((prev, v, mark), len(trie))
                if z == len(out):
                    out.append(set())
                if i > 1:
                    out[prev].add((z, 1, 1, 0, 0))
                    continuing.add(prev)
                prev = ids[u, i] = z
            assert ends.setdefault(prev, n[u]) == n[u]
        for dest, src in paid.items():
            out[ids[src]].add((ids[dest], n[dest[0]], n[src[0]], 0, 0))
        total += len(paid)
    assert len(ends) == 251 and continuing.isdisjoint(ends)
    t = lib["dates"](out)
    for u, arcs in enumerate(out):
        assert 0 < t[u] < lib["SCALE"]
        for v, a, b, _, _ in arcs:
            assert t[u] ** 2 * a < t[v] ** 2 * b
    assert len(t) == (191532, 191231)[index] and total == 97286
    print(
        ("raw", "corrected")[index],
        observations,
        len(t),
        "prefixes,",
        total,
        "payments",
    )


def check(directory=HERE):
    early = run_path(str(directory / "early.py"))
    runs = records(early)
    controls(runs)
    fit(runs, early["B"], 0, "acd")
    fit(runs, early["B"], 1, "ab")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check()
