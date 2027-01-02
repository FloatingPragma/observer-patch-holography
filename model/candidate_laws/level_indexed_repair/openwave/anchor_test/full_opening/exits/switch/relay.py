"""A clock report at three observers on the two-unit switch."""

from pathlib import Path
from runpy import run_path
import sys

F = run_path(str(Path(__file__).resolve().with_name("fronts.py")))
B = F["B"]
D = F["D"]


def shifted(pairs, n):
    return [(a + n, b + n) for a, b in pairs]


def relay(flip, main, marks, job):
    """The last receipt at 9 reports a mark from 6, copied to 24 and 27."""
    a, b, k = job
    x = a == 2
    y = b == 1
    high = (x == y) if k == 2 else x
    zero = marks[0][0]
    eleven = marks[11][1]
    end, full, points = F["replay"](flip, main, marks)
    start = dict(points[9])[3]
    assert start == (zero, eleven)
    assert end[0][0] == zero + 14
    assert end[11][1] == eleven + 13
    expected = (zero + 13 + high, eleven + 13)
    # Match by contact rank. None of the listed payments can be replaced
    # by a later payment on that link within this comparison.
    for v, u, n in [(9, 6, 13), (24, 9, 13), (27, 24, 13)]:
        row = sorted(set(D[v]) - {38}, reverse=flip)
        got = [row[op % 8 - 3] for op in main[v] if op % 8 >= 3]
        assert len(got) == n + (v == 24) and got[n - 1] == u and u not in got[n:]
        sent = [D[u][op % 8] for op in main[u] if op % 8 < 3]
        assert sent.count(v) == got.count(u)
        assert dict(points[v])[n] == expected == end[v]
        assert full[v][n - 2][0] < expected[0]
        assert end[u] == expected
        issue = max(
            i for i, op in enumerate(main[u]) if op % 8 < 3 and D[u][op % 8] == v
        )
        prefix = sum(op % 8 >= 3 for op in main[u][:issue])
        assert full[u][prefix - 1] == expected
        if u in [9, 24]:
            assert prefix == 13
    return expected[0] - start[0]


def check(native=False):
    count = 0
    for flip, cold, rows in B["archive"]():
        init, _, _ = F["replay"](flip, F["combine"]([cold]), [(0, 0)] * 38)
        fixed = None
        words = {}
        for jobs, data in rows:
            setup, rounds, probe = data
            assert all(sum(map(len, q)) == 2 for q in setup)
            marks = init
            snaps = []
            for i, (job, (cut, main, tail, last)) in enumerate(
                zip(jobs, rounds, strict=True)
            ):
                word = F["combine"]([main, tail, last])
                gap = relay(flip, F["combine"]([main]), marks, job)
                assert gap in (13, 14)
                end, allmarks, points = F["replay"](flip, word, marks)
                assert end[0][0] - marks[0][0] == end[11][1] - marks[11][1] == 24
                if fixed is None:
                    fixed = end
                assert end == shifted(fixed, 24 * i)
                # Every local entry at 9, even through closure. Check the
                # stronger history for a fixed setting, comparing like rounds.
                assert words.setdefault("signed", word[9]) == word[9]
                key = i, job[2], gap
                assert words.setdefault(key, allmarks[9]) == allmarks[9]
                op = i, job[2]
                assert words.setdefault(op, (cut["0"], word[0], allmarks[0])) == (
                    cut["0"],
                    word[0],
                    allmarks[0],
                )
                marks = end
                snaps.append((allmarks, points))
                count += 1
            if native:
                F["live"](flip, jobs, data, snaps, workers=(0, 9, 24, 27, 31))
        print(
            "Reversed" if flip else "Ordinary",
            "signed entries at 9",
            len(words["signed"]),
        )
    assert count == 256
    print("256 readings of 0's mark at 9, 24 and 27. Native pauses", native)
    return count


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Enable assertions. --native verifies the running instrument.")
    check(bool(sys.argv[1:]))
