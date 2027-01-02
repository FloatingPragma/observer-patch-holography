"""Can 40 choose the next reading time before receiving new information?"""

from bisect import bisect_right
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "fronts.py"))
P = run_path(str(HERE.parent / "past_93.py"))


def dates(trials):
    # A fresh local date after the first distinguishing input. At 19
    # we can even keep the 96th date the same across the two purchases.
    def label(trial, side, i):
        return (trial if i > (96, 95)[side] else 0, side, i)

    edges = []
    for trial, marks in enumerate(trials):
        for side in (0, 1):
            delay = 1024 + (8 if side == 0 else -8) * trial
            for i, j in enumerate(marks[side], 1):
                here = label(trial, side, i)
                if i > 1:
                    edges.append((label(trial, side, i - 1), here, 1))
                if j:
                    edges.append((label(trial, 1 - side, j), here, delay))
                if j < len(marks[1 - side]):
                    edges.append((here, label(trial, 1 - side, j + 1), 1 - delay))
    t = {v: 0 for edge in edges for v in edge[:2]}
    for _ in range(len(t)):
        changed = False
        for u, v, gap in edges:
            if t[v] < t[u] + gap:
                t[v] = t[u] + gap
                changed = True
        if not changed:
            break
    return [
        [
            [2 * t[label(trial, side, i)] for i in range(1, len(row) + 1)]
            for side, row in enumerate(marks)
        ]
        for trial, marks in enumerate(trials)
    ]


def control(trials):
    times = dates(trials)
    assert times[0][0][:96] == times[1][0][:96]
    assert times[0][1][:95] == times[1][1][:95]
    for trial, (a, b) in enumerate(times):
        for side, (local, remote) in enumerate(((a, b), (b, a))):
            assert all(x < y for x, y in zip(local, local[1:]))
            delay = 2047 + (16 if side == 0 else -16) * trial
            read = [bisect_right(remote, x - delay) for x in local]
            assert read == trials[trial][side]
        # A timer set two units after receipt 95 checks for pulse 93.
        deadline = b[94] + 2
        seen = bisect_right(a, deadline - (2047 - 16 * trial))
        assert seen == 92 + trial
        assert b[95] == (deadline if seen == 92 else a[94] + 2047 - 16 * trial + 1)
        short, long = b[91] - b[90], b[95] - b[92]
        assert (short, long) == (192, (156, 4098)[trial])


def check():
    priorities = []
    for key, *rows in F["read"]():
        if key[3]:
            continue
        priorities.append(key[0])
        trials = []
        for index in (3, 5, 7):
            purchase, start, (words, raw), *_ = rows[index]
            assert purchase == [3, 104 * index, 10, 1040 - 104 * index]
            assert start == rows[3][1]
            marks = F["clip"](raw, start)
            F["audit"](words, key[0], marks)
            word = F["endpoint"](words, 1)
            assert word[:264] == F["endpoint"](rows[3][2][0], 1)[:264]
            assert word[181:183] == word[187:189] == bytes((2, 3))
            assert raw[1][:95] == rows[3][2][1][1][:95]
            a, b = marks
            assert a[90:96] == [88, 91, 91, 91, 94, 97 if index == 3 else 94]
            assert b[90:96] == [89, 89, 92, 92, 92, 95 if index == 7 else 92]
            trials.append(marks)
        past = P["common_past"](rows[3][2][0], rows[7][2][0], key[0])
        assert len(past[40]) == 186
        assert sum(len(r) for m in trials[::2] for r in m) == 624
        control(trials[::2])
    assert priorities == [False, True]
    print("Both priorities. At 40 compare 156 and 4098 against 192.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
