"""Test proposed date readings at six matched phases on the 1486 records."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EX = (
    HERE.parents[1]
    / "experiments/tidal_shape/reply_area/three/echo/ring/pitch"
    / "transfer/list/click/arms/twins/exchange"
)
C = run_path(str(EX / "three_clocks.py"))
U = run_path(str(EX / "check_uneven.py"))
T, FIELD = C["T"], C["FIELD"]
IDS = (19, 8, 21, 38, 23, 10, 3, 40)
assert tuple(T["U"]) == IDS


def statistic(gaps):
    return tuple(
        Q((a + b) * (b + c), a * c) for a, b, c in zip(gaps, gaps[1:], gaps[2:])
    )


def next_gap(a, b, c):
    return Q(a * c * c, b * (a + b) - a * c)


def measure(row):
    _, s, route, switch, _, choices, grants, raw, r19, _, stops = row
    k, t = 42 + 2 * s, 82 + 4 * s
    word, reader, phase = (bytes.fromhex(raw[i]) for i in (0, 4, 5))
    # Infer z at 23. Separately read the timing bin at 10.
    pos = [i + 1 for i, op in enumerate(reader) if op >= 3][116 + 6 * s]
    local = reader[pos : pos + 4]
    assert len(local) == 4 and local[0] == 0
    z = int(all(op >= 3 for op in local[1:]))
    mode = FIELD["phase"](phase, 54 + 3 * s)
    assert FIELD["projection"](mode) == 1 - (route ^ switch)
    assert z == int(choices[0]) * FIELD["projection"](mode)

    # A mark is just before the first issue of a turn, keeping any receipt
    # after the last triple. Positions below count completed local entries.
    begins = [i for i, op in enumerate(word) if op == 0]
    receipts = [i for i, op in enumerate(word) if op == 3]
    assert len(begins) == 200 and len(receipts) == len(r19[0])
    assert word.replace(b"\x03", b"") == bytes((0, 1, 2)) * 200
    assert not any(u == 19 for u, _, _ in grants)
    cuts = begins[t - 4 : t + 7 : 2]
    assert len(cuts) == 6
    turns = tuple(t - 4 + 2 * j for j in range(6))
    dates = tuple(cut - 3 * turn for turn, cut in zip(turns, cuts, strict=True))
    reports = tuple(r19[0][a - 1] for a in dates)
    stocks = tuple(601 + 2 * a - c for a, c in zip(dates, cuts, strict=True))
    assert dates == tuple(range(k - 2, k + 4))
    assert reports == tuple(k - 2 + j for j in (-2, 0, z, 2, 2, 4))
    assert stocks == tuple(407 - 10 * s - 5 * j for j in range(6))
    assert all(cuts[i + 1] - cuts[i] == 7 for i in range(5))
    stamp = tuple((receipts[j - 1] - (j - 1)) // 3 - t for j in dates)
    assert stamp in ((-4, -2, 0, 2, 4, 6), (-4, -2, 0, 2, 3, 5))
    assert all(
        receipts[j - 1] == 3 * (t + d) + j - 1
        for j, d in zip(dates, stamp, strict=True)
    )
    assert len(stops) == 3
    pos, out, refusal = stops[0]
    assert pos == receipts[k - 1] + 1 and refusal == 8
    assert len(bytes.fromhex(out)) == 396 - 10 * s

    # Same increment rule on every menu. Hold out gap 4 (the sixth mark).
    gaps = tuple(1 + int(b - a == 1) for a, b in zip(reports, reports[1:]))
    assert gaps == (1, 1 + z, 1 + z, 1, 1)
    assert next_gap(*gaps[:3]) == gaps[3]
    predicted = next_gap(*gaps[1:4])
    assert predicted == (Q(1, 3) if z else 1)
    assert (predicted != gaps[4]) == bool(z)
    assert statistic(gaps) == ((6, 6, 3) if z else (4, 4, 4))
    return z, stamp, tuple(cuts), dates, reports, stocks


def local_log(log, who):
    return [x for x in log if x[0] == who]


def compare(bright, other, x, y, command):
    # Distinguish the two blank controls: delay the 23 impulse differently
    # at the same phase, or keep read selected and change the timing bin.
    assert x[0] == 1 and y[0] == 0
    assert x[1:4] == y[1:4] and x[5] == y[5]
    assert tuple(i for i in range(6) if x[4][i] != y[4][i]) == (2,)
    assert bright[:3] == other[:3] and bright[4] == other[4]
    assert (bright[3] != other[3]) == command
    assert (bright[5] == other[5]) == command
    assert bright[8][1] != other[8][1]  # Full 19 journal digests differ.
    assert bright[9:] == other[9:]  # Full 40 stamp and three stop records.
    assert [u for u, a, b in zip(IDS, bright[7], other[7], strict=True) if a != b] == [
        23,
        10,
        3,
    ]
    changed = [u for u in IDS if local_log(bright[6], u) != local_log(other[6], u)]
    assert changed == ([23, 10, 3] if command else [23])
    k = 42 + 2 * bright[1]
    differences = tuple(
        i - k
        for i, (a, b) in enumerate(zip(bright[8][0], other[8][0], strict=True), 1)
        if a != b
    )
    assert differences[0] == 0 and all(r >= 4 for r in differences[1:])
    if not command:
        n = bright[4]
        assert differences == ((0, 2 * n, 4 * n) if n >= 5 else (0,))
    return differences


def memory(bright, other):
    """Bound the number of recent reports needed by a sliding window."""
    s = bright[1]
    word = bytes.fromhex(bright[7][0])
    begins = [i for i, op in enumerate(word) if op == 0]
    t, k = 82 + 4 * s, 42 + 2 * s
    assert word == bytes.fromhex(other[7][0])
    assert local_log(bright[6], 19) == local_log(other[6], 19)
    first, second, third = begins[t - 6 : t - 3]
    last, end = begins[198:200]
    assert first < second < third < last < end
    assert word[:third].count(3) < k
    r = word[:last].count(3)
    assert r == word[:end].count(3) == 101
    a, b = bright[8][0], other[8][0]
    assert a[: k - 1] == b[: k - 1] and a[k - 1] != b[k - 1]
    assert a[k:r] == b[k:r]
    return s, r - k + 1


def check():
    total = Counter()
    total_memory = Counter()
    for name, rows in (
        ("even", T["records"]()),
        ("further", C["records"]()),
        ("uneven", U["records"](T)),
    ):
        panel = {tuple(row[:6]): row for row in rows}
        assert len(panel) == len(rows)
        readings = {key: measure(row) for key, row in panel.items()}
        pairs = Counter()
        for key, x in readings.items():
            pr, s, route, switch, n, bits = key
            total[x[0], x[1][-1]] += 1
            if not x[0]:
                continue
            blank = "011" if name == "further" else "0" + bits[1:]
            for cmd, ctr in enumerate(
                ((pr, s, route, switch, n, blank), (pr, s, route, 1 - switch, n, bits))
            ):
                diff = compare(panel[key], panel[ctr], x, readings[ctr], bool(cmd))
                pairs[cmd, len(diff)] += 1
                if not cmd and len(diff) == 1:
                    total_memory[memory(panel[key], panel[ctr])] += 1
        print(
            name,
            len(rows),
            "controls by (changed command, number of changed 19 reports)",
            dict(pairs),
        )
    assert total == {(0, 6): 336, (1, 6): 112, (0, 5): 192, (1, 5): 64}
    assert total_memory == {(0, 60): 48, (7, 46): 48, (3, 54): 32, (11, 38): 32}
    print("pairs by (shift, minimum sliding report window)", dict(total_memory))
    print("counts by (source bit, last receipt turn offset)", dict(total))
    print(
        "Gap ending at the sixth mark: 176 bright misses (1/3 predicted, 1 observed), 528 controls pass."
    )
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
