"""Last seven signed readings, clock tests and finite Fourier controls."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

E = run_path(str(Path(__file__).resolve().with_name("enclosed.py")))
T = E["T"]


def controls(labels):
    for d, end, lower in (
        (183, (362, 544), 364),
        (184, (183, 362), 183),
        (185, (183, 184), None),
    ):
        ticks = [*range(183), *end]
        instrument = {}
        for x, y in zip(ticks, labels, strict=True):
            assert instrument.setdefault(x % d, y) == y
        assert len(instrument) == d and sorted(ticks) == ticks
        tail = Q(d - 1, d) * (ticks[-1] - ticks[178])
        if lower:
            assert tail == lower
        else:
            assert tail < 6
        gaps = [b - a for a, b in zip(ticks, ticks[1:])]
        assert (gaps[178] == gaps[182]) == (d >= 184)
        assert (gaps[177] == gaps[183]) == (d == 185)


def check():
    r = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](E["SKY"] / "drives.json.gz", T["DRIVES"])
    count = Counter()
    for row, trial in zip(r, drives, strict=True):
        if row[2] != row[3]:
            continue
        seq = T["decode"](row, trial[3])[10]
        labels = E["read"](seq)
        assert len(labels) == 185 and len(set(labels[:183])) == 183
        assert labels[178:] == [
            (1, -42),
            (2, 23),
            (1, -3),
            (2, 3),
            (1, -23),
            (2, 23),
            (1, -42),
        ]
        assert [sum(x > 0 for x in seq[:j]) for j in range(179, 186)] == [
            38,
            39,
            39,
            40,
            40,
            41,
            41,
        ]
        for i, j in ((180, 184), (179, 185)):
            assert labels[i - 1] == labels[j - 1]
            assert labels[i - 2] != labels[j - 2]
            assert seq[i - 1] == seq[j - 1]
        controls(labels)
        count[row[0]] += 1
    assert count == {False: 72, True: 72}
    for missing in range(4):
        assert Q(sum(range(184)) - missing, 183) > Q(183, 2)
    eps = Q(1, 250)
    assert (1 - 185 * eps) > 0 and (1 - 185 * eps) ** 2 > 16 * eps
    print(count, "tail costs in pi*hbar", 364, 183, Q(6 * 184, 185))
    print("Two equal pairs of gaps require dimension at least 185 through error", eps)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
