"""Test Mostaque's joint probability construction on the repeated-turn books."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
T = R["T"]
BALANCED = "df49856c201d45d6efd98b282f2d1eac13b16101610dd0b738d1422f51c6838c"
PAIR = (4, 12, 12, 36)
BRIGHT = run_path(str(HERE.parents[14] / "three_phase.py"))["bright"]
TAGS = {
    662994: ((1, 5, 4, 8), (2, 5, 7, 11), (1, 2, 1, 17)),
    1728332: ((2, 6, 3, 13), (0, 2, 2, 14), (2, 4, 7, 9)),
}


def counts(rows, *indices):
    table = Counter(tuple(row[j] for j in indices) for row in rows)
    return tuple(table[k] for k in product(range(2), repeat=len(indices)))


def compatible(table):
    a, b, c, d = table
    return min(table) > 0 and a * d == b * c


def readings(lab, active):
    p, h, d, s, x, f, y = sites = lab["sites"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    reader = R["CLOCK"]["Reader"](sites, chart)
    windows = []
    phases = set()
    sectors = [[], [], []]
    for key, run in sorted(lab["runs"].items()):
        if int(key[-1]) != active:
            continue
        words = run["record"]["words"]
        sizes, dates, fast = R["contacts"](sites, chart, words, 128)
        paid, _ = T["at_p"](bytes.fromhex(words[str(p)]), chart[p][1], h, s, f, active)
        reports = T["reports"](run, chart, p, h, "Y")
        for j in range(8):
            i = 24 + 12 * j
            assert sum(sizes[i : i + 8]) == 17
            row = []
            for k in range(i, i + 4):
                assert dates[k] == k + 1 + active * j
                slow, quick = paid[k]
                assert quick == paid[k + 4][1]
                change = int(sizes[k] != sizes[k + 4])
                assert change == int(slow != paid[k + 4][0])
                row.append((change, quick, int(dates[k] not in reports), slow))
            windows.append(tuple(row))
            # P can mark the sector before either outcome is read.
            credits = sum(sizes[:i])
            entry = credits % 3
            assert BRIGHT(0, credits, 1, entry)
            assert BRIGHT(entry, sum(sizes[i : i + 8]), 1, (entry + 2) % 3)
            sectors[entry].append(row[0])
            # Only an audit of coverage. No position labels enter the table.
            phases.add(reader.phase(R["SAMPLE"](sizes[i:]), lambda k: fast[i + k]))
    assert len(windows) == 64
    if active:
        assert len(phases) == 64
        assert tuple(counts(sample, 0, 1) for sample in sectors) == TAGS[p]
        for a, b, c, d in TAGS[p]:
            assert a != d
        assert any(a * v != d * u for a, _, _, d in TAGS[p] for u, _, _, v in TAGS[p])
    return windows


def audit():
    source = T["SOURCE"]["archive"]
    first = source(T["HERE"] / "books.json.gz", T["DIGEST"])
    later = source(T["HERE"] / "balanced.json.gz", BALANCED)
    results = {}
    for lab, copy in zip(first, later, strict=True):
        p = lab["sites"][0]
        rows = readings(lab, True)
        quiet = readings(lab, False)
        assert rows == readings(copy, True) and quiet == readings(copy, False)
        for offset in range(4):
            sample = [r[offset] for r in rows]
            assert all(counts(sample, i) == (16, 48) for i in range(3))
            assert counts(sample, 3, 1) == (10, 30, 6, 18)
            assert counts(sample, 0, 1) == counts(sample, 0, 2) == PAIR
            assert counts([r[offset] for r in quiet], 0, 1) != PAIR
            bc = counts(sample, 1, 2)
            assert not compatible(bc)
            assert counts(sample, 0, 1, 2) == tuple(
                k * n // 4 for k in (1, 3) for n in bc
            )
            assert results.setdefault(p, bc) == bc
        for column in (0, 1):
            assert sum(r[0][column] != r[1][column] for r in rows) == 32
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit())
