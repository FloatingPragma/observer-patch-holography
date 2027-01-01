"""Price the exit information with B's own earlier receipt count."""

from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import accumulate
import json
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PART = run_path(str(HERE.parent / "partitions/read.py"))
E = PART["E"]
R = E["R"]
B = 1
SIZES = (128, 128, 64, 64, 64, 64, 64, 32, 32, 32, 16, 16, 8, 8, 2, 2, 2, 1, 1, 1)
ENDS = tuple(accumulate(SIZES))


@cache
def possible(n, bits, count, largest):
    """Sum of count powers of two and sum of their size times exponent."""
    if not count:
        return n == bits == 0
    if n < count or n > count * (1 << largest) or not 0 <= bits <= n * largest:
        return False
    return any(
        possible(n - 2**j, bits - j * 2**j, count - 1, j)
        for j in range(largest, -1, -1)
    )


def partitions():
    assert sum(SIZES) == 3**6
    assert all(v == 2 ** (v.bit_length() - 1) for v in SIZES)
    assert sum(v * (v.bit_length() - 1) for v in SIZES) == 6 * 729
    # Nonempty cells with the target entropy on a uniform 729-point clock.
    assert not any(possible(729, 6 * 729, n, 9) for n in range(1, 20))
    assert possible(729, 6 * 729, 20, 9)
    assert 127**127 * 129**129 > 128**256
    assert 11 < F(3, 2) ** 6 < 12


def centres(row):
    """Read B's cumulative receipts at each A entrance, checking all ordinals."""
    w, doors, words, n, overlaps = R["replay"](row)
    assert overlaps == 0
    states = R["trips"](doors, words, n)
    pos = [0] * 4
    mark = 0
    for s in states:
        if s[B] is not None:
            assert words[B][pos[B] - 1] == s[B]
        yield w, doors, s, mark
        i, j = -1, 0
        while j in range(4):
            r, d = words[j][pos[j] : pos[j] + 2]
            assert r == 4 + i and 0 <= d < 3
            pos[j] += 2
            mark += int(j == B)
            i, j = j, doors[j][d]
    assert pos == list(map(len, words))
    assert mark == sum(t >= 4 for t in words[B])


def direct():
    data = decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(data).hexdigest()
        == "5547710c481fc8edeb33b8b7c02090b817aee26fb03ef50dab40018d4bc1b377"
    )
    row = json.loads(data)
    assert row["sites"] == [6, 19, 8, 3, 0, 5, 10] and row["funds"] == 760000
    all_marks = list(centres(row))
    assert len(all_marks) == 43405
    cuts = all_marks[81 : 81 + 55 * 729]
    assert len(cuts) == 55 * 729
    hist = defaultdict(Counter)
    observed = defaultdict(Counter)
    over = 0
    for i, (w, doors, s, t) in enumerate(cuts):
        _, _, base, first = cuts[i % 55]
        assert s == base and t == first + 27 * (i // 55)
        phase = (t // 27) % 729
        hist[s][phase] += 1
        if doors[B][s[B]] == 4:
            observed[s][bisect_right(ENDS, phase)] += 1
            over += int(doors[0][s[0]] == 1 and doors[2][s[2]] == 1)
    assert len(hist) == 55 and len(observed) == 24
    assert all(h == dict.fromkeys(range(729), 1) for h in hist.values())
    assert all(h == dict(enumerate(SIZES)) for h in observed.values())
    assert over == 3 * 729
    short = Counter(s for _, _, s, _ in cuts[:-55])
    assert set(short.values()) == {728}
    print(len(all_marks), "entrances. All 55 phase tables and 24 exit histograms pass.")


def transfer():
    raw = decompress((E["FOUR"] / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    chart = defaultdict(dict)
    strides = defaultdict(set)
    for row in json.loads(raw):
        if row["funds"] != 5400:
            continue
        cuts = list(centres(row))
        index = (tuple(row["sites"][3:6]), row["reverse"])
        w, doors, _, _ = cuts[81]
        chart[index][w] = tuple(row["doors"][4])
        advance = cuts[136][3] - cuts[81][3]
        assert advance == (24 if w == 2 else 27)
        base = cuts[81:136]
        for name, counts in PART["DRIVES"].items():
            groups = Counter()
            menus = defaultdict(Counter)
            total = 0
            for _, _, s, _ in base:
                visits = counts[PART["flags"](s, doors, w)]
                total += visits
                menus[s[0], s[2]][s[B]] += visits
                groups[doors[B][s[B]]] += visits
            assert total == 55 * counts[0]
            m, mx, mz, _ = counts
            a = 2 + F(mx, m)
            c = 2 + F(2 * mz, 3 * m)
            assert groups == {
                2 - w: 3 * m * (a - 1) * c,
                w: 3 * m * a * (c - 1),
                4: 3 * m * a * c,
            }
            assert all(len(set(g.values())) == 1 for g in menus.values())
            assert (
                sum(g.total() for g in menus.values() if len(g) == 1) == 3 * counts[0]
            )
            # One repeat adds three issues, one grant and two receipts at B.
            assert row["doors"][4].count(row["sink"]) == 1
            step = advance + 2 * (total - 55)
            strides[name].add(step)
            if name in PART["CP"]["SETTINGS"]:
                played = PART["CP"]["trial"]
                ordinary = [s for _, _, s, _ in base]
                data, schedule, logs = played(row, w, doors, ordinary, name)
                assert len(data) == total
                sweeps = PART["CP"]["SWEEPS"][name]
                repeats = total - 55 * sweeps
                assert sum(batch.count(4) for batch, _ in schedule) == repeats
                # Only the initial 81 A entrances are outside the scored drive.
                # Their B receipt count agrees with the matching reference cuts.
                a, b = logs[3], logs[4]
                incoming = 3 + [i for i in row["inlets"][3] if i >= 0].index(
                    row["sites"][2]
                )
                leading = next(
                    sizes
                    for _, sizes in schedule
                    if a[: sizes[3]].count(incoming) == 81
                )
                assert sum(t >= 3 for t in b[: leading[4]]) == base[0][3]
                paid = b[leading[4] :]
                observed = sum(t >= 3 for t in paid)
                assert observed == sweeps * advance + 2 * repeats
                assert len(paid) == 2 * observed + repeats
                strides[name + "_native"].add(observed)
    assert len(chart) == 6 and all(g[0] == g[2] for g in chart.values())
    assert strides == {
        "base": {24, 27},
        "four": {574, 577},
        "nine": {1894, 1897},
        "interior": {19714, 19717},
        "smaller": {631534, 631537},
        "larger": {303514, 303517},
        "four_native": {316, 328},
        "nine_native": {1206, 1233},
        "interior_native": {7072, 7516},
    }
    for name, pair in strides.items():
        for step in pair:
            assert 27 % gcd(step, 27 * 729) == 0
            counts = Counter((i * step // 27) % 729 for i in range(27 * 729))
            assert counts == dict.fromkeys(range(729), 27)
        print(name, sorted(pair))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    partitions()
    transfer()
    direct()
