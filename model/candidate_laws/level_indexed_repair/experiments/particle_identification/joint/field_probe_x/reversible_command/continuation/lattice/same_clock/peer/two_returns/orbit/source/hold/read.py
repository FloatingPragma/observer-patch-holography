"""Causal F display and elapsed-start moments on supplied example durations."""

from collections import Counter
from fractions import Fraction as Q
from itertools import accumulate, groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "read.py"))
VERIFY = run_path(str(HERE.parent / "verify.py"))
N = 38


def display(word, doors, p, y):
    """Read the low bit at the first P receipt after both paying blocks."""
    r, lag, _, code, blocks = SOURCE["M"]["read"](word, doors[0], y)
    groups = [(flag, tuple(g)) for flag, g in groupby(word, lambda k: k >= 3)]
    marker = 3 + doors[1].index(p)
    assert all(
        on and intake.count(marker) == 1 and not off and paid == blocks[q]
        for q in range(103)
        for (on, intake), (off, paid) in [groups[2 * q : 2 * q + 2]]
    )
    v = (doors[0].index(y) + 1) % 3
    u = (v + 1) % 3
    start = r + 4
    assert 15 <= r <= 18 and lag in (1, 2)
    assert 18 + lag + 1 <= start + lag + 1
    assert start + 78 + lag + 1 <= 103
    signs = []
    for j in range(start - 1, start + 79):
        # At P receipt j+lag+1 both blocks below have already ended.
        bit = (u in blocks[j - 1]) == (v in blocks[j + lag - 1])
        assert bit == code(j) & 1
        signs.append(2 * int(bit) - 1)
    assert tuple(signs) == (-1, 1, 1, -1) * 20
    return tuple(signs[1:-1]), (r, lag)


def moments(signs, gaps):
    """Exact interval overlaps. The last two gaps form the guard run."""
    assert len(signs) == len(gaps) == 2 * N + 2 and min(gaps) > 0
    endpoints = list(accumulate(gaps, initial=0))
    length = endpoints[-3]

    def joint(t):
        table = Counter()
        for i, a in enumerate(signs[:-2]):
            for j, b in enumerate(signs):
                lo = max(endpoints[i], endpoints[j] - t)
                hi = min(endpoints[i + 1], endpoints[j + 1] - t)
                table[a, b] += max(0, hi - lo)
        assert sum(table.values()) == length
        assert table[1, -1] == table[-1, 1]
        return Q(sum(a * b * w for (a, b), w in table.items()), length)

    m = min(gaps)
    first, second = joint(m), joint(2 * m)
    q = Q(2 * N * m, length)
    assert (first, second) == (1 - q, 1 - 2 * q)
    assert first**2 - second == q**2 > 0
    assert q >= Q(m, max(gaps))
    return first, second


def check():
    labs = SOURCE["archive"](HERE.parent / "books.json.gz", SOURCE["DIGESTS"]["books"])
    cases = Counter()
    total = 0
    examples = set()
    for lab in labs:
        p, _, _, _, _, f, y = lab["sites"]
        chart = {int(k): v for k, v in lab["chart"].items()}
        for key, run in lab["runs"].items():
            if key[2:] != "free":
                continue
            total += VERIFY["replay"](lab, chart, key)
            word = bytes.fromhex(run["words"][str(f)])
            signs, (r, lag) = display(word, chart[f], p, y)
            cases[f, r, lag] += 1
            examples.add(signs)
    assert cases == Counter(
        {
            (f, r, lag): 2
            for f in (663005, 1727667)
            for r in range(15, 19)
            for lag in (1, 2)
        }
    )
    (signs,) = examples
    for cap in (1, 2, 3):
        assert moments(signs, [cap] * (2 * N) + [1, 1]) == (
            1 - Q(1, cap),
            1 - Q(2, cap),
        )
    # Nonrepeating example with unequal occupation of the two signs.
    a, b = moments(signs, list(range(100, 100 + len(signs))))
    assert b < 0
    return cases.total(), total, N


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
