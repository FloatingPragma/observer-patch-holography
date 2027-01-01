"""Can one Euclidean decay also govern N's next sharp joint reading?"""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from itertools import product
import json
from pathlib import Path
from runpy import run_path

CLOCK = Path(__file__).resolve().parent.parent
GRID = tuple(product(range(3), repeat=2))


def census(answers, commands, donor):
    """Two commands per window. The mounts replay the same choices."""
    counts = Counter()
    weights = [donor[d] * donor[e] for d, e in commands]
    for x, y, z, p, q in zip(
        answers[:-2], answers[1:-1], answers[2:], weights[:-1], weights[1:], strict=True
    ):
        counts[x, y, z] += p * q
    assert sum(counts.values()) == 2304
    for k in range(3):
        marginal = Counter()
        for triple, n in counts.items():
            marginal[triple[k]] += n
        assert marginal == {x: 256 for x in GRID}
    return counts


def score(x, a, b):
    return int(x[0] == a) * (3 * int(x[1] == b) - 1)


def products(counts, values):
    return tuple(
        sum(n * values[t[0]] * values[t[k]] for t, n in counts.items())
        for k in range(3)
    )


def bound(counts, a, b):
    values = {x: score(x, a, b) for x in GRID}
    moments = products(counts, values)
    assert moments == (1536, 96, 6)
    c0, c1, c2 = moments
    assert c0 * c2 == c1**2 and F(c1, c0) == F(1, 16)
    fixed = F(values[a, b] ** 2, sum(v * v for v in values.values()))
    assert fixed == F(2, 3)
    return 1 - fixed


def changes(counts, a, b):
    return sum(n for (x, y, _), n in counts.items() if x == (a, b) and y[0] != a)


def passing_control(counts):
    # U = P + exp(-i theta) (I-P) with P averaging B at fixed A.
    cosine = F(-13, 32)

    def transfer(x, y):
        p = F(x[0] == y[0], 3)
        q = int(x == y) - p
        prob = p * p + q * q + 2 * p * q * cosine
        assert prob == p + q / 16
        return prob

    for x, y, z in product(GRID, repeat=3):
        assert counts[x, y, z] == 256 * transfer(x, y) * transfer(y, z)


def main():
    # The archived reader reconstructs both books, validates the ticket
    # schedule and compares the two series. It returns one copy.
    answers = run_path(str(CLOCK / "held.py"))["later"]()
    commands = json.loads(decompress((CLOCK / "later.json.gz").read_bytes()))["pairs"]
    actual = census(answers, commands, dict.fromkeys("NWPZ", 1))
    control = census(answers, commands, dict(N=0, W=1, P=1, Z=2))
    for table, expected in ((actual, 96), (control, 0)):
        limits = {x: bound(table, *x) for x in GRID}
        assert set(limits.values()) == {F(1, 3)}
        assert {changes(table, *x) for x in GRID} == {expected}
    assert F(96, 256) - F(1, 3) == F(1, 24)
    # Stronger bound if the measured A contrast and constant also lift.
    assert products(actual, dict.fromkeys(GRID, 1)) == (2304, 2304, 2304)
    broad = {x: 3 * int(x[0] == 0) - 1 for x in GRID}
    assert products(actual, broad) == (4608, 2016, 882)
    assert 6 * F(2, 9) ** 2 == F(8, 27) < F(96, 256)
    passing_control(control)
    print("Both mounts. Each contrast has products 1536, 96, 6 on both weightings.")
    print("After each joint answer, A changed 96/256, above the real-time limit 1/3.")
    print(
        "Reweighted control changed 0/256. All 729 triple counts match the common generator."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
