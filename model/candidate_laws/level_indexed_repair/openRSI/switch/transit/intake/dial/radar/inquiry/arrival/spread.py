"""Exact timing flexibility of two local records, using all eight signed books."""

from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import permutations, product
import json
from math import lcm
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "read.py"))["D"]


def brackets(p, book):
    # Every path between the two selected chains must use their direct
    # edge. Only 23 pays 40, and 40 has no other working payee.
    assert all(v == 4 for _, v, _ in p[7])
    assert not any(v == 7 for u, row in enumerate(p) if u != 4 for _, v, _ in row)
    issues = [i for i, x in enumerate(book) if x < 3]
    incoming = [k for _, _, k in p[7]]
    assert incoming == sorted(incoming)
    prior = None
    result = []
    for pos, v, i in p[4]:
        if v == 7:
            prior = bisect_left(issues, i) + 1
            assert issues[prior - 1] == i
        j = bisect_right(incoming, pos)
        after = None
        if j < len(incoming):
            h = bisect_right(issues, p[7][j][0])
            if h < len(issues):
                after = h + 1
        result.append((prior, after))
    return result


def sharp(z, inside, outside):
    # inside/outside each specify the first receipt, number of receipt
    # gaps and number of issue gaps. Index receipts and issues from one.
    i, d, g = inside
    high = Fraction(g, d)
    assert z[i + d - 1][0] - z[i - 1][1] == g
    i, d, g = outside
    low = Fraction(g, d)
    assert z[i + d - 1][1] - z[i - 1][0] == g
    assert high > low > 0
    # Unit issue spacing. Propagate the entire closed interval of possible
    # dates. Exact nonemptiness gives the limiting upper certificate.
    unit = lcm(high.denominator, low.denominator)
    top, bottom = int(high * unit), int(low * unit)
    start = end = None
    for left, right in z:
        if start is not None:
            start += bottom
        if end is not None:
            end += top
        if left is not None:
            start = left * unit if start is None else max(start, left * unit)
        if right is not None:
            end = right * unit if end is None else min(end, right * unit)
        assert start is None or end is None or start <= end
    return high / low


def limit(z, n, first, before10, before38):
    # On the undisturbed prefix restrict to the first 32 issues, 14
    # receipts. Later issues impose no constraint in this comparison.
    initial = [(left, h if h and h <= 32 else None) for left, h in z[:14]]
    assert all(left <= 32 for left, _ in initial)
    inside = (10, 4, 10) if before38 else (10, 3, 7)
    outside = (7, 3, 5) if before38 else (6, 4, 8)
    assert sharp(initial, inside, outside) == (
        Fraction(3, 2) if before38 else Fraction(7, 6)
    )
    if before38 and before10:
        turn, width, issues = (16 if first else 21), 2, 2
    elif before38:
        turn, width, issues = (14 if first else 19), 4, 5
    elif first or before10:
        turn, width, issues = (13 if first else 16), 13, 20
    else:
        turn, width, issues = 18, 11, 17
    return sharp(z, inside, (turn + 6 * n, width, issues))


def periods(z, book, n, early, before10, before38, *, full):
    # Keep only 40's payments directly to 23. These are issues 2,5,8,...
    doors = [d for d in book if d < 3]
    assert doors == [(1 + i) % 3 for i in range(len(doors))]
    pulses = []
    for left, right in z:
        low = (left + 1) // 3 if left and left >= 2 else None
        high = (right + 3) // 3 if right else None
        if high and 3 * high - 1 > len(doors):
            high = None
        pulses.append((low, high))
    if before38:
        i = (14 if early else 19) + 6 * n
        j = (11 if early else 14) + 4 * n
        assert (pulses[9][1], pulses[13][0]) == (8, 11)
        assert (pulses[i - 1][0], pulses[i + 3][1]) == (j, j + 2)
        inside, outside = (10, 4, 3), (i, 4, 2)
    elif early or before10:
        inside, outside = (1, 12, 8), ((13 if early else 16) + 6 * n, 13, 7)
    else:
        inside, outside = (1, 12, 8), (18 + 6 * n, 11, 6)
    if full:
        return sharp(pulses, inside, outside)


def panel():
    raw = decompress((HERE.parents[6] / "relay_work/spans.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "715d50bb3dbef4fab939534f05ced11b2773e15c67a2ce220f37c8c7cbeb8334"
    )
    expected = set(product(permutations((10, 38, 40)), (0, 2, 17, 100), range(7)))
    stats = Counter()
    prices = Counter()
    distinct = set()
    standard = D["P"]["slots"](True)[23]
    for plan, n, a, _, words in json.loads(raw):
        distinct.add((tuple(plan), tuple(words)))
        expected.remove((tuple(plan), n, a))
        books = list(map(bytes.fromhex, words))
        # Recode the incoming slots at 23 by payer, preserving entry order.
        table = bytes.maketrans(
            bytes(range(3, 6)), bytes(3 + standard.index(v) for v in plan)
        )
        books[4] = books[4].translate(table)
        p = D["routes"](True, books)
        # Both prefix endpoints feed the first possible intervention.
        assert p[3][6][1:] == (4, 29)
        assert p[4][13][0] < 29 and p[4][14][0] < 29
        z = brackets(p, books[7])
        assert z[14][0] == 32
        ratio = limit(
            z,
            n,
            a >= 2,
            plan.index(40) < plan.index(10),
            plan.index(40) < plan.index(38),
        )
        stats[str(ratio)] += 1
        price = periods(
            z,
            books[7],
            n,
            a >= 2,
            plan.index(40) < plan.index(10),
            plan.index(40) < plan.index(38),
            full=True,
        )
        prices[str(price)] += 1
    assert len(distinct) == 72 and set(Counter(p for p, _ in distinct).values()) == {12}
    assert not expected
    assert stats == {"91/60": 68, "5/2": 56, "2": 28, "77/51": 16}
    assert prices == {"3/2": 84, "26/21": 68, "11/9": 16}
    return stats, prices


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(panel())
