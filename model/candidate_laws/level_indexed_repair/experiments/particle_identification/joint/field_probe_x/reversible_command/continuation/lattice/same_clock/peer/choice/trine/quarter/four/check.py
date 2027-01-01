"""Check every allowed refined response using exact integer counts and fractions."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "read.py"))
D = A["D"]
Q = D["Q"]
old = run_path(str(HERE.parent / "check.py"))


def direct(cases, native, flip):
    zbooks, results = [], []
    for cfg in cases:
        row = []
        for s in range(8):
            signs = tuple(
                native[i, local, flip, side]
                for i, (local, side) in enumerate(
                    zip(cfg, D["context"](s), strict=True)
                )
            )
            if not s:
                zbooks.append(signs)
            row.append((-1) ** sum(signs))
        results.append(row)
    return tuple(F(sum(r), len(cases)) for r in zip(*results, strict=True)), zbooks


def parity(n):
    return n.bit_count() & 1


def decode(i, target):
    # Full information at group i. The three other choices can be U, V or V'.
    w = [sum(1 << j for j, k in target if k == h) for h in (1, 2)]
    a, b = [m ^ (parity(m) << i) for m in w]
    # v -> rotate(v) is linear. Read its transpose on the chosen positions.
    s = (a & 7) ^ sum(parity(b & Q["rotate"](1 << j)) << j for j in range(3))
    assert all(
        parity(s & v) == parity(a & v) ^ parity(b & Q["rotate"](v)) for v in range(8)
    )
    # Coordinates 0,1,2 in this word are the publicly disclosed scripts.
    support = 1 ^ (3 if parity(w[0]) else 0) ^ (5 if parity(w[1]) else 0)
    return s, support | 56


def leaves(cases, native, means):
    # Fixed decisions at three hidden groups. Each adaptive transcript is a
    # sum of disjoint leaves, with its own fixed decisions along that branch.
    context_total = Counter()
    for i, selection in product(range(4), product(range(3), repeat=3)):
        target = tuple(zip([j for j in range(4) if j != i], selection, strict=True))
        s, mask = decode(i, target)
        context_total[s] += 1
        counts = Counter()
        for cfg in cases:
            # Given the entire i-th preparation, any information escaping
            # another group is bounded by the sign of its first payer.
            bits = list(cfg[i]) + [
                native[j, cfg[j], int(k == 2), int(k != 0)] for j, k in target
            ]
            counts[sum(b << j for j, b in enumerate(bits))] += 1
        for w in range(64):
            predicted = 1 + (-1) ** parity(w & mask) * means[s]
            assert counts[w] * 64 == predicted * len(cases)
    return context_total


def control(axis, reports, reuse):
    # Read the turned and straight scripts at A from one actual exterior report.
    both = Counter()
    for minus in (False, True):
        for cfg in D["enroll"](axis, minus, reuse):
            (v, w) = reports[cfg[0]]
            a, b, c = cfg[:3]
            both["single"] += v ^ w
            both["third"] += c[1] ^ c[2]
            both["extra"] += v ^ w ^ c[1] ^ c[2]
            both["two"] += a[0] ^ a[1] ^ b[0] ^ b[1]
            both["all"] += 1
    assert both["single"] == both["third"]
    return tuple(F(both[k], both["all"]) for k in ("single", "extra", "two"))


def minimum(table):
    # The bounds use only individual signs, certainty and operational
    # equality. For each pair maximize a direct agreement/disagreement gap.
    axes = (0, 1, 2, 4, 7)
    gaps = Counter()
    for a, b in combinations(axes, 2):
        c = table[a][b]
        gap = max(
            (abs(row[a] + e * row[b]) - 1 - e * c) / 2
            for e in (-1, 1)
            for row in table.values()
        )
        gaps[gap] += 1
    assert gaps == {F(1, 4): 6, F(3, 16): 2, F(1, 16): 1, F(0): 1}
    counts = Counter(
        sum((a ^ b).bit_count() == 1 for a, b in combinations(words, 2))
        for words in combinations(range(8), 5)
    )
    assert counts == {3: 8, 4: 24, 5: 24}
    triples = ((0, 1, 2), (0, 3, 4))
    for words in permutations(range(8), 5):
        assert any(
            (words[i] ^ words[j]).bit_count() == 1
            for tri in triples
            for i, j in combinations(tri, 2)
        )
    for a, b in combinations(axes, 2):
        assert (
            sum(u != v for u, v in zip(D["context"](a), D["context"](b), strict=True))
            >= 2
        )
    print(
        "Every assignment of five distinct settings on the cube exposes a pair of the same trine."
    )


def check():
    native, reports = A["archive"]()
    table = {}
    for axis, minus in product(D["AXES"], (0, 1)):
        cases = list(D["enroll"](axis, minus))
        straight, original = direct(cases, native, 0)
        turned, rotated = direct(cases, native, 1)
        assert original == rotated
        z, x, y = old["fit"](straight)
        assert old["fit"](turned) == (z, -y, x)
        if minus:
            assert all(straight[s] == -table[axis][s] for s in range(8))
        else:
            table[axis] = straight
            if axis == 1:
                step = turned
        stats = leaves(cases, native, straight)
        assert sum(stats.values()) == 108 and set(stats) == set(range(8))
    for i, j in product((0, 1, 2, 4, 7), repeat=2):
        want = 1 if i == j else -F(1, 2) if 0 in (i, j) or i ^ j == 3 else F(1, 4)
        assert table[i][j] == want
    minimum(table)
    assert step == table[4] and step[0] == table[1][0] == -F(1, 2)
    mixed = tuple((a + b) / 2 for a, b in zip(table[1], table[2], strict=True))
    assert [j for j in range(8) if mixed[j] != step[j]] == [4, 7]
    assert ((1 + mixed[4]) / 2, (1 + step[4]) / 2) == (F(5, 8), 1)
    z, x, y = old["fit"](table["T"])
    assert (z, x, y) == (F(1, 4), F(3, 4), F(3, 2))
    assert (z + x + 2 * y) / 4 == 1
    for axis, leak, tied in ((0, F(1, 2), F(1, 4)), (1, F(3, 4), F(3, 8))):
        assert control(axis, reports, False) == (F(1, 2), leak, leak)
        assert control(axis, reports, True) == (tied, leak, leak)
    print(
        "All 12 poles, 108 choices, 64 records. M positive on 1 versus 5/8. T score 1."
    )
    print("Extra group exposes 1/2 versus 3/4. Reused order exposes 1/4 versus 3/8.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
