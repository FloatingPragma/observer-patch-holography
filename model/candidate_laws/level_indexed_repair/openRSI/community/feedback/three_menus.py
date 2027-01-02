"""Ordinary local bound from all 2^18 Alice strategies, without consistency assumptions."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

SOURCE = run_path(str(Path(__file__).with_name("three_test.py")))
# Three local coordinate numbers in each of the six Alice settings.
# Negative bit n of Bob's menu changes the sign at every occurrence of n.
CONTEXTS = ((2, 4, 8), (2, 5, 9), (3, 4, 9), (3, 5, 8), (0, 6, 10), (1, 7, 11))
POINTS = sum(CONTEXTS, ())
# Linear constraints specified as integer bit masks, even parity required.
MAIN_CHECKS = (1, 1024, 80, 164)
SMALL_CHECKS = (3521, 694, 1141, 1810, 834)


def scores():
    # Interpret an 18-bit number as all corrected Alice replies. Any record
    # violating one match is dominated by the all-failure score zero.
    answers = tuple(product((1, -1), repeat=3))
    awards = {}
    for z in product((-1, 0, 1), repeat=3):
        qs = SOURCE["queries"](z)
        amounts = [SOURCE["award"](z, *a) for a in answers]
        assert max(amounts) <= 8
        if max(amounts) <= 0:
            continue
        mask = pattern = 0
        for i, n in enumerate(POINTS):
            j = i % 3
            if n // 2 % 2 == qs[j]:
                mask |= 1 << i
                if z[j] == -1:
                    pattern |= 1 << i
        # Reorder to make the first of the three signs the low bit.
        values = [
            SOURCE["award"](z, *[1 - 2 * ((k >> j) & 1) for j in range(3)])
            for k in range(8)
        ]
        awards[z] = mask, pattern, values
    # Include all incoherent assignments as well as the factorized ones.
    res = bytearray(1 << 18)
    for mask, pattern, t in awards.values():
        free = [1 << i for i in range(18) if not mask >> i & 1]
        assignments = [pattern]
        for b in free:
            assignments.extend([a | b for a in assignments])
        for a in assignments:
            total = t[a & 7] + t[a >> 3 & 7] + t[a >> 6 & 7] + t[a >> 9 & 7]
            if total > res[a]:
                res[a] = total
    return res


def bound(values, equations):
    flips = [
        sum(((g >> n) & 1) << j for j, n in enumerate(POINTS))
        for g in range(4096)
        if all((g & m).bit_count() % 2 == 0 for m in equations)
    ]
    assert len(set(flips)) == len(flips) == 1 << (12 - len(equations))
    # The menu forms a group of bit flips, so complete cosets give equal sums.
    done = bytearray(len(values))
    best = 0
    for i in range(len(done)):
        if done[i]:
            continue
        total = 0
        for g in flips:
            a = i ^ g
            assert not done[a]
            done[a] = 1
            total += values[a]
        best = max(total, best)
    assert all(done)
    return Q(best, 4 * len(flips))


def execute(g, physical):
    """Run the adaptive decision tree with physical flags and fresh raw signs."""
    signs = [0] * 3
    questions = [None] * 3

    def ask(h, j):
        assert questions[h] is None and physical[h]
        questions[h] = j
        signs[h] = physical[h] * g[4 * h + 2 * j]
        return signs[h]

    a, b, c = map(bool, physical)
    if a and b and c:
        third = ask(2, 0)
        second = ask(1, int(third == 1))
        ask(0, int(third != second))
    elif a and b:
        ask(0, int(ask(1, 0) == 1))
    elif a and c:
        ask(2, int(ask(0, 1) == -1))
    else:
        if a:
            ask(0, 0)
        if b:
            ask(1, 1)
        if c:
            ask(2, 0)
    assert SOURCE["queries"](signs) == tuple(questions)
    return tuple(signs), questions


def product_value(equations):
    # At half success each raw sign has mass 1/4 and failure has mass 2/4.
    # Use eight equiprobable auxiliary Alice sign triples for each record.
    for mask in range(4096):
        if any((mask & m).bit_count() % 2 for m in equations):
            continue
        g = [1 - 2 * ((mask >> i) & 1) for i in range(12)]
        words = [g[2 * i] * g[2 * i + 1] for i in range(6)]
        total = 0
        records = set()
        for physical in product((-1, 0, 1), repeat=3):
            z, j = execute(g, physical)
            records.add(z)
            for t, context in enumerate(CONTEXTS):
                answers = []
                for h, n in enumerate(context):
                    if (n // 2) % 2 == j[h]:
                        raw = physical[h] * words[n // 2] ** (n % 2)
                        assert raw * g[n] == z[h]
                        answers.append((raw * g[n],) * 2)
                    else:
                        answers.append((g[n], -g[n]))
                if t < 4:
                    total += 2 ** physical.count(0) * sum(
                        SOURCE["award"](z, *a) for a in product(*answers)
                    )
        assert len(records) == 27 and Q(total, 4 * 8 * 64) == Q(3, 2)


def check():
    product_value(MAIN_CHECKS)
    product_value(SMALL_CHECKS)
    values = scores()
    for eq, wanted in [
        ((), Q(95, 64)),
        (MAIN_CHECKS, Q(95, 64)),
        (SMALL_CHECKS, Q(191, 128)),
        (tuple(1 << j for j in range(12)), Q(8)),
    ]:
        value = bound(values, eq)
        print(1 << (12 - len(eq)), "Bob settings, maximum ordinary local score", value)
        assert value == wanted


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
