"""A six-setting Alice test using three independent perfect-word copies."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod


SIGNS = (-1, 1)
ALL = tuple(product((-1, 0, 1), repeat=3))
J = (1, 0, 0)
BITS = ((0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0))


def queries(z):
    """All flags first. Request only already available signs."""
    a, b, c = z
    if a and b and c:
        # C then B then A
        return int(b * c < 0), int(c > 0), 0
    if a and b:
        # B then A
        return int(b > 0), 0, None
    if a and c:
        # A then C
        return 1, None, int(a < 0)
    return 0 if a else None, 1 if b else None, 0 if c else None


def award(z, x, y, w):
    a, b, c = z
    if a and b and c:
        if c > 0:
            return 4
        if b < 0:
            return 2
        return 8 if a < 0 else 0
    if a and b:
        if b < 0:
            return 2
        return 4 * (1 - w) if a < 0 else 0
    if a and c:
        if a < 0:
            return 2 + w + 2 * y - y * w
        return 4 if c > 0 else 0
    if b and c:
        return (2 if b < 0 else 4) if c > 0 else 0
    if a:
        return 1 + w - y + y * w - x - x * y
    if b:
        return (1 - x) * (1 + w)
    if c > 0:
        return 2 * (1 + x)
    return 0


def table_classes():
    """Every deterministic Alice table, up to the twelve independent flips."""
    for mask in product(range(4), repeat=3):
        # In each slot the two repeated bits may separately reverse sign.
        # All six singleton entries and one of each repeated pair are +1.
        rows = tuple(
            tuple(
                -1 if bits[(i + 1) % 3] and mask[i] & (1 << bits[i]) else 1
                for i in range(3)
            )
            for bits in BITS
        )
        yield mask, rows


def local():
    # The two unpaid contexts use the complementary indices, with bits
    # 000 and 111. A pair of corrected signs agrees positively or
    # negatively in one way each, and disagrees in two ways.
    permitted = {
        u: [
            z
            for z in ALL
            if all(
                j is None or j == J[i] or z[i] == u[i] for i, j in enumerate(queries(z))
            )
        ]
        for u in ALL
    }
    best = {}
    hist = Counter()
    classes = 0
    for mask, rows in table_classes():
        totals = Counter()
        for flips in product(SIGNS, repeat=6):
            corrected = tuple(
                tuple(raw[i] * flips[2 * i + bits[i]] for i in range(3))
                for bits, raw in zip(BITS, rows, strict=True)
            )
            pay = {}
            for z in ALL:
                indices = queries(z)
                if all(
                    j != J[i] or all(line[i] == z[i] for line in corrected)
                    for i, j in enumerate(indices)
                ):
                    pay[z] = sum(award(z, *line) for line in corrected)
            maxima = {
                u: max(pay[z] for z in allowed if z in pay)
                for u, allowed in permitted.items()
            }
            g2, g3, g4, g5, g8, g9 = flips
            for g0, g1, g6, g7, g10, g11 in product(SIGNS, repeat=6):
                u = ((g0 + g1) // 2, (g6 + g7) // 2, (g10 + g11) // 2)
                value = maxima[u]
                coset = (g0, g10, g4 * g6, g2 * g5 * g7)
                totals[coset] += value
                if mask == (0, 0, 0):
                    hist[Q(value, 4)] += 1
        assert len(totals) == 16
        classes += len(totals)
        bad = tuple(i for i, m in enumerate(mask) if m)
        best[bad] = max(best.get(bad, Q(0)), Q(max(totals.values()), 4 * 256))
    assert len(best) == 8 and classes == 1024
    assert hist == {0: 1600, 1: 672, 2: 1048, 3: 48, 4: 664, 8: 64}
    print("Maximum by inconsistent slots", {str(k): str(v) for k, v in best.items()})
    assert max(best.values()) == Q(95, 64)
    return max(best.values())


def observed():
    # The decoded conditional law fixes each matched answer.
    # The other answers are independent and fair.
    totals = [Q(0)] * 4
    for z in ALL:
        assert max(award(z, *a) for a in product(SIGNS, repeat=3)) <= 8
        answers = [(z[i],) if j == J[i] else SIGNS for i, j in enumerate(queries(z))]
        value = Q(sum(award(z, *a) for a in product(*answers)), prod(map(len, answers)))
        assert value == award(z, 0, 0, 0)
        totals[3 - z.count(0)] += value
    assert totals == [0, 6, 22, 28]

    def score(p):
        result = sum(
            v * (p / 2) ** s * (1 - p) ** (3 - s) for s, v in enumerate(totals)
        )
        assert result == 3 * p - p**2 / 2 + p**3
        return result

    return score


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    target = observed()
    bound = local()
    assert target(Q(4951852090, 10**10)) < bound < target(Q(4951852091, 10**10))
    assert target(Q(1, 2)) - bound == Q(1, 64)
    print("Local", bound, "at half", target(Q(1, 2)), "gap", Q(1, 64))
