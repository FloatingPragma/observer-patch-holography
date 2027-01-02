"""Exact certificate for arbitrary three-wing tables. See SHARP_THREE.md."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import lcm, prod

# One bit per wing, one column per selected tuple. Classes may be renamed.
LABELS = range(4)
AXES = range(3)
MASKS = (0, 3, 6, 5)
CLASS = tuple(tuple(m >> i & 1 for m in MASKS) for i in AXES)
# Rational outer bounds for alpha=(3-sqrt(5))/2 and eta=alpha^2.
LOW = F(3819, 10000)
HIGH = F(381967, 1000000)
TARGET = F(1459, 10000)
LIMIT = F(31, 50)
BIG = F(3, 2)
SMALL = F(51, 200)
GRID = 320000
# Each string is one nonnegative array. Its first number is its diagonal.
# Blocks select coordinate zero, rows coordinate one, digits coordinate two.
WITNESSES = (
    "2011 1111 1001 0101  1111 0211 1010 0110  0110 0101 1120 1111  1010 1001 1111 1102",
    "8035 5032 3003 0000  4435 0835 4040 0440  0440 0808 4480 4848  4040 5005 3443 4408",
    "6033 3232 3003 0202  3223 0633 3030 0440  0220 0404 2460 2644  3030 3003 2433 2406",
    "6033 2332 4004 0303  2323 0633 2020 0330  0330 0303 4260 4233  4040 2002 6244 4206",
    "6024 4426 2002 0404  3324 0624 3030 0330  0330 0202 3360 3232  3030 4004 2332 3306",
    "6042 3342 3003 0303  4462 0642 4040 0220  0440 0303 3360 3223  2020 3003 2323 3306",
    "4022 1120 3003 0101  1102 0422 1010 0330  0110 0303 2240 2433  3030 1001 4233 2204",
    "4013 3214 1001 0202  2103 0413 2020 0330  0110 0202 1340 1432  2020 3003 0321 1304",
    "4031 2130 2002 0101  3241 0431 3030 0220  0220 0303 1340 1423  1010 2002 0312 1304",
    "4013 2314 2002 0303  1203 0413 1010 0220  0220 0101 3140 3021  3030 2002 4132 3104",
    "4031 1230 3003 0202  2341 0431 2020 0110  0330 0202 3140 3012  2020 1001 4123 3104",
    "4022 3324 1001 0303  3342 0422 3030 0110  0330 0101 2240 2011  1010 3003 0211 2204",
    "4040 4040 0000 0000  1230 0440 1010 0220  0220 0404 3140 3324  3030 4004 2130 3104",
    "4004 4004 0000 0000  2314 0404 2020 0110  0330 0404 3140 3214  2020 4004 1120 3104",
)


def functions():
    for index, text in enumerate(WITNESSES):
        values = tuple(int(d) for d in text if d != " ")
        assert len(values) == 64 and min(values) >= 0
        scale = values[0]
        assert scale > 0 and all(values[21 * j] == scale for j in LABELS)
        if index >= 12:
            target = index - 10
            assert all(
                values[4 * i + j] == scale * int(i in (0, 1) and j in (0, target))
                for i, j in product(LABELS, repeat=2)
            )
        for i, step in enumerate((16, 4, 1)):
            for start in range(64):
                if start // step % 4 == 0:
                    assert (
                        sum(
                            (1 - 2 * CLASS[i][j]) * values[start + step * j]
                            for j in LABELS
                        )
                        == 0
                    )
        # Product expectation of scale*diagonal - TARGET*witness.
        yield tuple(
            scale * TARGET.denominator * (j % 21 == 0) - TARGET.numerator * v
            for j, v in enumerate(values)
        )


def preliminary():
    ball = [{m for m in range(8) if (m ^ c).bit_count() <= 1} for c in range(8)]
    for mask in range(256):
        words = {m for m in range(8) if mask >> m & 1}
        if any((7 ^ m) in words for m in words) or any(words <= b for b in ball):
            continue
        if any(len({m >> i & 1 for m in words}) <= 1 for i in AXES):
            continue
        assert words in (set(MASKS), {7 ^ m for m in MASKS})
    # alpha is the root of z=(1-z)^2 in (0,1/2).
    assert LOW < (1 - LOW) ** 2 and HIGH > (1 - HIGH) ** 2
    assert HIGH**2 < TARGET < F(1, 4)
    assert (1 - HIGH) / 4 > TARGET
    assert LOW * ((LOW + LIMIT) / (1 + LIMIT)) ** 2 > TARGET
    assert HIGH / BIG < SMALL
    assert (F(1, 2) - TARGET) * (1 - 4 * TARGET) > TARGET


def vectors(i, lo, hi, caps):
    # All entries in one vector share a common positive denominator.
    scale = lcm(GRID, *(cap.denominator for cap in caps))
    first, second = ([j for j in LABELS if CLASS[i][j] == b] for b in (0, 1))
    result = []
    for r, j, k in product((lo, hi), first + [None], second + [None]):
        q = [(GRID - r if c else r) * (scale // GRID) for c in CLASS[i]]
        for t in (j, k):
            if t is not None:
                q[t] += scale // caps[t].denominator * caps[t].numerator
        result.append(tuple(q))
    assert len(result) == 18
    return result


def covers(witness, rows):
    # Multilinear form on every triple of vertices. Contract one axis at a time.
    for a, b, c, d in rows[0]:
        mid = [
            a * witness[j]
            + b * witness[j + 16]
            + c * witness[j + 32]
            + d * witness[j + 48]
            for j in range(16)
        ]
        for e, f, g, h in rows[1]:
            v, w, x, y = [
                e * mid[j] + f * mid[4 + j] + g * mid[8 + j] + h * mid[12 + j]
                for j in LABELS
            ]
            for i, j, k, m in rows[2]:
                if i * v + j * w + k * x + m * y < 0:
                    return False
    return True


def box(lows, width, witnesses):
    # Wings one and two sorted so that x_1 <= x_2.
    if lows[1] > lows[2] + width:
        return "order"
    lower = [
        [F(GRID - lo - width if c else lo, GRID) for c in CLASS[i]]
        for i, lo in enumerate(lows)
    ]
    base = [prod(row[j] for row in lower) for j in LABELS]
    if max(base) >= TARGET:
        return "inactive"
    small_side = lows[0] + width <= GRID // 2
    caps = []
    for i in AXES:
        row = []
        for j in LABELS:
            limits = []
            den = base[j] / lower[i][j] - TARGET
            if den > 0:
                limits.append((TARGET - base[j]) / den)
            if i and j == 0:
                limits.append(LIMIT)
            if not limits:
                if not (small_side and i == j == 0):
                    return None
                limits.append(BIG)
            row.append(min(limits))
        caps.append(row)
    special = small_side and caps[0][0] >= BIG
    if special:
        caps[0][0] = BIG

    def vertices(cap):
        return [vectors(i, lo, lo + width, cap[i]) for i, lo in enumerate(lows)]

    rows = vertices(caps)
    if not any(covers(witness, rows) for witness in witnesses[:12]):
        return None
    if not special:
        return "regular"
    # For u_00 >= 3/2, the coefficient proof allows setting u_00 to
    # zero. Either u_22 or u_23 vanishes and chooses the last witness.
    for j in (2, 3):
        reduced = [row.copy() for row in caps]
        reduced[0][0] = reduced[2][j] = F(0)
        for i in (1, 2):
            reduced[i][0] = min(reduced[i][0], SMALL)
        if not covers(witnesses[10 + j], vertices(reduced)):
            return None
    return "both"


def certificate():
    witnesses = tuple(functions())
    assert len(witnesses) == 14
    assert GRID % 2 == 0 and (GRID * LOW).denominator == 1
    low = int(GRID * LOW)
    half = GRID // 2
    stack = [((low,) * 3, half - low), ((half,) * 3, half - low)]
    stats = Counter()
    while stack:
        lows, width = stack.pop()
        stats["visited"] += 1
        verdict = box(lows, width, witnesses)
        if verdict:
            stats[verdict] += 1
            continue
        assert width > 1 and width % 2 == 0, (lows, width)
        h = width // 2
        for offset in product((0, h), repeat=3):
            stack.append((tuple(lows[i] + offset[i] for i in AXES), h))
        stats["split"] += 1
    assert stats["visited"] == 2 + 8 * stats["split"]
    print("Three-wing certificate for (7 - 3 sqrt(5))/2", dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    preliminary()
    certificate()
