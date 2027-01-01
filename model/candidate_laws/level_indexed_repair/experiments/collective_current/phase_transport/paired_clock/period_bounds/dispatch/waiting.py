"""The local wait for B's ninth dispatch to U on mask 28."""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

F = run_path(str(Path(__file__).with_name("flight.py")))
A, B, C, U, V = (F[k] for k in "ABCUV")
Y, Z = (-1, -1), (-2, -1)


def check():
    edges, sends = F["constraints"](None)
    assert len(sends) == 8436
    for x, i, y, j in ((A, 24, Y, 24), (Y, 24, Z, 23), (Z, 24, B, 25),
                       (B, 27, U, 25), (U, 26, V, 25), (V, 26, A, 27)):
        assert sends[28, x, y, j] == i

    # Mask 19. The short enclosures require a longer wait at B3
    # before its first issue than at B9 before its third for equal d.
    for x, i, y, j in ((A, 3, Y, 4), (Y, 4, Z, 2), (B, 3, Z, 4),
                       (B, 9, U, 8), (U, 9, V, 8), (V, 9, A, 9)):
        assert sends[19, x, y, j] == i
    assert F["STEP"](B, 1) == Z
    # These three issues have the same position in a local group,
    # and the three matching arrivals are exactly twelve receipts apart.
    for (level, _, _, _, mask), words, _ in F["BASE"]["PATTERN"]["LAB"]["records"](True):
        if (level, mask) == (202, 19):
            assert sum(v >= 3 for v in words[B][:4]) == 3
            assert words[B][3] >= 3 and words[B][4] == 1
            assert sum(v >= 3 for v in words[B][:15]) == 9
            assert words[B][14] >= 3 and tuple(words[B][15:18]) == (0, 1, 2)
        if (level, mask) != (202, 28):
            continue
        for n in range(3):
            op = 6 + 24*n
            assert tuple(words[B][op-3:op]) == (0, 1, 2)
            assert words[B][op-4] >= 3 and words[B][op] >= 3
            assert F["STEP"](B, 2) == U
            assert sends[28, B, U, 1+12*n] == 3+12*n
            assert sum(v >= 3 for v in words[B][:op]) == 3+12*n

    period = 14400
    gap = period//12
    periods = dict.fromkeys({x for x, _, _, _, _ in edges}, period)
    for shape in ((2, 2, 2), (1, 1, 4), (1, 4, 1), (4, 1, 1)):
        patterns = {(0, x): (gap,)*12 for x in (B, C)}
        patterns[0, A] = tuple(g * (period//24) for g in shape)*4
        assert sum(patterns[0, A][i % 12] for i in range(23, 26)) == period//4

        def certify(d, w, margin):
            # A common d and common periods force the wait at all three
            # operations to equal w, since U's arrivals differ by one P.
            eq = [((0, B), 3+12*n, (28, U), 1+12*n, d+w) for n in range(3)]
            F["witness"](edges, periods, d, margin, patterns, eq)

        limit = min(period//72, patterns[0, A][2]//4)
        for d in (0, limit):
            for w in {0, gap-6*d}:
                certify(d, w, 0)
        certify(period//120, gap//5, 1)
        for percentage in (3, 51):
            certify(period//200, gap*percentage//100, 1)

    assert Fraction(1, 12) - 6 * Fraction(1, 120) == Fraction(2, 5*12)
    assert Fraction(1, 12) - 6 * Fraction(1, 144) == Fraction(1, 24)
    print("All four A shapes permit exactly 0 < W < P/12 - 6d at each allowed d.")
    print("At d = P/200, placements of 3% and 51% both work on the three issues.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
