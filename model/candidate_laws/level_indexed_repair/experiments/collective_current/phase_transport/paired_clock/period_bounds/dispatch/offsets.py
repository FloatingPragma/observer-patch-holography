"""Independent transit bounds for two repeated placements of B's third issue."""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

F = run_path(str(Path(__file__).with_name("flight.py")))
BASE = F["BASE"]
A, B, C, U, V = (F[k] for k in "ABCUV")
Y, Z = (-1, -1), (-2, -1)
GAP = 600000
FLOOR = 48900
BU = 48960


def schedules():
    data, ranks = {}, {}
    for (level, rot, desc, j, q), books, marks in BASE["PATTERN"]["LAB"]["records"](True):
        if level != 202 or q not in BASE["MASKS"]:
            continue
        assert (rot, desc, j, len(books)) == (1, True, 4, 85)
        data[q] = BASE["comparisons"](books, marks)
        i = rank = 0
        for op, door in enumerate(books[B], 1):
            if door >= 3:
                i += 1
                rank = 0
            else:
                rank += 1
                y = F["STEP"](B, door)
                assert i and 1 <= rank <= 3 and (q, i, y) not in ranks
                ranks[q, i, y] = rank, op
    return data, ranks


def check():
    data, ranks = schedules()
    _, sends = F["constraints"](None)
    assert len(sends) == 8436
    for q, x, i, y, j in ((19, A, 3, Y, 4), (19, Y, 4, Z, 2), (19, B, 3, Z, 4),
                          (19, B, 9, U, 8), (19, U, 9, V, 8), (19, V, 9, A, 9),
                          (28, B, 3, U, 1), (28, U, 2, V, 1), (28, V, 2, A, 3)):
        assert sends[q, x, y, j] == i
    assert ranks[19, 3, Z] == (1, 5) and ranks[19, 9, U] == (3, 18)

    assert sends[28, U, B, 26] == 24 and sends[28, U, V, 25] == 26
    for (level, _, _, _, mask), books, _ in BASE["PATTERN"]["LAB"]["records"](True):
        if (level, mask) == (202, 28):
            assert tuple(books[U][47:52]) == (3, 2, 5, 4, 0)
            assert sum(a >= 3 for a in books[U][:48]) == 24
            assert F["STEP"](U, 2) == B and F["STEP"](U, 0) == V

    def verify(reset, late, margin, local=False):
        def site(q, x):
            return (q, x) if reset else F["station"](q, x)

        edges = {(site(q, x), i, site(q, y), j, 0)
                 for q, panel in data.items() for x, i, y, j in panel}
        fixed = []
        for (q, x, y, j), i in sends.items():
            if not i:  # before the first local receipt, unrestricted origin
                assert x != B
                continue
            wait = 0
            if x == B:
                rank, op = ranks[q, i, y]
                wait = rank * (GAP // 100)
                if q == 28 and op in (6, 30, 54):
                    assert rank == 3 and y == U and (i, j) == (op//2, op//2-2)
                    wait += late * 48 * (GAP // 100)
                    fixed.append((site(q, B), i, site(q, U), j, wait + BU))
            # For any other reader a finite run of ordered issues can
            # fit sufficiently near the preceding receipt using strict slack.
            edges.add((site(q, x), i, site(q, y), j, wait + FLOOR))
        assert len(fixed) == 3
        bound = (5 * FLOOR + GAP//50 if reset else
                 4 * FLOOR + BU + (2 + 48 * late) * (GAP//100))
        # Upper bound on the Z4 receipt, measured from B3 + one percent.
        if local:
            # U25 to U26 is contained in the residual after six flights.
            bound = GAP - (3 + 48*late)*(GAP//100) - BU - 5*FLOOR
            edges.add((site(28, U), 25, site(28, U), 26, bound - 120*margin))
            # Simultaneously approach the minimum U24 to U25 interval.
            # B26 follows U24 by strictly more than the flight floor.
            edges.add((site(28, B), 26, site(28, U), 24, -FLOOR - 100*margin))
        else:
            edges.add((site(19, Z), 4, site(19, B), 3, -(GAP//100 + bound + 12*margin)))
        periods = dict.fromkeys({x for x, _, _, _, _ in edges}, 12*GAP)
        patterns = {site(q, x): (GAP,)*12 for x in (A, B, C) for q in data}
        # delay=1 makes the last column an integer edge length in these units.
        F["witness"](edges, periods, 1, margin, patterns, fixed)
        return Fraction(bound, GAP)

    for reset in (False, True):
        for late in (False, True):
            ratio = verify(reset, late, 0)
            assert ratio == verify(reset, late, 1)
            assert ratio == Fraction(4275 if reset else (9076 if late else 4276), 10000)
            upper = verify(reset, late, 0, local=True)
            assert upper == verify(reset, late, 1, local=True)
            assert upper == Fraction(9 if late else 4809, 10000)
            lower = 1 + Fraction(3 + 48*late, 100) + Fraction(FLOOR + BU, GAP)
            assert upper/lower == (Fraction(1, 1859) if late else Fraction(1603, 3977))
            print("reset", reset, "late", late, "B5 flight >", ratio,
                  "U gap <", upper, "U ratio <", upper/lower)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
