"""Bound B's missed pointer turns using the matched B–Z–B return and two paths."""
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

F = run_path(str(Path(__file__).with_name("flight.py")))
A, B, C, U, V = (F[k] for k in "ABCUV")
Y, Z = (-1, -1), (-2, -1)
ORIGIN = {19: 0, 22: -12, 25: 12, 28: 24}
# (mask, credit of the first B issue's block, receipt of that issue at Z)
CASES = ((19, 3, 4), (22, 6, 7), (25, 12, 12), (28, 21, 21))
GAP = 10000


def limits():
    # Units of one B gap. A directed shortcut no slower than its five
    # legs forces the first wait to exceed the third in each trial.
    first = [Fraction(1 + 48*m, 100) for m in range(3)]
    third = [Fraction(3 + 48*m, 100) for m in range(3)]
    candidates = [(a, b) for a, b in product(first, third) if a > b]
    # A B–Z–B flight sum of at least 3% leaves no room for 97% at B5.
    assert [(a, b) for a, b in candidates if a + Fraction(3, 100) < 1] == [
        (Fraction(49, 100), Fraction(3, 100))]
    # At equal d, the five legs minus the shortcut cost 4d. The
    # two flights on the return to B cost 2d. Each bound is strict.
    bounds = {}
    for a, b in candidates:
        limit = min((a - b)/4, (1 - a)/2)
        bounds[b] = max(bounds.get(b, 0), limit)
    assert bounds == {Fraction(3, 100): Fraction(23, 200),
                      Fraction(51, 100): Fraction(3, 200)}
    return bounds


def waits(late):
    """One local choice at B for all four trials, using only this block so far."""
    by_contact, by_phase = {}, {}
    for (level, _, _, _, q), books, _ in F["BASE"]["PATTERN"]["LAB"]["records"](True):
        if level != 202 or q not in ORIGIN:
            continue
        credit = rank = 0
        for op, door in enumerate(books[B], 1):
            if door >= 3:
                credit += 1
                rank = 0
                continue
            if rank == 0:
                first = door
            rank += 1
            assert credit and first in (0, 1) and rank <= 3
            if rank == 3:
                assert sorted(books[B][op-3:op]) == [0, 1, 2]
            turns = 1 + late if first == 1 else int(late and rank == 3)
            wait = 100 * (rank + 48*turns)
            phase = (ORIGIN[q] + 4*(credit - 1) + rank) % 48
            assert by_phase.setdefault(phase, (door, wait)) == (door, wait)
            key = q, credit, F["STEP"](B, door)
            assert key not in by_contact
            by_contact[key] = op, wait
    for q, c, _ in CASES:
        assert by_contact[q, c, Z] == (2*c - 1, 4900 + 4800*late)
        assert by_contact[q, c + 6, U] == (2*c + 12, 300 + 4800*late)
    return by_contact


def check():
    edges, sends = F["constraints"](None)
    assert len(sends) == 8436
    # Each issue is matched by directed ordinal to the indicated receipt.
    # Both paths and the short return lie in a single trial in every case.
    for q, c, z in CASES:
        for x, i, y, j in (
            (A, c, Y, z), (Y, z, Z, z - 2), (B, c, Z, z), (Z, z, B, c + 1),
            (B, c + 6, U, z + 4), (U, z + 5, V, z + 4), (V, z + 5, A, c + 6),
        ):
            assert sends[q, x, y, j] == i
    bounds = limits()
    periods = dict.fromkeys({x for x, *_ in edges}, 12*GAP)
    patterns = {(0, x): (GAP,)*12 for x in (A, B, C)}
    for late in (False, True):
        dispatch = waits(late)
        ceiling = bounds[Fraction(dispatch[28, 27, U][1], GAP)] * GAP
        assert ceiling.denominator == 1
        # Weak solutions at both endpoints, strict at one interior d.
        for d, margin in ((0, 0), (100 if late else 1000, 1), (int(ceiling), 0)):
            fixed = []
            for (q, x, y, j), i in sends.items():
                if x == B:
                    _, wait = dispatch[q, i, y]
                    fixed.append(((0, B), i, F["station"](q, y), j, wait + d))
            assert len(fixed) == len(dispatch) == 116
            F["witness"](edges, periods, d, margin, patterns, fixed)
    return {"transfers": len(sends), "issues": len(dispatch), "ceilings": bounds}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
