"""Count distinguishable operations during each measured relay wait."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

F = run_path(str(Path(__file__).with_name("flight.py")))
A, B, C, U, V = (F[k] for k in "ABCUV")
Y, Z = (-1, -1), (-2, -1)


def check():
    lab = F["BASE"]["PATTERN"]["LAB"]
    [books] = [b for (level, rot, rev, j, q), b, _ in lab["records"](True)
               if (level, rot, rev, j, q) == (202, 1, True, 4, 28)]
    _, sends = F["constraints"](None, only=28)
    coefficient = {}
    for x, i, lo, hi, y, j in (
        (A, 24, 45, 48, Y, 24), (Y, 24, 47, 48, Z, 23),
        (Z, 23, 47, 50, B, 25), (B, 27, 51, 54, U, 25),
        (U, 25, 50, 52, V, 25), (V, 25, 49, 51, A, 27)
    ):
        word = books[x]
        local = word[lo-1:hi]
        assert local[0] >= 3 and local[-1] < 3 and F["STEP"](x, local[-1]) == y
        assert sum(a >= 3 for a in word[:lo]) == i
        assert sum(a >= 3 for a in word[:hi]) == sends[28, x, y, j]
        assert word[:hi].count(local[-1]) == sum(
            op == local[-1]+3 for op in [op for op in books[y] if op >= 3][:j])
        assert len(set(local)) == len(local) and len(local) in (2, 3, 4)
        # Four sharp answers give strictly more than one. With two or
        # three use the quarter bound for each adjacent orthogonal pair.
        coefficient[x] = Q(1) if len(local) == 4 else Q(len(local)-1, 4)
    total = sum(coefficient.values())
    assert total == Q(17, 4) and coefficient[B] == 1
    room = 1 - Q(51, 100) - Q(816 + 5*815, 10000)
    assert room == Q(9, 10000)
    assert 12*(total-coefficient[B])/room == Q(130000, 3)
    print("Full-operation coefficients", coefficient)
    print("Late alternative requires some E P / h above 130000/3.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
