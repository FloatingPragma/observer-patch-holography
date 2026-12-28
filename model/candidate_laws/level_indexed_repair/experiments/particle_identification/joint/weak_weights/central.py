"""Check the central selection rule against the committed one-cell exterior roster."""

from fractions import Fraction
from itertools import product
from math import pi, sin
from pathlib import Path
import re


def lean_column(source, name):
    match = re.search(rf"^def {name} : Fin 10 → ℤ := !\[([^\]]+)\]", source, re.M)
    if match is None:
        raise ValueError(f"Missing exterior column {name}")
    return tuple(int(entry) for entry in match[1].split(","))


def check():
    root = Path(__file__).resolve().parents[7]
    source = (root / "Lean/Screen/ExteriorSelection.lean").read_text()
    rows = list(
        zip(lean_column(source, "weakDim"), lean_column(source, "charge"), strict=True)
    )
    assert len(rows) == 10
    rows.extend([(1, 0), (1, 0)])  # Exterior vacuum and top singlets.
    bidegrees = product(range(4), range(3))
    assert sorted(rows) == sorted(
        (2 if w == 1 else 1, -2 * c + 3 * w) for c, w in bidegrees
    )
    doublets = {q for dim, q in rows if dim == 2}
    singlets = {q for dim, q in rows if dim == 1}
    assert doublets == {-3, -1, 1, 3} and singlets == {-6, -4, -2, 0, 2, 4, 6}

    defects = {
        left - right + sign * 3
        for left, right, sign in product(doublets, singlets, (-1, 1))
    }
    assert defects == set(range(-12, 13, 2))
    wrong = defects - {0}
    aliases = {
        order: sorted(k for k in wrong if k % order == 0) for order in range(1, 8)
    }
    assert all(aliases[order] for order in range(1, 7)) and not aliases[7]
    assert {k % 7 for k in wrong} == set(range(1, 7))

    # Swap the two physical right singlets of an ordinary colour triplet doublet.
    # The lower scalar vacuum and the orientation of the weak ladder stay fixed.
    left = 1
    scalar = 3
    for sign, right in ((1, -2), (-1, 4)):
        assert left in doublets and right in singlets
        left_amplitude = -Fraction(sign, 2) + Fraction(left, 6)  # a=-1, b=g=g'=1
        assert left_amplitude == Fraction(right, 6)
        assert left - right + sign * scalar == sign * 6
        assert left - (left + sign * scalar) + sign * scalar == 0
    rates = [Fraction(q, 6) ** 2 for q in (-2, 4)]
    assert rates == [Fraction(1, 9), Fraction(4, 9)]

    # An outside scalar with q_H=5 permits a nonzero defect invisible at order seven.
    assert 3 in doublets and -6 in singlets and 3 - (-6) + 5 == 2 * 7
    print(
        f"Doublets {sorted(doublets)}, singlets {sorted(singlets)}, defects {sorted(defects)}"
    )
    print("Smallest alias-free order on this roster: 7")
    print(
        f"Nearest wrong chord {2 * sin(pi / 7):.9f}; minimum bright loss / visibility {sin(pi / 7) ** 2:.9f}"
    )
    print(
        f"Swapped right partners, a=-1, b=1: equal chiral rates {rates[0]}, {rates[1]}; defects +6, -6"
    )


if __name__ == "__main__":
    check()
