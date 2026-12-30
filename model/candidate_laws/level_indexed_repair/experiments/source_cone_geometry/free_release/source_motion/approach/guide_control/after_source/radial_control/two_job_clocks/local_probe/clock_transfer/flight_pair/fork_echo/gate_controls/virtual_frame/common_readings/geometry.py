"""Construct two Euclidean charts with the same signed contacts and two work lengths."""

from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from runpy import run_path

REALIZE = run_path(str(Path(__file__).resolve().parents[1] / "positions.py"))["realize"]
A = Q(2, 3)


def det(b, c, z):
    """Gram determinant for equal squared contact length A."""
    return A**3 + 2 * b * c * z - A * (b * b + c * c + z * z)


def check(rows, edges):
    stars = {tuple(row["homes"][:4]) for row in rows}
    (star,) = stars
    y, f, o, p = star
    frame = REALIZE(edges, star)
    assert len(frame) == 26 and len(edges) == 28
    assert all(sum(x) in (0, 1) for x in frame.values())

    def diff(left, right):
        return tuple(a - b for a, b in zip(frame[left], frame[right], strict=True))

    # In every chart, each paid contact is a single signed basis vector.
    assert all(sum(abs(n) for n in diff(left, right)) == 1 for left, right in edges)
    offsets = {diff(left, right) for left, right in combinations(frame, 2)}

    # With both straight lengths one, z is the O.P inner product.
    b = c = Q(1, 6)
    lo = 2 * b * b / A - A
    assert lo == Q(-7, 12) and 2 * (A - lo) == Q(5, 2)
    assert det(b, c, lo) == 0 and det(b, c, b) == Q(1, 4)
    assert all(not (v == w == -2 * u) for u, v, w in offsets)
    # Every intermediate z gives a positive-definite Gram matrix by
    # (A-z)*(A*(A+z)-2*b*b)>0. At z=A, O and P coincide.

    total = 0
    for row in rows:
        for table in row["ranges"].values():
            # Now calibrate against the two ACTUAL recorded work lengths.
            b, c = A - table[f, o] / 2, A - table[f, p] / 2
            z = A - table[o, p] / 2
            assert 0 < b < A and 0 < c < A and 0 < table[o, p] < Q(11, 10)
            assert det(b, c, z) > 0  # 3D chart with all three opposite lengths
            bv, cw = A * A - b * b, A * A - c * c
            # In the plane put O and P on opposite sides of the F axis.
            # Null offsets must vanish on both axes. Check the radical
            # condition by signs and exact squares, including zeros.
            for u, v, w in offsets:
                same_point = (
                    A * u + b * v + c * w == 0
                    and v * w >= 0
                    and v * v * bv == w * w * cw
                )
                assert not same_point
            # Planar OP² = 2A - 2*(bc - sqrt(bv*cw))/A. Verify > 12/5.
            required = b * c + A * (Q(6, 5) - A)
            assert required > 0 and bv * cw > required**2
            total += 1
    assert total == 128
    print("128 work tables admit 26 distinct stations in both charts.")
    print(
        "With both purchased lengths fixed exactly, planar OP² > 12/5;",
        "the measured third squared work length is < 11/10.",
    )
