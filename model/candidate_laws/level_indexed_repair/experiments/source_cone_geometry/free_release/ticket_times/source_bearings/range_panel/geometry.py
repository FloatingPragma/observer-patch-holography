"""Certify the dimensions and tangent angles allowed by a measured range panel."""

from fractions import Fraction as F
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RECORDS = run_path(str(HERE / "records.py"))
TANGENT = run_path(str(HERE.parent / "tangent/read.py"))
KERNEL = TANGENT["KERNEL"]
UNIT = KERNEL["UNIT"]
FIVE = KERNEL["certify_chart"]


def middle_and_error(box):
    """Bound the operator-norm error of a symmetric matrix by its largest absolute row sum."""
    middle = [[(lo + hi) // 2 for lo, hi in row] for row in box]
    error = max(
        sum(hi - value for (_, hi), value in zip(row, mid, strict=True))
        for row, mid in zip(box, middle, strict=True)
    )
    return middle, error


def positive(box):
    """Sylvester's criterion on an exact integer lower bound, by fraction-free elimination."""
    matrix, error = middle_and_error(box)
    n = len(matrix)
    for i in range(n):
        matrix[i][i] -= error
    prior = 1
    for k in range(n):
        pivot = matrix[k][k]
        if pivot <= 0:
            return False
        for i in range(k + 1, n):
            for j in range(i, n):
                numerator = pivot * matrix[i][j] - matrix[i][k] * matrix[k][j]
                value, rem = divmod(numerator, prior)
                assert not rem
                matrix[i][j] = matrix[j][i] = value
        prior = pivot
    return True


def gram(sq, inverse_radius):
    z = -(inverse_radius**2)
    return KERNEL["gram_box"](sq, (z, z))


def contrast_dimension(sq, top):
    """Prove the spherical Gram positive on the codimension-one space of zero-sum weights."""
    count = 48
    dx = top**2 / count
    for k in range(count):
        mid = (k + F(1, 2)) * dx
        entries = {}
        for q in {v for row in sq for v in row}:
            lo, hi = KERNEL["entry_interval"](-mid * q, -mid * q)
            # F_q(x)=(cos(sqrt(xq))-1)/x has |F'_q(x)| <= q²/24 including at zero.
            error = dx * q**2 / 48
            entries[q] = KERNEL["outward"](
                F(lo - UNIT, UNIT) / mid - error, F(hi - UNIT, UNIT) / mid + error
            )
        block = []
        for i in range(1, len(sq)):
            row = []
            for j in range(1, len(sq)):
                e = entries[sq[i][j]]
                a, b = entries[sq[i][0]], entries[sq[0][j]]
                row.append((e[0] - a[1] - b[1], e[1] - a[0] - b[0]))
            block.append(row)
        assert positive(block), (k, "insufficient precision for eleven contrasts")


def weights(box):
    """Solve the midpoint system against ones for a candidate separating vector."""
    mid, _ = middle_and_error(box)
    n = len(mid)
    rows = [[*map(F, row), F(1)] for row in mid]
    for j in range(n):
        v = rows[j][j]
        assert v
        rows[j] = [x / v for x in rows[j]]
        for i in range(n):
            if i != j:
                coef = rows[i][j]
                rows[i] = [a - coef * b for a, b in zip(rows[i], rows[j], strict=True)]
    w = [r[-1] for r in rows]
    assert min(w) > 0
    return [max(1, round(10**7 * x / max(w))) for x in w]


def inner_upper(box, w):
    return sum(
        wi * wj * el[1]
        for wi, row in zip(w, box, strict=True)
        for wj, el in zip(w, row, strict=True)
    )


def curvature_limit(sq):
    top = F(5, 3)
    assert top**2 * max(map(max, sq)) < 9
    n = len(sq)
    assert inner_upper(gram(sq, top), [1] * n) < 0
    contrast_dimension(sq, top)
    low, high = F(1), top
    assert positive(gram(sq, low))
    for _ in range(17):
        mid = (low + high) / 2
        if positive(gram(sq, mid)):
            low = mid
        else:
            high = mid
    assert positive(gram(sq, low))
    # The componentwise positive witness makes this strict exclusion persist at all larger
    # inverse radii in the shortest-arc domain. The trials above merely choose the bracket.
    high += high - low
    w = weights(gram(sq, low))
    assert inner_upper(gram(sq, high), w) < 0
    assert high - low < F(1, 90000)
    return low, high


def angle(box, indices):
    tri = [[box[i][j] for j in indices] for i in indices]
    dot, norm = TANGENT["tangent"](tri)
    return (
        dot,
        norm,
        degrees(acos(float(sum(dot) / 2) / sqrt(float(sum(norm) / 2 * UNIT)))),
    )


def angle_with_length_errors(sq, indices, cap, error):
    """Evaluate the extreme-curvature triangle with independent relative length errors."""
    # Rescale all true lengths by 1/(1-error). Every possible inverse radius in the
    # rescaled geometry is bounded by cap, by the separating vector in curvature_limit.
    stretch = (1 + error) / (1 - error)
    tri = [
        [
            KERNEL["entry_interval"](
                -(cap**2) * sq[i][j] * stretch**2, -(cap**2) * sq[i][j]
            )
            for j in indices
        ]
        for i in indices
    ]
    # At cap the upper perimeter stays below 2*pi and every longest side below pi.
    # 6 is a strict lower bound for 2*pi. Cauchy bounds the squared perimeter.
    sides = [sq[indices[i]][indices[j]] for i, j in ((0, 1), (0, 2), (1, 2))]
    assert cap**2 * stretch**2 * 3 * sum(sides) < 36
    dot, denom = TANGENT["tangent"](tri)
    assert denom[0] > 0
    # Even the most negative allowed dot exceeds -0.41 of the product of norms.
    assert dot[0] >= 0 or dot[0] ** 2 * 10000 < 41**2 * denom[0] * UNIT


def main():
    for key, dose, sites, (b, _c), d, marks, _prices in RECORDS["panels"]():
        if not marks:
            continue
        sq = [[d[i, j] for j in sites] for i in sites]
        # Lowest original five public station names fit; their successor is held out.
        assert sites[:6] == [16, 18, 20, 23, 25, 27]
        held = FIVE([row[:6] for row in sq[:6]], tolerance=F(1, 10**6))
        assert held["flat"] > 0
        assert all(held[t]["held_minors"] for t in ("spherical", "hyperbolic"))
        low, high = curvature_limit(sq)
        idx = [sites.index(i) for i in (b, 30, 2)]
        assert angle(gram(sq, F(1)), idx)[0][0] > 0
        angle_with_length_errors(sq, idx, high, F(8, 100))
        if (key, dose) == ("B3/0", 96):
            angle_with_length_errors(sq, idx, high, F(9, 100))
        ang = []
        for s in (low, high):
            dot, norm, theta = angle(gram(sq, s), idx)
            assert dot[1] < 0
            # cos(theta) > -1/10, checked without square roots or floating point.
            assert 100 * dot[0] ** 2 < norm[0] * UNIT
            ang.append(theta)
        print(
            f"{key}, dose {dose}: maximal inverse radius in ({float(low):.8f}, {float(high):.8f}); "
            f"limiting angle bracket endpoints {ang[0]:.7f}, {ang[1]:.7f} degrees."
        )
        print(
            "  Exact minimum round dimension 10; the sixth range site excludes the three-dimensional hyperbolic fit."
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
