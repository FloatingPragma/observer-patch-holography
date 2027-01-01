"""Rational checks on the last three adaptive equatorial measurements."""

from fractions import Fraction as F


def optimum(a, x):
    """Return exp(4g), g', the minimizing squared spread and the branch."""
    r = a + x
    if r * r <= 4 * a:
        return (r * r + 4 * a) ** 2, r / (r * r + 4 * a), F(0), 1
    if r < 4:
        return 16 * a * r * r, 1 / (2 * r), r * r - 4 * a, 2
    z = r - 4
    return (
        r * r * (z * z + 16 * a),
        1 / (2 * r) + z / (2 * (z * z + 16 * a)),
        4 * x,
        3,
    )


def product(a, x, v):
    r = a + x
    return (r * r + v + 4 * a) ** 2 - 4 * r * r * v


def main():
    branches = set()
    comparisons = 0
    for a in map(F, ("1/100", "1/4", "1", "3/2", "2", "3", "4", "12", "100")):
        for j in range(1, 12, 2):
            for step in range(65):
                x = (j - 1) ** 2 + F(2 * j * step, 64)
                y = 2 * (j * j + 1) - x
                px, dx, vx, bx = optimum(a, x)
                py, dy, vy, by = optimum(a, y)
                assert dx >= dy
                if step == 0:
                    assert (vx, vy) == (4 * x, 4 * y)
                    previous = px * py
                assert px * py >= previous
                previous = px * py
                for t, p, v, b in ((x, px, vx, bx), (y, py, vy, by)):
                    assert 0 <= v <= 4 * t and product(a, t, v) == p
                    assert p <= min(product(a, t, u * t) for u in range(5))
                    branches.add(b)
                comparisons += 1
    assert branches == {1, 2, 3}
    assert optimum(F(1), F(1))[0] == 64 < product(1, 1, 4)
    print(f"Verified three branches and {comparisons} paired comparisons.")


if __name__ == "__main__":
    main()
