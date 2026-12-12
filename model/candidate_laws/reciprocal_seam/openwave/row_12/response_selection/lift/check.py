"""Exact checks for the integer lifts of the signed material pulses."""

from fractions import Fraction as F
from itertools import product
from math import gcd


def require(test, name):
    if not test:
        raise ArithmeticError(name)


def rank(rows):
    matrix = [[F(x) for x in row] for row in rows]
    height = 0
    for j in range(len(matrix[0])):
        for i in range(height, len(matrix)):
            if matrix[i][j]:
                matrix[height], matrix[i] = matrix[i], matrix[height]
                break
        else:
            continue
        row = matrix[height]
        for k in range(height + 1, len(matrix)):
            factor = matrix[k][j] / row[j]
            matrix[k] = [x - factor * y for x, y in zip(matrix[k], row)]
        height += 1
    return height


def gram(r, s):
    # Consecutive pairs are opposite. The colour and weak projectors have
    # summed overlap 4/5 away from the two directions of the same axis.
    def entry(p, q):
        old = 2 if p == q else 0 if p // 2 == q // 2 else F(4, 5)
        return old + 2 * (r + s) + 3 * r * r + 2 * s * s

    return [[entry(p, q) for q in range(12)] for p in range(12)]


def pulse(r, s, denominator):
    # Each projector commutes with each block shift, so we can compare
    # eigenphases on the same eigenvectors. Include the double and vacancy.
    reference = (1, 0, 0, -1, 0, -1, 0)
    candidate = (r + 1, r, r, -1 - s, -s, -1 - 2 * s, 0)
    return all((u - v) % denominator == 0 for u, v in zip(reference, candidate))


def moments(q):
    # Equal mixture of the two probe outcomes with uniform minority position.
    rows = [
        (2 * q - i, 2 * q - j, 2 * q - k, -p)
        for i, j, k, p in product((0, 1), repeat=4)
        if i + j + k + p == 2
    ]
    require(len(rows) == 6, "Weak assignments")
    columns = list(zip(*rows))
    centered = [[x - F(sum(col), 6) for x in col] for col in columns]
    cov = [[sum(i * j for i, j in zip(x, y)) / 6 for x in centered] for y in centered]
    for i, row in enumerate(cov):
        require(
            all(x == F(4 * (i == j) - 1, 12) for j, x in enumerate(row)),
            "Grouped covariance",
        )
    require(rank(cov) == 3, "Grouped covariance rank")
    joint = sum(x[3] * sum(x) for x in rows) / 6
    require(joint == 1 - 3 * q, "Uncentered probe comparison")
    for row in rows:
        require(sum(row) == 6 * q - 2, "Enclosing charge")
        require((sum(row[:3]) > 0) == (row[3] == -1), "Upper-rich sign")


def check(n, m):
    r, s = 12 * m * (2 * n + 1), 12 * m * (3 * n + 2)
    a, b = 1 + 3 * r, 1 + 2 * s
    require(b - a == 12 * m and gcd(a, b) == 1, "Primitive slope")
    require(pulse(r, s, 12), "Twelfth-turn pulse")
    require(pulse(r, s, 5) == (m % 5 == 0), "Separate fifth-turn pulse")
    require((b - a) % 12 == 0 and ((b - a) % 60 == 0) == (m % 5 == 0), "Closure")
    require(gcd(2 * a, 3 * b) == 1, "Primitive central weights")
    require(gcd(3 * 2 * a, 2 * 3 * b) == 6, "Covering kernel")
    g = gram(r, s)
    norm = F(a**2, 3) + F(b**2, 2)
    require(all(sum(row) == 12 * norm for row in g), "Mean norm")
    require(rank(g) == 12, "Generator rank")
    require(rank([[x - norm for x in row] for row in g]) == 11, "Difference rank")
    q = (F(1, 3) + r) / b
    require((F(-1, 2) - s) / b == F(-1, 2), "Weak normalization")
    require(q == F(a, 3 * b) == F(1, 3) - F(4 * m, b), "Colour response")
    require(6 * q - 2 == F(-24 * m, b), "Complete vacancy residual")
    require(0 < 2 * q < 1 and 0 < 6 * q - 1 <= 1, "Signs")
    require((3 * q in (-1, 0, 1)) == (m == 0), "Rational fringe alternatives")
    moments(q)
    return q


def main():
    require(check(0, 0) == F(1, 3), "Specified response")
    require(check(0, 1) == F(37, 147), "First lift")
    require(check(0, 5) == F(181, 723), "Separate fifths")
    require(not pulse(1, 0, 12), "Changed twelfth-turn control")
    require(not pulse(12, 24, 5), "Changed fifth-turn control")
    tests = list(product((0, 1, 2, 11, 10**12), (1, 2, 5, 10, 17)))
    for n, m in tests:
        check(n, m)
    print(f"Specified response and {len(tests)} lifted responses passed.")
    print("q/e for (n,m) = (0,1), (0,5): 37/147, 181/723.")


if __name__ == "__main__":
    main()
