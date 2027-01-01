"""Buyer counts, exact grant relations and tree probabilities on the complete sphere."""

from itertools import product
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
REG = run_path(str(HERE / "registers.py"))
BASIS = [
    "01000111111110000010000101110110100010",
    "01010001111110001010000010110100011011",
    "10001111101001111100010101000001001010",
    "10110001111000110100100010100111001010",
]


def signed(near, q, worker, door, modulus=2):
    """Weighted tree count modulo 6481, requiring one last report."""
    m = 6481
    w = pow(7, (m - 1) // modulus, m)
    assert (m - 1) % modulus == 0 and pow(w, modulus, m) == 1
    weights = REG["local"](near, q, modulus)
    matrix = []
    for k, neighbours in enumerate(near):
        row = [0] * 38
        for d, v in enumerate(neighbours):
            if k == worker and d != door:
                continue
            sign = pow(w, weights[k][d], m)
            row[k] += sign
            if v != 40:
                row[v] -= sign
        matrix.append(row)
    det = 1
    for k in range(38):
        pivot = next((j for j in range(k, 38) if matrix[j][k] % m), None)
        if pivot is None:
            return 0
        if pivot != k:
            matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
            det = -det
        det = det * matrix[k][k] % m
        inv = pow(matrix[k][k], -1, m)
        for j in range(k + 1, 38):
            f = matrix[j][k] * inv % m
            if f:
                matrix[j][k:] = [
                    (x - f * y) % m
                    for x, y in zip(matrix[j][k:], matrix[k][k:], strict=True)
                ]
    return det


def probabilities(near, g):
    def row(u, d):
        v = near[u][d]
        return [g[u][i] - (0 if v == 40 else g[v][i]) for i in (32, 33)]

    joint = []
    for d, e in product(range(3), repeat=2):
        a, b = row(32, d)
        c, f = row(33, e)
        joint.append(a * f - b * c)
    assert joint == [
        F(v, 9720) for v in (473, 1235, 473, 1235, 2888, 1235, 473, 1235, 473)
    ]
    assert sum(joint) == 1
    print("Uniform nine cells", joint)


def relations(g):
    sites = (32, 33, 21, 20)
    for row in g:
        assert all((x * 6480).denominator == 1 for x in row)
        for amounts in [
            (6480, 0, 0, 0),
            (1308, 12, 0, 0),
            (2880, 0, 240, 0),
            (5040, 0, 108, 12),
            (0, 6480, 0, 0),
            (12, 1308, 0, 0),
        ]:
            assert (
                sum(row[i] * c for i, c in zip(sites, amounts, strict=True)).denominator
                == 1
            )


def main():
    near, _ = REG["R"]["load"]()
    g = REG["R"]["inverse"](near)
    probabilities(near, g)
    relations(g)
    assert pow(7, 3240, 6481) == 6480
    for mask in product((0, 1), repeat=4):
        if not any(mask):
            continue
        q = [
            sum(b * int(row[i]) for b, row in zip(mask, BASIS, strict=True)) % 2
            for i in range(38)
        ]
        REG["check"](near, q, 2)
        assert tuple(q[j] for j in (32, 33, 21, 20)) == mask
        # Choose the first marked door across which the bit changes.
        u, d = next(
            (u, d)
            for u in (32, 33)
            for d, v in enumerate(near[u])
            if q[u] != (0 if v == 40 else q[v])
        )
        if mask[2:] == (0, 0):
            assert d == 1
        det = signed(near, q, u, d)
        assert det
        print("".join(map(str, mask)), u, d, det)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
