"""Interval certificate from two-amplitude rotations, independent of Sector."""

from itertools import combinations
import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext

from model.candidate_laws.reciprocal_seam_v4.openwave.transfer import price
from model.candidate_laws.reciprocal_seam_v4.runner import check


iv = MPIntervalContext()
iv.dps = 40


def product(a, b):
    columns = list(zip(*b, strict=True))
    return [
        [sum(x * y for x, y in zip(row, col, strict=True)) for col in columns]
        for row in a
    ]


def phase(t):
    return iv.mpc(iv.cos(t), -iv.sin(t))


def rotations(n, shift):
    pairs = list(combinations(range(n), 2))
    unit = [[iv.mpc(int(a == b)) for a in pairs] for b in pairs]
    g = iv.pi / 4

    # The lower changes +1 to -3. Sum the outward differences from the left.
    def energy(p, j):
        cuts = [1, 2, 3, 5] if n == 5 else [2, 3, 5]
        f = cuts[j] + shift * (j == n - 2) - 4 * sum(r <= j for r in p)
        return iv.mpf(f * f) / 108

    def visit(op, j, active):
        rows = []
        for i, p in enumerate(pairs):
            f = energy(p, j)
            if not active or ((j in p) == (j + 1 in p)):
                rows.append([phase(f) * x for x in op[i]])
                continue
            other = tuple(sorted(set(p) ^ {j, j + 1}))
            d = (energy(other, j) - f) / 2
            w = iv.sqrt(g * g + d * d)
            s = iv.sin(w) / w
            a = phase(g + f + d)
            stay = a * iv.mpc(iv.cos(w), d * s)
            cross = a * iv.mpc(0, g * s)
            rows.append(
                [
                    stay * x + cross * y
                    for x, y in zip(op[i], op[pairs.index(other)], strict=True)
                ]
            )
        return rows

    u = unit
    for parity in (1, 0) if n == 4 else (0, 1):
        for j in range(n - 1):
            u = visit(u, j, j % 2 == parity)
    expected = price.build(n, shift)[2]
    assert all(
        abs(u[i][j] - complex(expected[i, j])) < 1e-13
        for i in range(len(pairs))
        for j in range(len(pairs))
    )
    powers = [u]
    for _ in range(len(unit) - 2):
        powers.append(product(u, powers[-1]))
    return {
        (i, j): [w[i][j] for w in powers]
        for i, p in enumerate(pairs)
        for j, q in enumerate(pairs)
        if {0, n - 1} <= set(p) ^ set(q)
        or (n == 4 and (i, j) in [(0, 3), (3, 0)])
        or (n == 5 and i == j and i in (4, 6))
    }


def eliminate(matrix, rhs=None):
    """Outward-rounded elimination. A point estimate selects pivots only."""
    m = [list(row) for row in matrix]
    if rhs is not None:
        for row, value in zip(m, rhs, strict=True):
            row.append(value)
    answer = iv.mpc(1)
    for i in range(len(m)):
        pivot = max(range(i, len(m)), key=lambda k: float(abs(m[k][i]).mid))
        if pivot != i:
            m[i], m[pivot] = m[pivot], m[i]
            answer = -answer
        assert abs(m[i][i]) > 0
        answer *= m[i][i]
        for j in range(i + 1, len(m)):
            ratio = m[j][i] / m[i][i]
            for k in range(i + 1, len(m[i])):
                m[j][k] -= ratio * m[i][k]
    if rhs is None:
        return answer
    solution = [iv.mpc(0)] * len(m)
    for i in reversed(range(len(m))):
        solution[i] = (
            m[i][-1] - sum(m[i][j] * solution[j] for j in range(i + 1, len(m)))
        ) / m[i][i]
    return answer, sum(abs(z) for z in solution)


def test_five():
    for shift in (0, 1):
        rows = rotations(5, shift)
        matrix = [rows[p] for p in price.FIVE]
        gap = [a - b for a, b in zip(rows[4, 4], rows[6, 6], strict=True)]
        det, norm = eliminate(zip(*matrix, strict=True), gap)
        if shift:
            assert 2.26836e-6 < det.real < 2.26837e-6
            assert -3.71289e-6 < det.imag < -3.71288e-6
            assert 7.46298 < norm < 7.46299
        else:
            assert -3.20871e-6 < det.real < -3.20870e-6
            assert -2.90309e-6 < det.imag < -2.90308e-6
            assert 5.94566 < norm < 5.94567


def test_four():
    zero = [iv.mpc(0)] * 5
    a, b = [rotations(4, s) for s in (0, 1)]
    m = [a[p] + zero for p in price.FOUR] + [zero + b[p] for p in price.FOUR]
    # Position 01 ↔ 12 changes only the first and third sites.
    # One shared complex quadrature coefficient supplies both entries.
    for p in [(0, 3), (3, 0)]:
        m.append(a[p] + [-x for x in b[p]])
    det = eliminate(m)
    assert -5.15599e-6 < det.real < -5.15598e-6
    assert 4.37186e-6 < det.imag < 4.37187e-6


def test_readings():
    result = price.read()
    check(result, json.loads(Path(price.__file__).with_suffix(".json").read_bytes()))
    for key in ("original", "neutral", "neutral_loop"):
        assert result[key]["drift_norm"] < 1e-12
    for key in ("changed", "extended"):
        before, after, _ = result[key]["series"]
        assert (
            abs(after["value"] - before["value"]) > 2e-4 * result[key]["error_factor"]
        )
