"""Exact-grid dual certificates for arbitrary sharp closed predictors. See UNRESTRICTED.md."""

from runpy import run_path
from pathlib import Path
import json
import numpy as np

N, M, T = 64, 64, 20
DEN = N * 12
GRID = DEN * M
S, TAU = 50_000_000, 314_159_265
C = 1_000_000
K = np.arange(M * T + 1, dtype=np.int64)


def cosine():
    """Taylor through order 20 in the first quadrant. Units 1/S."""
    n = np.arange(GRID, dtype=np.int64)
    n = np.minimum(n, GRID - n)
    flip = n > GRID // 4
    angle = np.minimum(n, GRID // 2 - n) * TAU // GRID
    term = np.full_like(angle, S)
    total = term.copy()
    for i in range(1, 11):
        term = (term * angle // S) * angle // (S * 2 * i * (2 * i - 1))
        total = total + (-1) ** i * term
    return np.where(flip, -total, total)


COS = cosine()


def values(i, j):
    x = 2 * (N + i)
    y = 2 * N + 2 * i + 3 * j
    z = DEN - x - y
    assert DEN // 6 <= x <= y <= z
    steps = np.array(
        [DEN, 2 * DEN] + [g + k * DEN for g in (x, y, z) for k in (-2, -1, 0, 1)]
    )
    index = K[:, None] * steps
    real = COS[index % GRID]
    imag = COS[(index - GRID // 4) % GRID]
    if x == z:
        a, b = real[:, 2:6] * K[:, None] // M, imag[:, 2:6] * K[:, None] // M
    else:

        def dd(v):
            return (v[:, 10:14] - v[:, 2:6]) * DEN * S // (TAU * (z - x))

        a = dd(imag)
        b = -dd(real)
    return np.column_stack((real, imag, a, b))


def ceiling(x, y):
    return (x + y - 1) // y


def verify():
    # Check the 57 formal lag comparisons on the original and held records.
    extra = run_path(str(Path(__file__).with_name("extra_memory.py")))
    assert extra["local"]() == 24
    classes, coeff = json.loads(
        Path(__file__).with_name("energy_dual.json").read_text()
    )
    assert len(classes) == N * N
    todo = {}
    for table in coeff:
        assert len(table) == 36 and all(type(q) is int for q in table)
        a, b = sum(map(abs, table[:28])), sum(map(abs, table[28:]))
        assert 2 * (a + T * b) <= C * (2 * T - 3)
    cell = iter(classes)
    for i in range(N):
        for j in range(N - i):
            for v in ((i, j), (i + 1, j + 1)):
                if sum(v) > N:
                    continue
                label = next(cell)
                assert type(label) is int and 0 <= label < len(coeff)
                for p in (v, (i + 1, j), (i, j + 1)):
                    todo.setdefault(p, set()).add(label)
    assert len(todo) == 2145 and next(cell, None) is None
    score = 10**9
    for p, labels in sorted(todo.items()):
        mat = values(*p)
        for h in labels:
            u = coeff[h]
            a, b = sum(map(abs, u[:28])), sum(map(abs, u[28:]))
            # Units 1/C. Each upper error is rounded upwards independently.
            shape = ceiling(
                39479 * K * K * ceiling(a * M + K * b, M), 8000 * M**2 * (3 * N) ** 2
            )
            time = ceiling(157914 * (a * M + (K + 1) * b) + 25133 * b * M, 8000 * M**3)
            rounding = ceiling(a + 300 * b, C)
            error = shape + time + rounding
            observed = ceiling(mat @ u, S)
            slack = K * C // M - 3 * C // 2 - observed - error
            score = min(score, int(slack.min()))
            assert score >= 0, (p, h, score)
    print(
        "Witnesses, shape vertices, minimum slack in millionths",
        len(coeff),
        len(todo),
        score,
    )
    return score


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert verify() >= 0
