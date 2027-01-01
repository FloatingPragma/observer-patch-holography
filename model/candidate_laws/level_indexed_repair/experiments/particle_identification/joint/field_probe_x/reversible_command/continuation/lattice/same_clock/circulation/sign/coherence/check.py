"""Test terminal interference for the two retained paths with square two."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from itertools import product
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

LOOPS = Path(__file__).resolve().parents[2]
CLOCK = LOOPS.parent
C = run_path(str(LOOPS / "check.py"))
P = run_path(str(CLOCK / "half_step/read.py"))
R = C["R"]
START = (1, 0)
PAIR = ((0, 1), (2, 1))


def count(mount, words, doors, trained, code):
    reports, _ = C["read_leaves"](
        tuple(bytes.fromhex(words[str(v)]) for v in C["LEAVES"]), doors, *trained
    )
    q = list(map(C["square"], reports))
    marked = [k for k in range(len(q) - 2) if q[k : k + 2] == [10, 2]]
    assert len(marked) == 384
    # N independently identifies both intermediate labels and all nine final reports.
    decoded = R["decode"](bytes.fromhex(words[str(R["N"])]), code)
    answers = [R["reading"](R["BEGIN"])] + [R["reading"](x) for x, _ in decoded]
    assert [C["square"](C["forecast"](x)) for x in answers] == q
    assert Counter(answers[k] for k in marked) == {START: 384}
    assert Counter(answers[k + 1] for k in marked) == {x: 192 for x in PAIR}
    P["score"](answers)
    arms = tuple(tuple(P["count"](x, z, False) for z in P["GRID"]) for x in PAIR)
    actual = Counter(answers[k + 2] for k in marked)
    products = []
    for z, a, b in zip(P["GRID"], *arms, strict=True):
        assert actual[z] == 4 * (a + b)
        products.append(a * b)
    assert sum(q[k + 2] == 10 for k in marked) == actual[START] == 32
    assert sum(answers[k + 2] == START for k in range(len(q) - 2) if q[k] == 10) == 420
    print(mount, "10,2 -> endpoints", tuple(actual[z] for z in P["GRID"]))
    assert sorted(products) == [1] + [16] * 4 + [28] * 4
    for signs in product((-1, 1), repeat=9):
        # Test |a+b sqrt(7)| >= 1 by squaring only nonnegative numbers.
        a = abs(
            sum(s * isqrt(p) for s, p in zip(signs, products, strict=True) if p != 28)
        )
        b = abs(2 * sum(s for s, p in zip(signs, products, strict=True) if p == 28))
        assert (a + 1) ** 2 <= 7 * b * b or (a - 1) ** 2 >= 7 * b * b and a >= 1


def inverse(matrix):
    rows = [row + [F(i == j) for j in range(3)] for i, row in enumerate(matrix)]
    for i in range(3):
        pivot = rows[i][i]
        rows[i] = [v / pivot for v in rows[i]]
        for j in range(3):
            if i != j:
                rows[j] = [
                    v - rows[j][i] * w for v, w in zip(rows[j], rows[i], strict=True)
                ]
    return [row[3:] for row in rows]


def certify(signs, centers, low):
    """Prove an exact root near the rational centre by a uniform contraction."""
    t = tuple(F(v, 10**12) for v in centers)
    a, b = zip(
        *(
            (s * (1 - x * x) / (1 + x * x), s * 2 * x / (1 + x * x))
            for s, x in zip(signs, t, strict=True)
        ),
        strict=True,
    )
    residual, jac = [], []
    for row, p in zip(((2, -1, -2), (-1, 2, -2), (-1, -1, 1)), (7, 1, 4), strict=True):
        re = 1 + sum(u * v for u, v in zip(row, a, strict=True))
        im = sum(u * v for u, v in zip(row, b, strict=True))
        residual.append(re**2 + im**2 - F(81 * p, 48))
        jac.append(
            [
                4 * d * (im * x - re * y) / (1 + u * u)
                for d, x, y, u in zip(row, a, b, t, strict=True)
            ]
        )
    norm = max(sum(map(abs, row)) for row in inverse(jac))
    radius = F(1, 10**8)
    assert norm * max(map(abs, residual)) < radius / 2
    assert norm * 9 * 128 * radius < F(1, 2)
    real = 1 + sum(d * (x * x - y * y) for x, y, d in zip(a, b, (2, 2, 4), strict=True))
    imag = sum(d * 2 * x * y for x, y, d in zip(a, b, (2, 2, 4), strict=True))
    prob = (real**2 + imag**2) / 81
    assert F(low, 10000) < prob - 8 * radius < prob + 8 * radius < F(low + 1, 10000)
    print("coherent two-step return between", low, "and", low + 1, "per 10000")


def main():
    certify((-1, -1, -1), (-392067693251, 3616768345, 503636202343), 915)
    certify((-1, 1, 1), (-122908468831, 626230789084, 177450094848), 3867)
    R["panel"]()
    training = json.loads(decompress((CLOCK / "records.json.gz").read_bytes()))
    paired, code = P["load"](), R["table"]()
    for mount, lab in R["LAB"]["read"]("books.json.gz").items():
        doors = tuple(lab["chart"][str(v)][0].index(R["N"]) for v in C["LEAVES"])
        trained = C["train"](training[mount]["tickets"], doors)
        count(mount, paired[mount]["words"], doors, trained, code)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
