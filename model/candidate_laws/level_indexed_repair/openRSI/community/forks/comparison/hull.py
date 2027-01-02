"""Two geometric completions of the same four ADVANCE surveys at 33."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "advance.py"))


def read():
    data = decompress((A["HERE"] / "advance.gz").read_bytes())
    assert sha256(data).hexdigest() == A["DIGEST"]
    assert A["BUYERS"][:4] == (33, 96, 38, 0)
    near = A["SRC"]["D"]
    sink = A["SRC"]["X"]
    assert sink == 136 and near[33] == (96, 38, 0)
    seen = {33}
    for root in near[33]:
        stack = [(root, 33)]
        while stack:
            u, parent = stack.pop()
            assert u not in seen and near[u].count(parent) == 1
            seen.add(u)
            stack.extend((v, u) for v in near[u] if v not in (parent, sink))
    assert len(seen) == 17 and seen == near.keys()
    runs = []
    for (w, p, f, _), entries in zip(
        A["SRC"]["captures"](), json.loads(data), strict=True
    ):
        cases = A["M"]["trials"](w, p, f, entries, A["BUYERS"], A["orders"])
        panels = []
        for k in range(4):
            rows = []
            for grant, _, turns in cases[4 * k : 4 * k + 4]:
                assert tuple(map(F, grant[4:], turns[4:])) == A["RATES"][k]
                rows.append(list(grant[:4]) + turns[:4])
            W = A["WORK"]["solve"](rows, 4)
            assert W == list(map(list, zip(*W, strict=True)))
            panels.append(
                [
                    [W[0][0] + W[i][j] - W[0][i] - W[0][j] for j in (1, 2, 3)]
                    for i in (1, 2, 3)
                ]
            )
        runs.append(panels)
    assert len(runs) == 2 and runs[0] == runs[1]
    return runs[0]


def compare(k, G):
    (b, x, z), (_, a, y), (_, _, c) = G
    assert all(sum(line) == 1 for line in G)
    assert b > 0 and b * a > x * x
    T = a + b + c
    assert F(5, 3) < T < 2
    result = []
    for i, t in enumerate((z, 2 * x * y / a - z)):
        V = a * b * c - a * t**2 - b * y**2 - c * x**2 + 2 * x * y * t
        Q = a * b + b * c + a * c - t**2 - x**2 - y**2
        assert V == A["V"][k] == F(1, 5)
        assert 1 < Q < F(6, 5)
        assert 5 * x * x < a * b and 5 * y * y < a * c and 5 * t * t < b * c
        L = b + c - 2 * t
        R = 2 * a / L
        if i == 0:
            assert Q == A["Q"][k] and t > F(4, 25)
            assert L < F(92, 100) and R > F(11, 8)
        else:
            assert t < -F(1, 20)
            assert L > F(117, 100) and R < F(19, 20)
        result.append(Q)
        print(
            "ABCD"[k],
            ("work", "other")[i],
            "Q,L,R",
            *(int(v * 10**10) for v in (Q, L, R)),
        )
    return (T, *result)


def margins():
    # Bounds valid over the full leaf box, including off the four surveys.
    p, q, r = F(3, 8), F(4, 9), F(1, 2)
    assert p < F(55, 141) < F(13, 33) < F(2, 5)
    assert q < F(987, 2200) < F(329, 514) < F(2, 3)
    lo, hi = F(43, 30), F(15, 8)
    assert lo == 3 - F(2, 5) - F(2, 3) - r
    assert hi == 3 - 3 * p
    assert (1 - p) ** 2 / ((1 - p) ** 2 + p * lo) == F(125, 297)
    assert 5 * 125**2 < 297**2
    z = F(3, 5) * F(1, 2) / hi
    assert z == F(4, 25)
    assert z * (q * lo - (1 - q) ** 2) / (q * lo + (1 - q) ** 2) > F(1, 20)
    assert F(9, 10) + F(1, 64) / lo < F(92, 100)
    assert F(3, 4) + (F(9, 25) + F(1, 4)) / hi + F(1, 10) > F(117, 100)
    assert 2 * F(47, 45) / ((F(5, 9) + F(11, 10)) * F(9, 10) + F(1, 64)) > F(11, 8)
    assert 1 / (1 + F(11, 30) * F(5, 12) / (2 * F(7, 6) ** 2)) < F(19, 20)


def check():
    margins()
    panels = [compare(k, G) for k, G in enumerate(read())]
    T, Q, U = zip(*panels, strict=True)
    assert T[3] < T[0] < T[1] < T[2]
    assert Q[3] < Q[0] < Q[1] < Q[2]
    assert U[0] < U[3] < U[1] < U[2]
    assert F(6, 5) / 100 < F(11, 100) ** 2
    assert F(314, 200) * F(158, 100) * F(32, 35) > F(9, 4)
    assert F(9, 4) * (U[3] - U[0] - F(11, 100) * (T[0] - T[3])) > F(18, 100000)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions")
    check()
