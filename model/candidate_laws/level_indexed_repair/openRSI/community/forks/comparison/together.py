"""Predict two-centre entropy from the exterior and test three omissions."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "dense.py"))
R = D["R"]
LOCAL = run_path(str(HERE / "local.py"))


def ways(bits):
    return (3 - sum(bits[:2])) * (3 - sum(bits[2:])) - 1


def marks(path):
    return tuple(path[i][i] for i in range(5))


def price(bits):
    n = sum(bits)
    b = int(sum(bits[:2]) == 2 or sum(bits[2:]) == 2)
    return (
        8
        * F(5, 8) ** n
        * F(24, 25) ** comb(n, 2)
        * F(125, 144) ** int(n == 3)
        * F(2, 3) ** b
    )


def counts():
    rows = Counter()
    for h, k in product(R["D"][33], R["D"][38]):
        for bits in product((0, 1), repeat=4):
            if (
                h == 38
                and k == 33
                or any(t and u in (h, k) for t, u in zip(bits, R["TIPS"], strict=True))
            ):
                continue
            rows[bits] += 1
            assert sum(marks(R["path"]((h, k, *bits)))) == 2 + sum(bits)
    assert sum(rows.values()) == 48 and len(rows) == 15
    for bits, m in rows.items():
        assert m == ways(bits) == price(bits)
    # The unique multiplicative expansion of Z(empty)/Z(Y).
    factors = {}
    for n in (1, 2, 3):
        for select in combinations(range(4), n):
            s = frozenset(select)
            z = ways([int(i in s) for i in range(4)])
            factors[s] = F(8, z) / prod(x for t, x in factors.items() if t < s)
            assert factors[s] > 1
    assert Counter(factors.values()) == {
        F(8, 5): 4,
        F(25, 24): 4,
        F(25, 16): 2,
        F(144, 125): 4,
    }


def log_bounds(x):
    # Only needed for the near-uniform conditional ratios at D2.
    if x < 1:
        lo, hi = log_bounds(1 / x)
        return -hi, -lo
    return R["C"]["A"]["WORK"]["log_bounds"](x)


def score(name, data):
    law, _, counted = data
    LOCAL["factor"](law)
    local = {m: p for m, p in counted.items() if not (m & 5 and m & 24)}
    assert local | LOCAL["join"](local) == counted
    freq = Counter()
    for row, p in law.items():
        freq[row[2:]] += p
    assert len(freq) == 15
    wrong = 0
    gap = [F(), F()]
    for row, p in law.items():
        y = row[2:]
        ratio = p * ways(y) / freq[y]
        if ratio != 1:
            wrong += 1
            for i, x in enumerate(log_bounds(ratio)):
                gap[i] += p * x
    if name == "D2":
        assert wrong == 31
        D["CAP"]["digit_check"]("D2 entropy gap", gap, 9034837449, 15)
    else:
        assert wrong == gap[0] == gap[1] == 0
    print(name, "nonuniform cells", wrong, "of 48")


def rectangle(shared):
    return {
        ((38, 35, 1, i, 0, j) if shared else (96, 35, 0, i, 0, j)): (-1) ** (i + j)
        for i, j in product(range(2), repeat=2)
    }


def control(law):
    flat = rectangle(False)
    linked = rectangle(True)
    joined = linked | {r: -v for r, v in flat.items()}
    directed = {(38, 35, 1, 1, 0, 0): 1, (96, 33, 0, 1, 1, 0): -1}
    paths = {r: R["path"](r) for r in law}
    signs = (flat, joined, directed)
    for w, target in zip(signs, (F(24, 25), F(125, 144), F(2, 3)), strict=True):
        assert sum(w.values()) == 0
        eps = min(law[r] for r in w) / 2
        assert all(law[r] > abs(eps * v) for r, v in w.items())
        ratio = prod(F(ways(r[2:])) ** v for r, v in w.items())
        assert ratio == target
        delta = {
            m: sum(
                v
                for r, v in w.items()
                if all(mark for j, mark in enumerate(marks(paths[r])) if m & (1 << j))
            )
            for m in range(1, 32)
        }
        if w is directed:
            assert not any(delta.values())
            continue
        mass, a, b = LOCAL["strata"](w)
        assert all(not any(t.values()) for t in (mass, a, b))
        assert all(
            sum(v * paths[r][i][j] for r, v in w.items()) == 0
            for i, j in product(range(5), repeat=2)
        )
        cross = sum(delta[(1 << i) | (1 << j)] for i, j in product((0, 2), (3, 4)))
        if w is flat:
            assert (cross, delta[31]) == (1, 0)
        else:
            assert (cross, delta[31]) == (0, 1)
            assert all(delta[m] == 0 for m in delta if m.bit_count() <= 2)


def check():
    counts()
    panels = R["check"]() + (D["check"](), D["check_a"]())
    for name, item in zip(("D1", "D2", "D47", "F", "A47"), panels, strict=True):
        score(name, item)
    control(panels[2][0])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
