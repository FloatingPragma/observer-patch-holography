"""Infer the two seed distributions and verify exact unitary clock examples."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "read.py"))
Z, L, M, R, N, D = 0, 1, 4, 2, 7, 3
CYCLE = (L, M, R, N)
HALF = F(1, 2)


def replay():
    """Verify the completed-source books, without calling the extra enrollment."""

    def load(name, digest):
        raw = decompress((HERE.parent / name).read_bytes())
        assert sha256(raw).hexdigest() == digest
        return json.loads(raw)

    labs = load("books.json.gz", LAB["DIGEST"])
    extra = load(
        "second.json.gz",
        "3323c93b9cdea39e1e571ad9153b10cbac5b6640951fcef4c09376a733126a3d",
    )
    assert [lab["mount"] for lab in labs] == [[4, 1], [5, 1], [6, -1]]
    for lab, later in zip(labs, extra, strict=True):
        assert len(lab["runs"]) == 48 and len(later) == 24
        lab["runs"].update(later)
        assert LAB["audit"](lab) == 744


def product_sign(seed, v, question, order=""):
    chosen = LAB["question"](question) & ~LAB["early_mask"](order)
    d = LAB["splits"](v, 0)
    return (-1) ** ((seed & v).bit_count() + (chosen & d).bit_count())


def solve():
    # The unknowns are all eight split weights for each of two sharp preparations.
    def row(seed, s=None, order=""):
        return [
            F(seed == i) * (1 if s is None else product_sign(i, v, s, order))
            for i in (Z, L)
            for v in range(8)
        ]

    def difference(a, b):
        return [x - y for x, y in zip(a, b, strict=True)]

    equations = []
    for seed in (Z, L):
        equations.append(row(seed) + [1])
        equations.append(row(seed, D) + [0])
        for pair in ((L, R), (M, N)):
            rows = [row(seed, s) for s in (Z, *pair, D)]
            equations.append([sum(column) for column in zip(*rows, strict=True)] + [0])
        # The (Z,L,R,D) sum is nonnegative on every ticket of either seed.
        # A zero mean therefore excludes both positive contributions.
        positive = equations[-2][:-1]
        assert min(positive) == 0
        for i, x in enumerate(positive):
            if x:
                equations.append([F(j == i) for j in range(16)] + [0])
    for s in range(8):
        equations.append(difference(row(Z, s), row(Z, s, "0")) + [0])
    for s, t in ((M, N), (5, 6)):
        equations.append(difference(row(L, s), row(L, t)) + [0])
    equations.append(difference(row(Z, L), row(L, Z)) + [0])

    for j in range(16):
        pivot = next(i for i in range(j, len(equations)) if equations[i][j])
        equations[j], equations[pivot] = equations[pivot], equations[j]
        equations[j] = [x / equations[j][j] for x in equations[j]]
        for i, a in enumerate(equations):
            if i != j:
                equations[i] = difference(a, [a[j] * x for x in equations[j]])
    assert not any(any(r) for r in equations[16:])
    answer = [r[-1] for r in equations[:16]]
    assert min(answer) >= 0
    return answer[:8], answer[8:]


def table():
    def means(seed, weights, order=""):
        return tuple(
            sum(p * product_sign(seed, v, s, order) for v, p in enumerate(weights))
            for s in range(8)
        )

    z, left = solve()
    assert [8 * p for p in z] == [0, 1, 1, 0, 0, 1, 1, 4]
    assert [8 * p for p in left] == [0, 2, 1, 0, 0, 2, 1, 2]
    rows = {Z: means(Z, z)}
    for k, i in enumerate(CYCLE):
        rows[i] = means(L, left, "0123"[:k])

    # Compare every subsequent reading with both enrolled signs, including
    # the three remaining sources, after solving from Z and L alone.
    for i in (Z, *CYCLE):
        for k in range(5):
            mask = LAB["early_mask"]("0123"[:k])
            target = Z if i == Z else CYCLE[(CYCLE.index(i) + k) % 4]
            for negative in (False, True):
                data = LAB["fractions"](i, 0, mask, negative)
                assert (
                    tuple((-1) ** negative * (2 * p - 1) for p in data[:8])
                    == rows[target]
                )

    biased = [F(x, 8) for x in (0, 1, 2, 0, 0, 3, 0, 2)]
    other = means(L, biased)
    assert {i for i in range(8) if rows[L][i] != other[i]} == {M, N}
    assert (other[M], other[N]) == (F(3, 4), -F(1, 4))

    # A further exterior question remembers how the same table was prepared.
    def after(i, order):
        return LAB["fractions"](i, 0, LAB["early_mask"](order))

    turned, fresh = after(L, "0"), after(M, "")
    assert turned[:8] == fresh[:8] and (turned[8], fresh[8]) == (F(5, 8), 1)
    assert after(M, "1")[L] == 1 and after(L, "01")[L] == F(1, 4)
    return rows


# Signed permutation matrices with entries i^k. Each column records its
# output basis index and phase exponent. Negative energy phase convention.
def compose(a, b):
    return tuple((a[j][0], (k + a[j][1]) % 4) for j, k in b)


def minus(a):
    return tuple((j, (k + 2) % 4) for j, k in a)


def trace(a):
    n = len(a)
    t = [sum(j == i and k == phase for i, (j, k) in enumerate(a)) for phase in range(4)]
    return F(t[0] - t[2], n), F(t[1] - t[3], n)


def example(rows, commute):
    if commute:
        # With D=diag(1,-1), J a swap, U=diag(J,DJ).
        z = ((0, 0), (1, 0), (2, 2), (3, 2))
        x = ((2, 0), (3, 0), (0, 0), (1, 0))
        y = ((2, 0), (3, 2), (0, 0), (1, 2))
        u = ((1, 0), (0, 0), (3, 2), (2, 0))
    else:
        z = ((0, 0), (1, 2))
        x = ((1, 0), (0, 0))
        y = ((1, 3), (0, 1))
        u = ((0, 0), (1, 3))

    identity = tuple((j, 0) for j in range(len(z)))
    for a, b in ((z, z), (x, y), (y, minus(x))):
        assert compose(a, a) == identity and trace(a) == (0, 0)
        assert compose(u, a) == compose(b, u)
    for a, b in ((z, x), (z, y), (x, y)):
        assert trace(compose(a, b)) == (0, 0)
        ab, ba = compose(a, b), compose(b, a)
        assert ab == (ba if commute and a == x else minus(ba))

    # In coordinates (Z, sqrt(3) X, sqrt(3) Y), Ω=I/n.
    columns = (
        (1, 0, 0),
        (-HALF, HALF, 0),
        (-HALF, -HALF, 0),
        (0, 0, 0),
        (-HALF, 0, HALF),
        (HALF, 0, 0),
        (HALF, 0, 0),
        (-HALF, 0, -HALF),
    )
    for s, answer in rows.items():
        a, b, c = columns[s]
        for k in range(4):
            target = Z if s == Z else CYCLE[(CYCLE.index(s) + k) % 4]
            assert (
                tuple(a * p + 3 * (b * q + c * r) for p, q, r in columns)
                == rows[target]
            )
            a, b, c = a, -c, b

    # Verify all four spectral moments, which determine the phase weights
    # since U^4 = I. Indices label energies k/4 in units h/tau.
    levels = range(4) if commute else (0, 1)
    power = identity
    for j in range(4):
        diagonal = tuple((i, (-j * k) % 4) for i, k in enumerate(levels))
        assert trace(power) == trace(diagonal)
        power = compose(power, u)
    assert power == identity
    return F(sum(levels), 4 * len(levels))


def check():
    replay()
    rows = table()
    prices = tuple(example(rows, k) for k in (False, True))
    assert prices == (F(1, 8), F(3, 8))
    return prices


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
