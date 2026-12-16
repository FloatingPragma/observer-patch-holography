"""Exact Heisenberg test for hiding the lower signal from joint active signs."""

from collections import defaultdict
from functools import cache
from itertools import product
import json

from sympy import I, Matrix, diag, eye

ID = (0, 1, 2, 3)
CYCLES = ("1032", "2301", "3210", "1230", "1302", "2310")
ANTI = Matrix([[1, 1, 1, -2, -2, -2, 0, 0, 0]])
# Strings act on positive ranks only. U=Y23, V=Y13, X=X13.
WITNESSES = {
    4: {"UUVV": 4, "UUVX": -1, "DZDZ": -8},
    5: {"DDZZ": 24, "DZDZ": -92, "DZZD": 68, "UUVX": -21, "UVUX": -48, "VUXU": -48},
    6: {
        "DDZZ": 636,
        "DZDZ": -3626,
        "DZZD": 2990,
        "UUVX": -804,
        "UVUX": -1767,
        "VUXU": -1107,
    },
}


def switch(w, i):
    return w[:i] + (w[i + 1], w[i]) + w[i + 2 :]


def multiply(key, k, left):
    """Multiply |j><b| times a colour permutation by the physical swap."""
    j, b, w = key
    q = j if left else b
    if q in (k, k + 1):
        moved = 2 * k + 1 - q
        return (moved, b, w) if left else (j, moved, w)
    i = k - int(q < k)
    if left:
        return j, b, switch(w, i)
    trans = switch(ID, i)
    return j, b, tuple(trans[r] for r in w)


@cache
def pull(t, effect):
    """Row before division by 4^t. Each coefficient is a Gaussian integer."""
    terms = {}
    for j in range(5):
        key = (j, j, ID)
        if isinstance(effect, int):
            if j != effect:
                continue
        else:
            for k in effect:
                key = multiply(key, k, True)
        terms[key] = (1, 0)
    for i in reversed(range(t)):
        for k in (i % 2, i % 2 + 2):
            after = defaultdict(lambda: [0, 0])
            for key, (x, y) in terms.items():
                if not (x or y):
                    continue
                a, b = multiply(key, k, True), multiply(key, k, False)
                for z, r, h in (
                    (key, x, y),
                    (multiply(a, k, False), x, y),
                    (a, y, -x),
                    (b, -y, x),
                ):
                    after[z][0] += r
                    after[z][1] += h
            terms = after
    v = [terms.get((2, 2, tuple(map(int, w))), (0, 0)) for w in CYCLES]
    return Matrix(
        [
            [x if i < 3 else 2 * x for i, (x, _) in enumerate(v)]
            + [2 * y for _, y in v[3:]]
        ]
    )


def price(t):
    """Rows for both signs and their product at the t-th contact."""
    k = (t - 1) % 2
    return Matrix.vstack(*(pull(t - 1, e) for e in ((k,), (k + 2,), (k, k + 2))))


def moments(axes):
    """Three double swaps, then Re and minus Im of three oriented cycles."""
    values = []
    for word in CYCLES:
        seen = set()
        tr = 1
        for i in ID:
            if i in seen:
                continue
            a = eye(axes[0].rows)
            while i not in seen:
                seen.add(i)
                a = a * axes[i]
                i = int(word[i])
            tr *= a.trace()
        values.append(tr.as_real_imag())
    return Matrix([x for x, _ in values] + [-y for _, y in values[3:]])


def witness(terms):
    matrices = {
        "D": diag(0, 1, -1),
        "Z": diag(1, -1, 0),
        "U": Matrix([[0, 0, 0], [0, 0, I], [0, -I, 0]]),
        "V": Matrix([[0, 0, I], [0, 0, 0], [-I, 0, 0]]),
        "X": Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]),
    }
    x = sum(
        (n * moments([matrices[k] for k in key]) for key, n in terms.items()),
        Matrix.zeros(9, 1),
    )
    assert ANTI * x == Matrix.zeros(1, 1)
    return x / (16 * sum(map(abs, terms.values())))


def certificate():
    signs = {t: price(t) for t in range(1, 8)}
    lowers = {
        t: Matrix.vstack(*(pull(t, j) for j in range(5))) / 4**t for t in range(1, 5)
    }
    sums = {t: (a[0, :] + a[1, :]) for t, a in signs.items()}
    products = {t: a[2, :] for t, a in signs.items()}
    p = {t: x / 4 ** (t - 1) for t, x in products.items()}
    total = {t: x / 4 ** (t - 1) for t, x in sums.items()}
    early, late = (lowers[t][2, :] for t in (3, 4))
    zero = Matrix.zeros(1, 9)
    assert lowers[1] == lowers[2] == Matrix.zeros(5, 9)
    assert 16 * early == Matrix([[0] * 6 + [-1, -1, 0]])
    assert lowers[3] == Matrix.vstack(zero, zero, early, -early, zero)
    assert lowers[4] == Matrix.vstack(zero, early - late, late, -early / 2, -early / 2)
    assert 256 * (late - p[3] / 4 + p[4] / 2) == Matrix([[0] * 6 + [-48, 0, 8]])
    assert (
        88 * late
        - 130 * early
        - 11 * p[3]
        + 22 * p[4]
        - 32 * p[6]
        - 70 * total[3]
        - 160 * total[4]
        - 160 * total[5]
    ) == 5 * ANTI / 4
    rows = Matrix.vstack(
        ANTI, *[sums[t] for t in range(3, 6)], *[products[t] for t in range(3, 8)]
    )
    assert rows.det() == -17021009920
    paulis = (diag(1, -1), Matrix([[0, 1], [1, 0]]), Matrix([[0, I], [-I, 0]]))
    for choice in product(paulis, repeat=4):
        y = moments(choice)
        assert y[6:, 0] == Matrix.zeros(3, 1)
        d = ((p[3] / 4 - p[4] / 2) * y)[0]
        assert lowers[4] * y == Matrix([0, -d, d, 0, 0])
        assert all(lowers[t] * y == Matrix.zeros(5, 1) for t in (1, 2, 3))
    examples = {}
    wrong_phase = witness(WITNESSES[4] | {"UUVX": 1})
    assert 208 * (p[3] * wrong_phase)[0] == 1
    for last, terms in WITNESSES.items():
        y = witness(terms)
        if last >= 5:
            assert y[3:6, 0] == Matrix.zeros(3, 1)
        assert all(signs[t] * y == Matrix.zeros(3, 1) for t in range(1, last + 1))
        assert signs[last + 1] * y != Matrix.zeros(3, 1)
        assert (late * y)[0] > 0
        assert all(
            lowers[t] * y == Matrix.zeros(5, 1) for t in range(1, 3 if last == 6 else 4)
        )
        examples[str(last)] = dict(
            terms=terms,
            lower3=[str(a) for a in lowers[3] * y],
            lower4=[str(a) for a in lowers[4] * y],
            next_signs=[str(a) for a in signs[last + 1] * y / 4**last],
        )
    return dict(
        cycles=CYCLES,
        integer_rows=rows.tolist(),
        determinant=rows.det(),
        examples=examples,
    )


if __name__ == "__main__":
    print(json.dumps(certificate(), default=int, indent=2))
