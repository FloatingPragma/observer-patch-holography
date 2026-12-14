"""Certify stationary five-to-three branch probabilities on ten binary words."""

from fractions import Fraction as F
from itertools import combinations
import json
from math import isqrt
from pathlib import Path

import numpy as np

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**9
UNIT = 10**12
RESIDUAL = F(1, 10**11)


def operators():
    words = [w for w in range(32) if w.bit_count() == 2]
    eye = np.eye(10)

    def swap(i, j):
        ids = np.arange(32).reshape((2,) * 5).swapaxes(i, j).ravel()
        return eye[[words.index(ids[w]) for w in words]]

    edges = [swap(i, i + 1) for i in range(4)]
    visits = [(1 - 1j) * eye + (1 + 1j) * u for u in edges]
    f = visits[1] @ visits[3] @ visits[0] @ visits[2]
    t = visits[1] @ visits[2]
    j = sum(swap(a, b) for a, b in combinations(range(5), 2))
    assert np.array_equal(f.conj().T @ f, 256 * eye)
    assert np.array_equal(t.conj().T @ t, 16 * eye)
    assert not ((t - 4 * eye) @ (t @ t + 6j * t - 16 * eye)).any()
    assert not (j @ f - f @ j).any()
    assert not ((j - 2 * eye) @ (j - 5 * eye) @ (j - 10 * eye)).any()
    return f, t, j, eye - edges[0], eye - edges[2]


def generate():
    """Numerical candidates only. The proof checks the stored integers."""
    eig, vec = np.linalg.eig(operators()[0] / 16)
    result = []
    for k in np.argsort(eig.real):
        v = vec[:, k]
        pivot = next(u for u in v if abs(u) > 0.01)
        v = v * pivot.conj() / abs(pivot)

        def pack(z):
            return [round(float(z.real) * UNIT), round(float(z.imag) * UNIT)]

        result.append(dict(z=pack(eig[k]), v=[pack(z) for z in v]))
    return result


def check(witness):
    f, t, j, x, y = operators()
    assert len(witness) == 10
    r = isqrt(7 * UNIT**2)
    b, xy, ranks = [], [], []
    for i, row in enumerate(witness):
        a, c = row["z"]
        vec = np.array(row["v"], dtype=object)
        assert vec.shape == (10, 2) and all(type(u) is int for u in vec.flat)
        assert type(a) is int and type(c) is int
        for prev in witness[:i]:
            e, g = prev["z"]
            assert a - e > UNIT // 100
            assert (a - e) ** 2 + (c - g) ** 2 > (UNIT // 5) ** 2
        u, v = vec.T
        norm = u @ u + v @ v
        assert norm > 0

        def act(op):
            # Python integers including all products with the long columns.
            re = op.real.astype(int).astype(object)
            im = op.imag.astype(int).astype(object)
            return re @ u - im @ v, im @ u + re @ v

        def moment(op, den):
            p, q = act(op)
            return F(u @ p + v @ q, norm * den), F(u @ q - v @ p, norm * den)

        p, q = act(f)
        dx = UNIT * p - 16 * (a * u - c * v)
        dy = UNIT * q - 16 * (a * v + c * u)
        assert dx @ dx + dy @ dy < RESIDUAL**2 * norm * (16 * UNIT) ** 2

        # Exact expectations for the normalized trial column.
        re, im = moment(t, 4)
        sym = 1 + 4 * im / 3
        total = 1 - sym
        diff = [4 * (re - sym) * UNIT / z for z in (r, r + 1)]

        def centre(pair):
            k = round(SCALE * pair[0])
            assert all(abs(w - F(k, SCALE)) + F(1, 10**10) < F(1, SCALE) for w in pair)
            return k

        b.append(
            [centre([sym])]
            + [centre([(total + sign * d) / 2 for d in diff]) for sign in (1, -1)]
        )
        xy.append([centre([moment(op, 2)[0]]) for op in (x, y)])
        central_mean = moment(j, 1)[0]
        value = round(central_mean)
        assert abs(value - central_mean) < F(1, 100)
        ranks.append({2: 15, 5: 24, 10: 21}[value])
    return dict(
        scale=SCALE,
        error_units=1,
        B=b,
        xy=xy,
        ranks=ranks,
        witness_unit=UNIT,
        witness=witness,
    )


def read():
    data = json.loads(OUT.read_bytes())
    assert data == check(data["witness"])
    return data


if __name__ == "__main__":
    print(json.dumps(check(generate()), indent=2))
