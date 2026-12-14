"""Exact residual check for the five-holder comparison with all colours."""

from fractions import Fraction as F
from itertools import combinations, permutations
import json
from math import isqrt
from pathlib import Path

import numpy as np

from . import branch_bounds as base

OUT = Path(__file__).with_suffix(".json")
UNIT, SCALE = base.UNIT, base.SCALE
DEN = 120 * 16 * 1400


def operators():
    words = sorted(set(permutations((0, 0, 1, 1, 2))))
    eye = np.eye(30)

    def swap(i, j):
        ids = np.arange(5)
        ids[i], ids[j] = j, i
        return eye[[words.index(tuple(np.array(w)[ids])) for w in words]]

    u, v, w, x = [swap(i, i + 1) for i in range(4)]
    gate = [(1 - 1j) * eye + (1 + 1j) * op for op in (u, v, w, x)]
    f = gate[1] @ gate[3] @ gate[0] @ gate[2]
    t = gate[1] @ gate[2]
    j = sum(swap(a, b) for a, b in combinations(range(5), 2))
    central = v + w + swap(1, 3)
    sym = eye + central + v @ w + w @ v
    anti = eye - central + v @ w + w @ v
    q = 7 * eye - central - (t + t.conj().T) / 2
    assert np.array_equal(f.conj().T @ f, 256 * eye)
    assert np.array_equal(t.conj().T @ t, 16 * eye)
    assert not ((t - 4 * eye) @ sym).any() and not ((t + 4 * eye) @ anti).any()
    assert not ((6 * eye - sym - anti) @ (t @ t + 6j * t - 16 * eye)).any()
    assert np.array_equal(q, q.round())

    # Integer projectors on transposition-sum sectors and the double line.
    def verify(p, k, n):
        assert np.array_equal(p, p.conj().T) and np.array_equal(p, p.round())
        assert np.trace(p) == n * k and not (p @ p - k * p).any()
        assert not (p @ f - f @ p).any()

    s = (j - 2 * eye) @ (j - 5 * eye) @ (j - 10 * eye)
    a = -((j + 2 * eye) @ s) / 10
    b = (j @ s) / 28
    verify(a, 20, 6)
    verify(b, 24, 5)
    assert not (b @ sym).any()
    assert not (a @ j).any() and not (b @ (j + 2 * eye)).any()
    vectors = np.linalg.svd(f + 16 * eye)[2].conj().T[:, -2:]
    p = (10 * vectors @ vectors.conj().T).round()
    verify(p, 10, 2)
    assert not (p @ (f + 16 * eye)).any() and not (p @ a - 20 * p).any()
    pq = p @ q @ p

    def comm(m):
        z = p @ m @ p
        return pq @ z - z @ pq

    assert all(not comm(m).any() for m in [u, v, w, x])
    assert comm(sym).any() and comm(anti).any()
    for op in (u - x, v - w, q - 7 * eye + u + 6 * w):
        assert not (p @ op @ p).any()
        for proj, n in [(a, 5), (b, 5)]:
            power = proj
            for _ in range(n):
                assert np.trace(power @ op) == 0
                power = power @ (f / 4)
    aux = (6 * a + 5 * b) @ (1400 * f + 16 * pq)
    assert np.array_equal(aux, aux.round())
    return aux, t, a, p, sym, anti, q, eye - u, eye - w


def generate():
    aux, _, a, *_ = operators()
    z, U = np.linalg.eig(aux / DEN)
    entries = []
    for i in range(30):
        if abs(z[i]) < 0.1:
            continue
        v = U[:, i]
        ref = next(x for x in v if abs(x) > 0.01)
        v = v * ref.conj() / abs(ref)

        def pair(x):
            return [round(float(a) * UNIT) for a in [x.real, x.imag]]

        entries.append(
            dict(
                z=pair(z[i]),
                v=[pair(x) for x in v],
                sector=311 if np.vdot(v, a @ v).real > 10 else 221,
            )
        )
    return sorted(
        entries, key=lambda r: (-r["sector"], round(r["z"][0] / 1e4), r["z"][1])
    )


def check(witness):
    data = base.read()
    table = [r + [0] for r in data["B"]]
    rates = data["xy"].copy()
    ranks = data["ranks"].copy()
    scores = [round(F(x + 6 * y, 7)) for x, y in rates]
    aux, t, a, p, sym, anti, q, x, y = operators()
    r = isqrt(7 * UNIT**2)
    double = []
    assert [z["sector"] for z in witness] == [311] * 6 + [221] * 5
    for i, row in enumerate(witness):
        c, d = row["z"]
        assert c * c + d * d > (UNIT // 4) ** 2
        for earlier in witness[:i]:
            g, h = earlier["z"]
            assert (c - g) ** 2 + (d - h) ** 2 > (UNIT // 20) ** 2
        vec = np.array(row["v"], dtype=object)
        assert vec.shape == (30, 2) and all(type(k) is int for k in vec.flat)
        u, v = vec.T
        norm = u @ u + v @ v
        assert norm > 0

        def act(op):
            re = op.real.astype(int).astype(object)
            im = op.imag.astype(int).astype(object)
            return re @ u - im @ v, im @ u + re @ v

        def mean(op, k):
            real, imag = act(op)
            return F(u @ real + v @ imag, norm * k)

        real, imag = act(aux)
        dx = UNIT * real - DEN * (c * u - d * v)
        dy = UNIT * imag - DEN * (c * v + d * u)
        assert dx @ dx + dy @ dy < base.RESIDUAL**2 * norm * (UNIT * DEN) ** 2
        assert abs(mean(a, 20) - int(i < 6)) < F(1, 100)
        if mean(p, 10) > F(1, 2):
            double.append(i + 10)

        def centre(*pair):
            k = round(pair[0] * SCALE)
            assert all(abs(t - F(k, SCALE)) + F(3, 10**10) < F(1, SCALE) for t in pair)
            return k

        S, A = mean(sym, 6), mean(anti, 6)
        diffs = [(mean(t, 1) - 4 * (S - A)) * UNIT / z for z in (r, r + 1)]
        table.append(
            [centre(S)]
            + [centre(*[(1 - S - A + k * t) / 2 for t in diffs]) for k in (1, -1)]
            + [centre(A)]
        )
        rates.append([centre(mean(op, 2)) for op in (x, y)])
        scores.append(centre(mean(q, 14)))
        ranks.append(6 if i < 6 else 3)
    assert len(double) == 2 and sum(ranks) == 243
    ordinary = [k["z"] for k in data["witness"]]
    ordinary += [k["z"] for i, k in enumerate(witness, 10) if i not in double]
    ordinary.append([-UNIT, 0])
    for (aa, bb), (cc, dd) in combinations(ordinary, 2):
        assert (aa - cc) ** 2 + (bb - dd) ** 2 > (UNIT // 20) ** 2
    return dict(
        scale=SCALE,
        error_units=1,
        B=table,
        xy=rates,
        Q=scores,
        ranks=ranks,
        double=double,
        witness_unit=UNIT,
        witness=witness,
    )


def read():
    data = json.loads(OUT.read_bytes())
    assert data == check(data["witness"])
    return data


if __name__ == "__main__":
    print(json.dumps(check(generate()), indent=2))
