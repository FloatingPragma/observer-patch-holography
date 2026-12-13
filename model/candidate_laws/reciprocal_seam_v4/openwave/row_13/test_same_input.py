"""Exact four-edge certificate for a compact launch and its own heralded split."""

from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import json

import sympy as sp

R = sp.Rational
HERE = Path(__file__).parent
INDICES = (0, 3, 5)
KEYS = ("compact_split", "compact_split_long")


def real_part(bank):
    # Six diagonals followed by two settings (sum, then i) per pair.
    assert len(bank) == 36
    h = sp.diag(*bank[:6])
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        h[i, j] = h[j, i] = bank[6 + 2 * k] - R(bank[i] + bank[j], 2)
    return h.extract(INDICES, INDICES)


def forms():
    raw = (HERE / "phase_witness.json").read_bytes()
    spec = json.loads(raw)
    high = json.loads((HERE / "split_phase.json").read_bytes())
    ports = (HERE.parent / "row_15" / "phase_price.json").read_bytes()
    assert high["source_sha256"] == sha256(raw).hexdigest()
    assert spec["phase_price_sha256"] == sha256(ports).hexdigest()
    data = json.loads(ports)
    assert high["manifest"] == spec["manifest_sha256"] == data["manifest_sha256"]
    b = real_part(high["higher"]) / high["unit"]
    initial = sum(data["sweep_ports"], [])
    result = []
    for key in KEYS:
        row = spec[key]
        weights = row["weights"]
        scale = sum(abs(a) for a in weights)
        assert row["weight_sum"] == scale
        x = sp.zeros(3)
        numer = sp.zeros(3)
        for i, a in enumerate(weights):
            v = sp.Matrix(initial[i]).extract(INDICES, INDICES)
            x += a * ((v + v.T) / data["unit"] - sp.ones(3))
            numer += a * (2 * real_part(high["plus"][i]) / high["unit"] - b)
        result.append((x / scale, numer / scale))
    return b, result


def test_common_zero():
    b, scores = forms()
    for sign, cut in ((1, R(19, 1000)), (-1, R(1, 10))):
        a = sign * (b - cut * sp.eye(3))
        assert all(a[:k, :k].det() > 0 for k in (1, 2, 3))

    def f(p, q):
        t = sp.Matrix([1, p, q])

        def mean(h):
            return (t.T * h * t)[0]

        a, c = [mean(x) * mean(b) - mean(y) * t.dot(t) for x, y in scores]
        return 3 * a - 5 * c, a

    grid = [R(k, 4) for k in range(5)]
    basis = sp.Matrix(
        [[comb(4, i) * z**i * (1 - z) ** (4 - i) for i in range(5)] for z in grid]
    )

    def p(z):
        return R(3, 20) + z / 5

    def q(z):
        return -1 + z / 5

    for side, sign in [(0, -1), (1, 1)]:
        lo = sp.Matrix([f(p(side), q(z))[0] for z in grid])
        hi = sp.Matrix([f(p(z), q(side))[1] for z in grid])
        assert min(sign * basis.inv() * lo) > R(815, 10**7)
        assert min(sign * basis.inv() * hi) > R(144, 10**7)
    eps = R(1, 10**9)
    assert (1 + R(7, 20) ** 2 + 1) ** 2 < R(451, 100)
    err = R(451, 100) * (R(6, 10**7) * R(1, 10) + 5 * eps + 15 * eps)
    assert 8 * err < R(4, 10**6)


def test_nominal_example():
    b, scores = forms()
    t = sp.Matrix([1, R(248672833, 10**9), R(-885579209, 10**9)])
    flag = (t.T * b * t)[0]
    assert abs(flag / t.dot(t) - R(39804763, 10**9)) < R(1, 10**9)
    for (x, y), expected in zip(scores, (4680220, 4289014), strict=True):
        compact = (t.T * x * t)[0] / t.dot(t)
        heralded = (t.T * y * t)[0] / flag
        assert abs(compact - R(expected, 10**9)) < R(1, 10**9)
        assert abs(compact - heralded) < R(1, 10**11)
