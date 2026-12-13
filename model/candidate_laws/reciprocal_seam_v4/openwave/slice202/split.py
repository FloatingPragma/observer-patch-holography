"""A finite lower bound for coherent combinations of truncated folded singles."""

from fractions import Fraction as F
from math import isqrt
from collections import defaultdict
from itertools import combinations
import json
from pathlib import Path
import numpy as np

from . import guide_alias as run

N = 512
SCALE = 2**32
FAC = 512
BOUND = 111 / 1024
SLACK = 1 / 2048


def phases():
    # t=(5+sqrt(6))/2. The two factors are (-3+iu)/(3+iu), u=2t or 2t-2.
    a = isqrt(6 * 10**40)
    out = []
    for n in [5, 3]:
        u = [n + F(a + i, 10**20) for i in [0, 1]]
        vals = []
        for f in [lambda x: (x * x - 9) / (x * x + 9), lambda x: 6 * x / (x * x + 9)]:
            # Real part increasing, imaginary decreasing for u>3.
            t = round(f(u[0]) * 2**35)
            assert all(abs(f(x) * 2**35 - t) < 1 for x in u)
            vals.append(t / 2**35)
        out.append(complex(*vals))
    return out


def tri(a):
    return np.kron(np.kron(a, a), a)


def contractions():
    unit = np.eye(8)
    turn = np.kron(np.eye(4), np.array([[1 - 1j, 1 + 1j], [1 + 1j, 1 - 1j]]) / 2)
    a, b = unit[:-1], turn[1:]
    return a, b, (1 + 1j) * b - 1j * a, (1 - 1j) * a + 1j * b


def matrix():
    a, b, w, d = contractions()
    mu, nu = phases()
    h = np.kron(np.eye(4), np.ones((2, 2))) / 2
    base = (1 - BOUND) * np.eye(N) - tri(h)
    m = np.tile(base, (2, 2)).astype(complex)
    for x, y, z in [(b, a, mu), (w, d, nu)]:
        squares = tri(x.conj().T @ x) + tri(y.conj().T @ y)
        cross = z * tri(x.conj().T @ y)
        for sg, i in [(1, 0), (-1, N)]:
            m[i : i + N, i : i + N] += FAC * (squares - sg * (cross + cross.conj().T))
    m -= SLACK * np.eye(2 * N)
    assert np.max(abs(m)) < 2**18
    np.testing.assert_array_equal(m * SCALE, np.round(m * SCALE))
    return m


def certificate():
    m = matrix()
    # This call suggests a factor. Only the independently checked residual matters.
    factor = np.linalg.cholesky(m)
    hi = np.round(factor * 2**10)
    lo = np.round((factor - hi / 2**10) * 2**30)
    assert np.max(abs(hi)) < 2**18 and np.max(abs(lo)) < 2**20

    # Integral components and exact binary64 products and sums. Round each
    # lower part to a multiple of 2^-32 before summing.
    def block(x, y, shift):
        g = x @ y.conj().T
        assert np.max(abs(g)) < 2**51
        return np.round(g * 2.0**shift)

    hh = block(hi, hi, 12)
    hh_cross = block(hi, lo, -8)
    ll = block(lo, lo, -28)
    assert np.max(abs(hh)) < 2**51 and np.max(abs(hh_cross)) < 2**45
    z = m * SCALE - hh - hh_cross - hh_cross.conj().T - ll
    assert np.max(abs(z)) < 2**24
    resid = int(np.max(np.sum(abs(z.real) + abs(z.imag), axis=1)))
    err = F(resid + 3 * 2 * N, SCALE)
    # Two crossed terms, each phase error below 2^-34, W,D have norm < 5/2.
    phase = 2 * FAC * F(1, 2**34) * (1 + F(5, 2) ** 6)
    assert err < F(1, 10000) and phase < F(1, 50000) and F(6, 50000) < SLACK
    return dict(
        split_lower=BOUND,
        slack=SLACK,
        gram_error_below=0.0001,
        phase_error_below=0.00002,
        factor=FAC,
        dyadic_phases=[
            [round(z.real * 2**35), round(z.imag * 2**35)] for z in phases()
        ],
    )


def multiply(z, w):
    # Components in the basis 1, sqrt(6), i, i sqrt(6).
    a, b, c, d = z
    x, y, u, v = w
    return (
        a * x + 6 * b * y - c * u - 6 * d * v,
        a * y + b * x - c * v - d * u,
        a * u + 6 * b * v + c * x + 6 * d * y,
        a * v + b * u + c * y + d * x,
    )


def column(j):
    h = 2 * j - 3
    factors = [[(x, 0, y, 1) for y in (5, 3)] for x in (h, h - 2)]
    vals = []
    for x in range(24):
        k, p = divmod(x, 2)
        z = factors[p][p]
        for t in range(11):
            for v in factors[int(t < k)]:
                z = multiply(z, v)
        vals.append(z)
    return vals


def compact():
    # Project each orbit to its constant vector before summing squared norms.
    c = [column(j) for j in (1, 2, 3)]
    by_pair = defaultdict(list)
    d = [0, 0]
    for x, y, z in combinations(range(24), 3):
        v = multiply(multiply(c[0][x], c[1][y]), c[2][z])
        by_pair[x // 2, y // 2, z // 2].append(v)
        a, b, r, s = v
        d[0] += 8 * (a * a + 6 * b * b + r * r + 6 * s * s)
        d[1] += 16 * (a * b + r * s)
    num = d.copy()
    for group in by_pair.values():
        assert len(group) in (2, 8)
        a, b, r, s = map(sum, zip(*group, strict=True))
        num[0] -= (8 // len(group)) * (a * a + 6 * b * b + r * r + 6 * s * s)
        num[1] -= (16 // len(group)) * (a * b + r * s)
    # Evaluate at two rational enclosures. The ratio is monotone or constant.
    scale = 10**80
    root = isqrt(6 * scale * scale)
    for r in (root, root + 1):

        def f(a):
            return scale * a[0] + r * a[1]

        assert f(d) > 0
        assert F(10636974, 10**8) < F(f(num), f(d)) < F(10636975, 10**8)
    return [10636974, 10636975]


def read():
    witness = certificate()
    bounds = compact()
    raw = json.loads(run.HERE.joinpath("guide_alias.json").read_bytes())
    assert raw["guide_sha256"] == run.GUIDE_SHA
    probability = raw["extended"]["trials"]["compact"]["any_odd"][0]
    assert probability < 0.10638 < BOUND - 0.002
    return dict(
        guide_sha256=run.GUIDE_SHA,
        manifest_sha256=run.guide.PIN,
        prepared_probability=probability,
        exact_bounds_per_100million=bounds,
        **witness,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    out = Path(__file__).with_suffix(".json")
    receipt = read()
    print(receipt)
    assert receipt == json.loads(out.read_bytes())
