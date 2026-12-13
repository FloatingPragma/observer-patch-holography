"""Independent character calculation with interval trigonometry."""

from collections import defaultdict
from functools import cache
from itertools import combinations, permutations
import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import sympy as sp

from . import residual as r
from ...runner import check

IV = MPIntervalContext()
IV.dps = 28
G = IV.pi / 4
SAVED = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(r.read(), SAVED)


def fixed(perm, j):
    if j < 0:
        return 0
    return sum(all(perm[i] in u for i in u) for u in combinations(range(len(perm)), j))


def test_characters():
    # Exact colour basis on the signed orbit, with integer pivots.
    labels = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
    signed = r.e.m.camera.camera.singlet(((0, 1), (2, 3), (4, 5)))
    b = sp.Matrix([signed.get(t, 0) for t in labels])
    moves = [
        [labels.index(t[:j] + t[j : j + 2][::-1] + t[j + 2 :]) for t in labels]
        for j in range(5)
    ]
    k = 0
    while k < b.cols:
        for move in moves:
            trial = b.row_join(b[move, k])
            if trial.rank() > b.cols:
                b = trial
        k += 1
    assert b.cols == 5
    rows = list(b.T.rref()[1])
    inverse = b[rows, :].inv()
    for perm in permutations(range(6)):
        idx = [labels.index(tuple(labels[i][j] for j in perm)) for i in rows]
        flips = sum(perm[i] > perm[j] for i, j in combinations(range(6), 2))
        assert (inverse * b[idx, :]).trace() == (-1) ** flips * (
            fixed(perm, 3) - fixed(perm, 2)
        )
    # Neutral order is the two-subset of positions carrying uppers.
    third = (sp.eye(6) - sp.eye(6)[::-1, :]) / 2
    one = sp.ones(6) / 6
    for perm in permutations(range(4)):
        idx = [
            r.c.NEUTRAL.index(tuple(sorted(perm[j] for j in u))) for u in r.c.NEUTRAL
        ]
        for k, h in enumerate((one, third, sp.eye(6) - third - one)):
            assert h[idx, :].trace() == fixed(perm, k) - fixed(perm, k - 1)


@cache
def signs(edges, block):
    # Character of (2,2,2) on six colours, or (2,2), (3,1), (4) on neutrals.
    n, k = [(4, 2), (4, 1), (4, 0), (6, 3)][block]
    a = b = 0j
    size = len(edges)
    for m in range(size + 1):
        for word in combinations(edges, m):
            perm = list(range(n))
            for i in word:
                perm[i], perm[i + 1] = perm[i + 1], perm[i]

            chi = (fixed(perm, k) - fixed(perm, k - 1)) * ((-1) ** m if n == 6 else 1)
            z = chi * (1 - 1j) ** (size - m) * (1 + 1j) ** m
            a += z
            b += z * (size + 1j * (2 * m - size))
    scale = [2, 3, 1, 5][block] * (2**size)
    return IV.mpc(a.real, a.imag) / scale, G * IV.mpc(b.real, b.imag) / scale


def product(ab, xy):
    a, b = ab
    x, y = xy
    return a * x, b * x + a * y


@cache
def hopless(delta):
    if not delta:
        return IV.mpc(1), IV.mpc(0)
    t = IV.mpf(delta[-1]) / 216
    w = IV.sqrt(G**2 + t**2)
    # Two scalar eigenvalues with weights of the incident arrangement.
    a = b = 0
    for s in (-1, 1):
        e = G + t + s * w
        z = (1 - s * t / w) / 2 * IV.exp(-1j * e)
        a += z
        b += z * e
    return product(hopless(delta[:-1]), (a, b))


@cache
def diagonal(power, delta):
    e = IV.mpf(power) / 27
    z = IV.exp(-1j * e)
    return product((z, e * z), hopless(delta))


def test_interval():
    chart, layouts, _, _ = r.layouts()
    sums = defaultdict(lambda: (0, 0))
    for q in layouts.tolist():
        delta = []
        ranks = {1: [], 0: []}
        for i in sum(chart["layers"], []):
            if q[i] != q[i + 1]:
                before = sum(q[: i + 1])
                delta.append((before + q[i + 1] - q[i]) ** 2 - before**2)
            elif q[i] != -3:
                ranks[q[i]].append(q[:i].count(q[i]))
        key = (tuple(ranks[1]), tuple(ranks[0]))
        power = sum(sum(q[:j]) ** 2 for j in range(1, 12))
        a, b = diagonal(power, tuple(sorted(delta)))
        x, y = sums[key]
        sums[key] = x + a, y + b
    all_z = [0, 0, 0]

    def verify(row, values):
        for key, v in zip(
            ("normalized_u", "normalized_du", "normalized"), values, strict=True
        ):
            for name, num in (("_re", v.real), ("_im", v.imag)):
                assert abs(num - row[key + name]) < IV.mpf("1e-11")

    for j, row in enumerate(SAVED["sectors"]):
        u = du = 0
        for (co, ne), h in sums.items():
            a, b = product(h, product(signs(co, 3), signs(ne, j)))
            u += a
            du += b
        d0 = IV.mpf(52) / 27 + G * (34 - [0, 1, 3][j]) / 3
        values = [x / len(layouts) for x in (u, du, du - d0 * u)]
        verify(row, values)
        for i, x in enumerate(values):
            all_z[i] += x * [2, 3, 1][j] / 6
    verify(SAVED, all_z)
    u, du, z = all_z
    assert z.real**2 + z.imag**2 > IV.mpf(".0155")
