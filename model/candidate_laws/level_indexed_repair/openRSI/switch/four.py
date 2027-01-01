"""Recover two dates and an anisotropic tide from distance tables. python3 -IBS four.py"""

from math import asin, asinh, atan2, cos, sin, sinh, sqrt
from pathlib import Path
from runpy import run_path

helpers = run_path(str(Path(__file__).with_name("relative.py")))
mul, inverse, q, root = (helpers[k] for k in ("product", "inverse", "ratio", "zeros"))
axes = range(3)


def time(v, k):
    if k > 0:
        return asin(v * sin(sqrt(k))) / sqrt(k)
    if k < 0:
        return asinh(v * sinh(sqrt(-k))) / sqrt(-k)
    return v


def infer(a, b):
    """Principal ratios in increasing order, for eigenvalues in [-1,1]."""
    assert all(0 < v < w < 1 for v, w in zip(a, b, strict=True))
    assert a[-1] > a[0]
    lo = max(time(v, 1) for v in a)
    hi = min(time(v, -1) for v in a)
    assert lo < hi  # interior controls

    def candidates(x):
        ks = [root(lambda k: q(x, k) - v, -1, 1) for v in a]
        return ks, [time(w, k) for w, k in zip(b, ks, strict=True)]

    def difference(x):
        _, y = candidates(x)
        return y[-1] - y[0]

    assert difference(lo) < 0 < difference(hi)
    x = root(difference, lo, hi)
    ks, yy = candidates(x)
    assert max(yy) - min(yy) < 5e-13
    y = sum(yy) / 3
    for t, obs in ((x, a), (y, b)):
        assert all(abs(q(t, k) - v) < 1e-12 for k, v in zip(ks, obs, strict=True))
    return x, y, ks


def distances(t, ks):
    # Four probes and reference. Unknown, deliberately nonorthogonal velocities.
    vel = [[2, 1, 3, 1, 0], [1, 1, 0, 2, 0], [1, -1, 2, 3, 0]]
    points = transpose(
        [
            [v * helpers["fundamental"](t, k) for v in row]
            for k, row in zip(ks, vel, strict=True)
        ]
    )
    return [
        [sqrt(sum((p[i] - r[i]) ** 2 for i in axes)) for p in points] for r in points
    ]


def transpose(a):
    return list(map(list, zip(*a, strict=True)))


def gram(d):
    return [
        [(d[i][4] ** 2 + d[j][4] ** 2 - d[i][j] ** 2) / 2 for j in range(4)]
        for i in range(4)
    ]


def factor(g):
    l = [[0.0] * 3 for _ in axes]
    for i in axes:
        for j in range(i, 3):
            v = g[i][j] - sum(l[k][i] * l[k][j] for k in range(i))
            l[i][j] = sqrt(v) if i == j else v / l[i][i]
    return l


def rotate(a, rotation):
    return mul(transpose(rotation), mul(a, rotation))


def principal(m):
    basis = [[float(i == j) for j in axes] for i in axes]
    for _ in range(30):
        i, j = max(((0, 1), (0, 2), (1, 2)), key=lambda ij: abs(m[ij[0]][ij[1]]))
        if abs(m[i][j]) < 1e-15:
            break
        angle = atan2(2 * m[i][j], m[i][i] - m[j][j]) / 2
        r = [[float(u == v) for v in axes] for u in axes]
        r[i][i] = r[j][j] = cos(angle)
        r[j][i], r[i][j] = sin(angle), -sin(angle)
        m, basis = rotate(m, r), mul(basis, r)
    order = sorted(axes, key=lambda i: m[i][i])
    return [[row[j] for j in order] for row in basis]


def read(tables):
    # No dates, directions or speeds passed. Fit only the first three probes.
    grams = [gram(table) for table in tables]
    blocks = [[r[:3] for r in g[:3]] for g in grams]
    w = inverse(factor(blocks[-1]))
    basis = principal(rotate(blocks[0], w))
    transform = mul(w, basis)
    pairs = []
    for g in blocks[:2]:
        m = rotate(g, transform)
        assert all(abs(m[i][j]) < 1e-12 for i in axes for j in axes if i != j)
        pairs.append([sqrt(m[i][i]) for i in axes])
    result = infer(*pairs)
    # Expansion of the held fourth probe in this basis of launches stays fixed.
    coefs = mul(inverse(blocks[-1]), [[row[3]] for row in grams[-1][:3]])
    for g in grams[:2]:
        pred = mul([row[:3] for row in g], coefs)
        assert all(abs(a[0] - r[3]) < 1e-11 for a, r in zip(pred, g, strict=True))
    return result


def main():
    for x, y in ((0.23, 0.78), (5 / 6, 11 / 12), (5 / 6, 1 - 1 / 18432)):
        for ks in ((-0.77, 0.0, 0.3), (0.67, 0.3, -0.81), (-0.8, -0.24, -0.24)):
            surveys = [distances(t, ks) for t in (x, y, 1.0)]
            u, v, fit = read(surveys)
            assert max(abs(x - u), abs(y - v)) < 1e-8
            assert max(abs(a - b) for a, b in zip(sorted(ks), fit, strict=True)) < 1e-7
            print(f"Two recovered fractions {u:.9f}, {v:.9f}, trace {sum(fit):.7f}")
    for k in (-1.0, -0.47, 0.0, 0.88, 1.0):
        a, b = (time(v, k) for v in (0.31, 0.76))
        assert 0 < a < b < 1 and abs(q(a, k) - 0.31) + abs(q(b, k) - 0.76) < 1e-13
    print("Isotropic ambiguity and held fourth probe checked.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
