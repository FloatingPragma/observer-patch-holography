"""Numerical controls for the arbitrary-alphabet bound. Run python3 -IBS check.py."""

from cmath import exp
from itertools import product
from math import pi, prod, sqrt
from collections import defaultdict


def test(dims, epsilon):
    n = prod(dims)
    e = epsilon / 100
    labels = list(product(*(range(d) for d in dims)))
    modes = [j for j in labels if j[0]]
    m = len(modes)
    assert 2 * m >= n
    a, b = sqrt((1 - e) / (2 * m)), sqrt(e / 2) / n
    first, second = defaultdict(float), defaultdict(float)
    direct = formula = 0.0
    for j in modes:
        phase = [
            exp(2j * pi * sum(k * x / d for k, x, d in zip(j, h, dims, strict=True)))
            for h in labels
        ]
        assert abs(sum(phase)) < 1e-11
        # Project each original B prefix on the Fourier direction.
        overlap = defaultdict(complex)
        for h, z in zip(labels, phase, strict=True):
            overlap[h[1::2]] += z / n
        assert max(map(abs, overlap.values())) < 1e-12
        zplus = zminus = 1.0
        for sign in (1, -1):
            amplitudes = []
            for i, z in enumerate(phase):
                tag = 1 if z.real >= 0 else -1
                if i == 0 or sign == tag:
                    amplitudes.append((a if i == 0 else 0) + sign * b * z)
                    if i:
                        if sign == 1:
                            zplus += z
                        else:
                            zminus += z
            direct += abs(sum(amplitudes)) ** 2 - sum(abs(t) ** 2 for t in amplitudes)
        s = sum(abs(z.real) for z in phase) - 1
        quad = abs(zplus) ** 2 + abs(zminus) ** 2 - n - 1
        assert s >= n / 6 - 1e-11
        assert quad >= n * n / 8 - 1.5 * n - 1e-10
        formula += 2 * a * b * s + b * b * quad
    assert abs(direct - formula) < 2e-11
    for h in labels:
        for errors, sub in ((first, h[::2]), (second, h[1::2])):
            if any(sub):
                errors[sub] += e / n
    for errors in (first, second):
        assert sum(errors.values()) <= e + 1e-14
        for mass in errors.values():
            assert mass / (mass + 0.5 * mass / sum(errors.values())) <= epsilon
    assert direct / 2 > (sqrt(n * epsilon) + n * epsilon) / 20000
    return direct / 2


def unsharp():
    # Trine qubit effects E_i = (2/3)|v_i><v_i| do not mutually commute.
    # V stacks their square roots. Test the dilation on both input columns.
    v = []
    for j in range(3):
        z = exp(2j * pi * j / 3)
        v.extend(
            [[sqrt(1 / 6), sqrt(1 / 6) * z.conjugate()], [sqrt(1 / 6) * z, sqrt(1 / 6)]]
        )
    u = [[0j] * 8 for _ in range(8)]
    for i in range(6):
        for k in range(2):
            u[2 + i][k], u[k][2 + i] = v[i][k], v[i][k].conjugate()
        for j in range(6):
            u[2 + i][2 + j] = int(i == j) - sum(
                v[i][k] * v[j][k].conjugate() for k in range(2)
            )
    for i, j in product(range(8), repeat=2):
        assert abs(sum(u[i][k] * u[k][j] for k in range(8)) - int(i == j)) < 1e-13
    for j in range(3):
        z = exp(2j * pi * j / 3)
        for k, l in product(range(2), repeat=2):
            entry = sum(u[k][t] * u[t][l] for t in (2 + 2 * j, 3 + 2 * j))
            assert abs(entry - z ** (k - l) / 3) < 1e-13


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    unsharp()
    for dims in [
        (2,),
        (3,),
        (4,),
        (2, 3),
        (3, 4, 2),
        (2, 2, 2, 2, 2),
        (7, 3, 2),
        (64,),
    ]:
        print(dims, [test(dims, eps) for eps in (1e-8, 0.01, 1.0)])
