"""Test the round-trip inversion against direct integration on both light paths."""

from cmath import exp
from math import cos, e, pi, sin, sqrt

I = range(3)
PAIRS = ((0, 1), (0, 2), (1, 2))
ARMS = [(1, 0, 0), (0, 1, 0), (0.6, 0.8, 0), (0.6, 0, 0.8), (0, 0.6, 0.8)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def response(freq, q, L):
    if abs(q) == freq:
        return L * exp(1j * q * L) / 2 + sin(freq * L) / (2 * freq)
    return (freq * sin(freq * L) + 1j * q * (exp(1j * q * L) - cos(freq * L))) / (
        freq**2 - q * q
    )


def legs(freq, q, L, sign):
    # Direct integration with the emission and reflection legs kept distinct.
    m = 2048
    total = 0j
    for i in range(m + 1):
        s = i * L / m
        weight = 1 if i in (0, m) else 2 + 2 * (i % 2)
        out = exp(1j * (q * s - sign * freq * (s - L)))
        back = exp(1j * (q * (L - s) - sign * freq * s))
        total += weight * (out + back)
    return total * L / (6 * m)


def tensor(v):
    a = [[0j] * 3 for _ in I]
    a[0][0], a[1][1], a[2][2] = v[0], v[1], -v[0] - v[1]
    for (i, j), z in zip(PAIRS, v[2:], strict=True):
        a[i][j] = a[j][i] = (25 * z - 9 * a[i][i] - 16 * a[j][j]) / 24
    return a


def check(k, u, v, L):
    K = sqrt(dot(k, k))
    for x in (u, v):
        assert abs(dot(x, x) - 1) < 1e-14 and abs(dot(k, x)) < 1e-14
    assert abs(dot(u, v)) < 1e-14
    dt = 3 * L

    def field(i, j, t, derivative=False):
        out = 0j
        for sign, plus, cross in ((1, 1 + 2j, -0.3j), (-1, 0.2 - 1j, 2 + 0.6j)):
            a = plus * (u[i] * u[j] - v[i] * v[j]) + cross * (u[i] * v[j] + v[i] * u[j])
            out += a * exp(-1j * sign * K * t) * (-1j * sign * K if derivative else 1)
        return out

    rounds = [[] for _ in range(3)]
    for n in ARMS:
        q = dot(k, n)
        gain = response(K, q, L)
        assert abs(gain) >= sin(K * L) ** 2 / (2 * K) - 1e-12
        measured = []
        for sign in (1, -1):
            measured.append(legs(K, q, L, sign))
            assert abs(measured[-1] - gain) < 2e-10
        ds = []
        for index, outputs in enumerate(rounds):
            t = 0.37 + index * dt
            sample = sum(n[i] * n[j] * field(i, j, t) for i in I for j in I)
            ds.append(sample * measured[0])
            outputs.append(ds[-1] / gain)
        assert abs(ds[2] - 2 * cos(K * dt) * ds[1] + ds[0]) < 1e-10
    first, second, third = map(tensor, rounds)
    for i in I:
        for j in I:
            rate = K * (second[i][j] - cos(K * dt) * first[i][j]) / sin(K * dt)
            assert abs(rate - field(i, j, 0.37, True)) < 1e-8
            assert abs(first[i][j] - field(i, j, 0.37)) < 1e-9
            assert abs(third[i][j] - field(i, j, 0.37 + 2 * dt)) < 1e-9


def main():
    for L in (pi * 2**0.25 / 2, pi / 30):
        check((0, 0, 2), (1, 0, 0), (0, 1, 0), L)
        check((3, 4, 0), (0.8, -0.6, 0), (0, 0, 1), L)
        check(
            (1, -1, 2),
            (1 / sqrt(2), 1 / sqrt(2), 0),
            (-1 / sqrt(3), 1 / sqrt(3), 1 / sqrt(3)),
            L,
        )
    for n in ARMS:
        assert abs(legs(10, 10 * n[2], pi, 1)) < 1e-11
    score = 1 - 2 / e - 3 / e**2
    assert score + 3 * 0.046 < 0 < 1 + 2 / e + 1 / e**2
    print("Two lengths, three waves each, both signs, five arms and a blind control.")
    print("One quantum, four-setting value", score)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
