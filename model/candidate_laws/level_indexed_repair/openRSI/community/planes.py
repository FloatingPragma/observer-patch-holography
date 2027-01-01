"""Exact finite local model for PC-91359. Run with python3 -IBS planes.py."""

from fractions import Fraction as F
from itertools import product

C, S = F(8099, 8101), F(180, 8101)
P = F(1, 5)
X, Y = (F(1), F(0)), (F(0), F(1))
ALICE = (
    X,
    (F(4, 5), F(3, 5)),
    (F(3, 5), F(4, 5)),
    (F(5, 13), F(12, 13)),
    Y,
    (F(-5, 13), F(12, 13)),
    (F(-3, 5), F(4, 5)),
    (F(-4, 5), F(3, 5)),
)
BOB = (
    X,
    (C, S),
    (C, -S),
    (F(12, 13), F(5, 13)),
    (F(15, 17), F(8, 17)),
    (F(4, 5), F(3, 5)),
    (F(3, 5), F(-4, 5)),
    Y,
    (F(-12, 13), F(5, 13)),
)
SIGNS = (-1, 1)


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1]


def reserve():
    """The two semicircles are in counterclockwise order, starting at X."""
    points = ALICE + tuple((-x, -y) for x, y in ALICE)
    n = len(ALICE)
    chords = []
    for k, ((x, y), (a, b)) in enumerate(zip(points, points[1:] + points[:1])):
        assert x * b > y * a
        q = a - x, b - y
        r = (abs(q[0]) + abs(q[1])) / 8
        signs = tuple(1 if (i - k - 1) % (2 * n) < n else -1 for i in range(n))
        chords.append((q, r, signs))
    assert sum(r for _, r, _ in chords) == 1
    for i, u in enumerate(ALICE):
        assert sum(r * signs[i] for _, r, signs in chords) == 0
        for j in range(2):
            assert sum(q[j] * signs[i] for q, _, signs in chords) == 4 * u[j]
    return chords


def model(v, chords):
    """Yield shared mass, local Alice means and local Bob mean on each branch."""
    flip = -1 if v[0] < 0 else 1
    x, y = flip * v[0], flip * v[1]
    d = (1 - C * x) / 2
    w = C * (C - x) / (2 * d), -S * y / (2 * d)
    z = w[0] - C**2, w[1]
    assert dot(w, w) <= 1 and dot(z, z) <= S**2 * (1 - d) / d
    rare = d <= P / 4
    background = (F(1),) + tuple(C**2 * a / (1 - P) for a, _ in ALICE[1:])
    yield 1 - P, background, flip * (1 if rare else 1 - 2 * d)
    t = [dot(q, w) / 4 for q, _, _ in chords]
    total = sum(map(abs, t))
    assert total <= 1
    for (q, r, signs), value in zip(chords, t):
        if rare:
            fill = (1 - total) * (2 * r - abs(value)) / (2 - total)
            prob = 2 * max(0, value) + fill
            assert 0 <= prob <= 4 * r
            miss = d * prob / (P * r)
        else:
            miss = d + d * dot(q, z) / (4 * P * r)
        assert 0 <= miss <= 1
        yield P * r, (F(1),) + signs[1:], flip * (1 - 2 * miss)


def main():
    assert C**2 + S**2 == 1 and S / C < F(173, 1000)
    assert all(dot(v, v) == 1 for v in ALICE + BOB)
    assert 4 * (4 - P) * S**2 < P**3
    assert max(abs(a) for a, _ in ALICE[1:]) * C**2 <= 1 - P
    chords = reserve()
    assert {1 - C * abs(x) <= P / 2 for x, _ in BOB} == {True, False}
    corr = {}
    for v in BOB:
        parts = list(model(v, chords))
        assert sum(r for r, _, _ in parts) == 1
        for weight, means, b in parts:
            assert weight > 0 and abs(b) <= 1 and all(abs(a) <= 1 for a in means)
        for i, u in enumerate(ALICE):
            target = C * u[0] * v[0] + S * u[1] * v[1]
            law = {}
            for a, b in product(SIGNS, repeat=2):
                # Conditional independence and a common fair sign g.
                law[a, b] = sum(
                    r * (1 + g * a * means[i]) * (1 + g * b * h) / 8
                    for r, means, h in parts
                    for g in SIGNS
                )
                assert law[a, b] == (1 + a * b * target) / 4
            corr[u, v] = sum(a * b * mass for (a, b), mass in law.items())
    plus, minus = (C, S), (C, -S)
    chsh = corr[X, plus] + corr[X, minus] + corr[Y, plus] - corr[Y, minus]
    assert chsh == 2
    # Increasing only S leaves a valid probability table but violates CHSH.
    extra = F(1, 10000)
    assert S + extra < 1
    assert chsh + 2 * extra * S > 2
    print(f"PC-91359 verified {len(corr) * 4} joint probabilities. CHSH = {chsh}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
