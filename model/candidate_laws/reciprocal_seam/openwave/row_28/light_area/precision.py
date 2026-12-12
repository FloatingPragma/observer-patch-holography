"""Check a short stable filter without trusting how its weights were selected."""

from fractions import Fraction as F
from math import comb, lcm

# Numerators from minimax approximation on [1/2,1], independent of any archive.
W = [
    0,
    598497331,
    5898246581,
    0,
    -1895667508,
    0,
    5042025011,
    0,
    0,
    -1381952865,
    0,
    4459412483,
    0,
    -4111853111,
    0,
    5083345050,
    0,
    -5512583054,
    0,
    11203608098,
    -14963003401,
    9971110489,
    -3641435997,
    618868531,
]
DEN = 10**8
TOL = F(1, 400)
ERROR = F(1, 10**6)


def residual():
    """Coefficients of DEN * (64(x^32−x^64) − sum w_t 18(1−x)p_t)."""
    poly = [0] * 65
    poly[32], poly[64] = 64 * DEN, -64 * DEN
    old, now = [1], [1]
    for w in W:
        nxt = [0] * (len(now) + 1)
        for j, c in enumerate(now):
            poly[j] -= 18 * w * c
            poly[j + 1] += 18 * w * c
            nxt[j + 1] += 2 * c
        for j, c in enumerate(old):
            nxt[j] -= c
        old, now = now, nxt
    return poly


def split(b, den):
    """Exact Bernstein coefficients on the two half intervals."""
    left, right = [], []
    n = len(b) - 1
    while b:
        left.append(b[0] << (len(b) - 1))
        right.append(b[-1] << (len(b) - 1))
        b = [x + y for x, y in zip(b, b[1:])]
    return (left, den << n), (right[::-1], den << n)


def verify():
    p = residual()
    scale = lcm(*(comb(64, k) for k in range(65)))
    b = [
        sum(comb(j, k) * p[k] * (scale // comb(64, k)) for k in range(j + 1))
        for j in range(65)
    ]

    def pieces(b, den, remaining):
        if max(map(abs, b)) <= TOL * den:
            return 1
        assert remaining > 0
        return sum(pieces(*pair, remaining - 1) for pair in split(b, den))

    return pieces(*split(b, scale * DEN)[1], 16)


def rounded_interval(signal):
    """The two launch faces each have A=1."""
    measured = [round(v / ERROR) * ERROR for v in signal]
    centre = sum(w * v for w, v in zip(W, measured, strict=True)) / DEN
    radius = TOL + ERROR * sum(map(abs, W)) / DEN
    return [str(centre - radius), str(centre + radius)]
