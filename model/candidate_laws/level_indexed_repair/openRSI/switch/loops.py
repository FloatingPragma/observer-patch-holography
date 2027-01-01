"""Phase coefficients for a shrinking freely falling array. All checks are exact."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt

AXES = range(3)
ORIGIN = (0, 0, 0)
TIPS = ((44, 0, 0), (44, 117, 0), (44, 0, 240))
PAIRS = ((1, 2), (2, 0), (0, 1))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def cross(x, y):
    return tuple(x[i] * y[j] - x[j] * y[i] for i, j in PAIRS)


def scale(c, x):
    return tuple(c * a for a in x)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def length(x):
    d = isqrt(dot(x, x))
    assert d * d == dot(x, x) and d > 0
    return d


def motion(x, h, w):
    return add(scale(h, x), cross(w, x))


def phase(route, h, w, omega, chirp):
    """Trace moving endpoints one leg at a time, keeping orders one and two."""
    x = ORIGIN
    first = second = 0
    for y in (*route, ORIGIN):
        edge = add(y, scale(-1, x))
        distance = length(edge)
        departure = scale(first, motion(x, h, w))
        first += distance
        arrival = scale(first, motion(y, h, w))
        second += Q(dot(edge, add(arrival, scale(-1, departure))), distance)
        x = y
    return omega * first, omega * second + Q(chirp, 2) * first**2


def read(tips, h, w, omega, chirp):
    def send(*route):
        return phase(route, h, w, omega, chirp)

    radius = [Q(send(x)[0], 2) for x in tips]
    g = [[0] * 3 for _ in AXES]
    for i in AXES:
        g[i][i] = radius[i] ** 2
    m = []
    for i, j in PAIRS:
        p, u = send(tips[i], tips[j])
        r, v = send(tips[j], tips[i])
        assert p == r
        side = Q(p + r, 2) - radius[i] - radius[j]
        g[i][j] = g[j][i] = (g[i][i] + g[j][j] - side**2) / 2
        m.append((u - v) / 2)
    return g, tuple(m)


def determinant(g):
    return dot(g[0], cross(g[1], g[2]))


def correction(g, m):
    gm = tuple(dot(row, m) for row in g)
    d = determinant(g)
    assert d > 0 and g[0][0] > 0
    return (dot(m, gm) - 3 * gm[0] ** 2 / g[0][0]) / d


def test_array(tips, h, w, omega, chirp):
    # The derivative of each squared range is twice the common rate times it.
    for x in tips:
        assert dot(x, motion(x, h, w)) == h * dot(x, x)
    for i, j in PAIRS:
        edge = add(tips[i], scale(-1, tips[j]))
        assert dot(edge, motion(edge, h, w)) == h * dot(edge, edge)
    g, m = read(tips, h, w, omega, chirp)
    for i, j in product(AXES, repeat=2):
        assert g[i][j] == omega**2 * dot(tips[i], tips[j])
    assert m == tuple(omega * dot(tips[j], cross(w, tips[i])) for i, j in PAIRS)
    assert (m == ORIGIN) == (w == ORIGIN)
    # Compare against the physical spin contribution in the original frame.
    e = tips[0]
    spin = cross(w, e)
    expected = (3 * Q(dot(spin, spin), dot(e, e)) - 2 * dot(w, w)) / omega**2
    assert correction(g, m) == expected


def main():
    # Include a reflection and a different longitudinal tip.
    arrays = (TIPS, (TIPS[0], TIPS[2], TIPS[1]), (TIPS[1], TIPS[2], TIPS[0]))
    count = 0
    pilots = ((Q(-1, 3), 2, -3), (0, 2, 0), (Q(2, 5), Q(3, 2), 5))
    for tips, (h, omega, chirp), w in product(
        arrays, pilots, product((-1, 0, 1), repeat=3)
    ):
        test_array(tips, h, w, omega, chirp)
        count += 1
    g, m = read(TIPS, 0, (0, 0, 1), 2, 0)
    assert m == (-10296, 0, 10296)
    assert correction(g, m) == Q(1, 4)
    assert read(TIPS, 0, (0, 0, -1), 2, 0) == (g, scale(-1, m))
    assert read(TIPS, 0, ORIGIN, 2, 0) == (g, ORIGIN)
    assert correction(g, (0, 0, 0)) == 0
    assert sum(g[i][i] for i in AXES) == 308388 < 320000
    assert determinant(g) == 97696618905600 > 9 * 10**13
    assert Q(2 * 320000 * 3, 9 * 10**13) < Q(22, 10**9)
    print(f"{count} arrays and motions | three echo phases and six loop phases")
    print(
        f"Half differences {tuple(map(int, m))} | spin correction 1/4 | null bound < 2.2e-8"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
