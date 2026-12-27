"""An exact comparison between a coherent pair step and independent replies."""

from functools import cache
from itertools import product

from .exact import Q, ROOT


# Order for native axes and for bits in each deterministic assignment.
PORTS = (0, 1, 7, 10, 11, 5)
G = ROOT/5
SIGNS = (-1, 1)
PAIRS = tuple(product(PORTS, repeat=2))
# Row (word, a, b) has mass (a + b sqrt(5))/200.
LOCAL = (
    (28, 30, -10), (44, 80, -32), (142, -10, 6), (236, 40, -16),
    (238, -85, 39), (270, 20, -4), (390, 100, -44), (396, -60, 28),
    (398, -40, 24), (422, -20, 12), (494, 75, -33), (520, -30, 18),
    (768, 20, -4), (772, -60, 36), (1148, -10, 6), (1560, 25, -3),
    (1816, 25, -11), (2295, -10, 6), (2535, -60, 28), (2817, 40, -16),
    (2946, -60, 28), (2947, 50, -22), (2950, 80, -32), (3319, 25, -11),
    (3441, -10, 6), (3555, 50, -22), (3575, 25, -11), (3715, 25, -11),
    (3841, -10, 6), (3968, 40, -16), (3971, -85, 39),
)


def coordinates(port):
    """X, sin(2 pi/5) times Y, Z. The sine always enters twice."""
    if port == 0:
        return Q(), Q(), Q(1)
    c = (ROOT-1)/4
    s2 = 1-c*c
    d = -(1+ROOT)/4
    k = PORTS.index(port)-1
    return (2*G*(1, c, d, d, c)[k],
            2*G*s2*(0, 1, 2*c, -2*c, -1)[k], G)


def moments(a, b):
    """Two means and a product after the hypothesized full question change."""
    c = (ROOT-1)/4
    u = 2*G
    x, y, z = coordinates(a)
    i, j, k = coordinates(b)
    return (u*c*x-u*G*y+G*z, u*c*i-u*G*j+G*k,
            u*u*x*i+G*G*z*k+u*G*c*(x*k+i*z)-u*(y*k+j*z))


def probabilities(a, b):
    left, right, corr = moments(a, b)
    return {(i, j): (1+i*left+j*right+i*j*corr)/4 for i, j in product(SIGNS, repeat=2)}


def response(word, a, b):
    left, right = divmod(word, 64)
    return tuple(1-2*((bits >> (5-PORTS.index(axis))) & 1)
                 for bits, axis in ((left, a), (right, b)))


@cache
def remainder(a, b):
    row = probabilities(a, b)
    for word, x, y in LOCAL:
        row[response(word, a, b)] -= Q(x, y)/200
    return row


def verify():
    # A four-setting lower bound and a matching full-table certificate.
    score = sum(sign*moments(a, b)[2] for a, b, sign in
                ((0, 7, -1), (0, 5, 1), (5, 7, 1), (5, 5, 1)))
    cost = (score-2)/2
    if cost != 2*G/5 or any(Q(x, y) <= 0 for _, x, y in LOCAL):
        raise ValueError("Invalid local component")
    for a, b in PAIRS:
        rest = remainder(a, b)
        if min(rest.values()) < 0 or sum(rest.values()) != cost:
            raise ValueError("Invalid remaining weight")
        if rest[1, 1] != rest[-1, -1] or rest[1, -1] != rest[-1, 1]:
            raise ValueError("Remaining local marginals must both be fair")
    return score, cost


if __name__ == "__main__":
    for value in verify():
        print(value.coefficients())
