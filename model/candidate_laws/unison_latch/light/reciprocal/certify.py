"""Interval proof on the whole simplex of free durations, including loss."""

from itertools import combinations_with_replacement
from math import factorial
from functools import lru_cache

from mpmath import iv
from . import predict

# Separate bounds for 62→24 and 24→62. Each row bounds all coefficients
# of the corresponding degree after dividing by the multinomial count.
FLOORS = (
    ("0.105", "-0.0081", "-0.0171", "-0.0005"),
    ("0.114", "-0.014", "-0.0205", "-0.002"),
)


def adjoint(matrix):
    def conj(v):
        return iv.mpc(v.real, -v.imag)

    return matrix.T.apply(conj)


def setup(i, turns):
    unit = iv.eye(3)
    g = (1 + iv.sqrt(5)) / 2
    axes = {
        index: iv.matrix(t) / iv.sqrt(1 + g * g)
        for index, t in ((0, [0, 1, g]), (1, [1, g, 0]), (5, [g, 0, 1]))
    }
    p = axes[1] * axes[1].T
    z = (p + (unit - p) * iv.exp(-1j * iv.pi / 6))[:, 0]
    projectors = [p]
    rotation = unit
    for port, t in zip(predict.TURNS[i], turns, strict=True):
        n = axes[port]
        x, y, z0 = n
        cross = iv.matrix([[0, -z0, y], [z0, 0, -x], [-y, x, 0]])
        helix = (unit - n * n.T - cross * 1j) / 2
        angle = iv.mpf(t) + iv.mpf(["-1e-10", "1e-10"])
        rotation = (unit + helix * (iv.exp(angle * 1j) - 1)) * rotation
        projectors.append(adjoint(rotation) * p * rotation)
    projectors.append(iv.zeros(3))
    ray = iv.matrix([iv.mpc(x, y) for x, y in predict.RAYS[i]])
    ray = ray / iv.sqrt(sum(x * x + y * y for x, y in predict.RAYS[i]))
    return projectors, z * adjoint(z), adjoint(rotation) * ray


def certificate(i, turns):
    P, rho, ray = setup(i, turns)

    def action(j, x):
        return (P[j] * x - x * P[j]) * (1j * iv.pi / 6)

    # Each derivative hits either its gate or the shared initial tick
    # with the opposite sign. The ordered list preserves gate chronology.
    @lru_cache(None)
    def derivative(indices, before):
        if indices:
            return action(indices[-1], derivative(indices[:-1], before)) + derivative(
                indices[:-1], before + 1
            )
        if before:
            return -action(0, derivative((), before - 1))
        return rho

    checks = 0
    for n, floor in enumerate(FLOORS[i], 1):
        for choices in combinations_with_replacement(range(1, 6), n):
            mass = (adjoint(ray) * derivative(choices, 0) * ray)[0] / (2 * factorial(n))
            if not mass.real > iv.mpf(floor):
                raise ArithmeticError((choices, mass, floor))
            checks += 1
    remainder = (iv.pi / 3) ** 5 / (2 * factorial(5))
    if not (
        remainder < iv.mpf("0.0053")
        and sum(map(iv.mpf, FLOORS[i])) - iv.mpf("0.0053") > iv.mpf(predict.SLOPE)
    ):
        raise ArithmeticError("slope")
    return dict(count=checks, floors=FLOORS[i], remainder=0.0053, slope=predict.SLOPE)


def check():
    old = iv.dps
    try:
        iv.dps = 35
        return [certificate(i, row) for i, row in enumerate(predict.angles())]
    finally:
        iv.dps = old
