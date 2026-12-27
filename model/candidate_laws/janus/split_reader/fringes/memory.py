"""An attainable limit for reading the five azimuths before a repeated question."""

from math import acos, atan2, cos, pi, sin, sqrt

G = 1/sqrt(5)


def best_guess(error):
    """Maximum uniform success among qubit instruments at this mean repeat error budget."""
    if not 0 <= error <= 1:
        raise ValueError("Expected a probability")
    if error >= 1/5:
        return (1 + 2*G)/5
    c = (3 - 5*error - sqrt(1 + 20*error - 25*error**2))/2
    return (1 + 2*G*sqrt(1 - c*c))/5


def boundary(c):
    """Guess probability and repeat fidelity with c = cos(alpha + beta)."""
    if not 0 <= c <= 1:
        raise ValueError("Expected the low-disturbance branch")
    return (1 + 2*G*sqrt(1-c*c))/5, .5 + c/5 + sqrt(9 + 4*c - 4*c*c)/10


def instrument(c):
    """Return one Kraus matrix per guess in the basis pointing into the chosen ring."""
    if not 0 <= c <= 1:
        raise ValueError("Expected the low-disturbance branch")
    gamma = acos(c)
    delta = -atan2(G*sin(gamma), G**2*c + 2/5)
    alpha, beta = (gamma+delta)/2, (gamma-delta)/2
    for j in range(5):
        phase = complex(cos(2*pi*j/5), sin(2*pi*j/5))
        yield ((G*cos(alpha), G*sin(beta)*phase.conjugate()),
               (G*sin(alpha)*phase, G*cos(beta)))
