"""An axis constraint from sharp response comparisons on Janus Balance."""

from functools import cache
from itertools import combinations, product
from math import acos, atanh, sqrt, tanh

from ..janus import network
from . import clock, menu, six
from .exact import Q, ROOT

G = ROOT/5
FACES = tuple(t for t in combinations(network.ports, 3)
              if all(network.side(i, j) == 1 for i, j in combinations(t, 2)))


def number(x):
    return float(x.a)+sqrt(5)*float(x.b)


def step(s):
    return acos(2*(2*s-1)**2-1)/(2*atanh(sqrt(s)))


def required(cosine, s):
    return tanh(acos(number(cosine))/(2*step(s)))


def representative(word):
    # Half turns forget the sign of their axes. Rotate the port names.
    def turn(t):
        return tuple(min(t[v], network.opp[t[v]]) for v in word)
    return min(turn(t) for t in network.frames.turns)


def representatives(size):
    return sorted({representative(w) for w in product(menu.AXES, repeat=size)
                   if all(i != j for i, j in zip(w, w[1:]))})


@cache
def geometry(word):
    """Infer the principal cosine and the outer product of axial projections."""
    ports = network.ports
    c = (sum(six.contrast(v, v, word) for v in menu.AXES)-2)/4
    if c == 1:
        return c, None

    def axial(i, j):
        x = six.contrast(i, j, word)+six.contrast(j, i, word)
        return (x-2*c*menu.dot(i, j))/(2*(1-c))

    return c, tuple(tuple(axial(i, j) for j in ports) for i in ports)


@cache
def limit(word):
    c, axis = geometry(word)
    if axis is None:
        raise ValueError("No rotating mode")

    def support(face):
        return sum(axis[i][j] for i, j in product(face, repeat=2))

    face = max(FACES, key=support)
    length = support(face)
    radius2 = (1+2*G)*(1+2*G)/length
    target = tuple((1+2*G)*sum(row[i] for i in face)/length for row in axis)
    weights = tuple((target[i]-G)/(1-G) for i in face)
    return c, radius2, face, weights, target


if __name__ == "__main__":
    s = number((1+G)/2)
    for word in (*representatives(2), *representatives(3), clock.WORDS[1]):
        c, r2, face, weights, _ = limit(word)
        print(word, c.coefficients(), r2.coefficients(), face,
              [w.coefficients() for w in weights], sqrt(number(r2)), required(c, s))
