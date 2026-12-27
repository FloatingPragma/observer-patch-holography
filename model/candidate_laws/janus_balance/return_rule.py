"""What a sequence of signed questions would predict, in six contrast coordinates."""

from .menu import dot
from .sign_channel import compile_reply, draw
from .steering_prediction import PORTS, axial, product_mean


def inner(v, w):
    return sum(x*y for x, y in zip(v, w, strict=True))/2


M = tuple(axial(a)[0] for a in PORTS)
D = inner(M, M)
T = tuple(tuple(product_mean(a, b) for b in PORTS) for a in PORTS)


def port(b):
    return tuple(dot(a, b) for a in PORTS)


def update(v, sign):
    """Use the conditional reply again, reversing the next question on a minus."""
    scale = 1+sign*inner(M, v)
    return tuple((inner(row, v)+sign*m)/scale for row, m in zip(T, M, strict=True))


def advance(x, sign):
    return (x+sign*D)/(1+sign*x)


def after(b, count):
    """Cancel every opposite pair before answering a new question."""
    v = port(b)
    for _ in range(abs(count)):
        v = update(v, 1 if count > 0 else -1)
    return v


def next_sign(b, count, rng):
    x = inner(M, after(b, count))
    return draw(compile_reply((1+x)/2, limit=2), rng)


def endpoint(b, count, question, rng):
    """A proposed fresh native question after the recorded sequence."""
    y = inner(port(question), after(b, count))
    return draw(compile_reply((1+y)/2), rng)
