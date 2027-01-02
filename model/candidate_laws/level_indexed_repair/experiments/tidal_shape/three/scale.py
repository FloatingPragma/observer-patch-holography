"""Recover the missing scale derivative from two free directions, with exact controls."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

F = run_path(str(Path(__file__).with_name("form.py")))
pair, diff = F["bilinear"], F["diff"]
ETA = (1, 0, 0, 0, -1, 0, 0, -1, 0, -1)
O = (1, 0, 0, 0)
ZERO = (0, 0, 0, 0)


def scale(k, v):
    return tuple(k * a for a in v)


def projection(form, gradient, u):
    return diff(gradient, scale(pair(form, gradient, u), u))


def recover(form, u, a, v, b):
    """Accelerations use the representative form's own connection and arc length."""
    for x, y in ((u, a), (v, b)):
        assert pair(form, x, x) == 1 and pair(form, y, x) == 0
    c = pair(form, u, v)
    if c <= 1:
        raise ValueError("Require two distinct future directions")
    derivative = -Q(pair(form, b, u) + c * pair(form, a, v), c*c - 1)
    g = diff(a, scale(-derivative, u))
    if projection(form, g, v) != b:
        raise ValueError("Incompatible transverse reading")
    return g


def changing_scale():
    """Exact trajectories in t^2 times the Minkowski metric, t positive."""
    # At t=(1-z^2)/(2z) the constant spatial momentum 1 gives
    # sqrt(1+1/t^2) = (1+z^2)/(1-z^2). O remains at fixed x.
    for z in (Q(1, 2), Q(1, 3), Q(1, 5), Q(1, 9)):
        t, w = (1-z*z)/(2*z), (1+z*z)/(1-z*z)
        u = (w, 1/t, 0, 0)
        # Differentiate u along its own Minkowski unit tangent.
        a = (-1/t**3, -w/t**2, 0, 0)
        g = recover(ETA, O, ZERO, u, a)
        assert g == (1/t, 0, 0, 0)
        # Reserve a different free path at each comparison point.
        p = -Q(3, 4) * t
        v = (Q(5, 4), p/t, 0, 0)
        assert projection(ETA, g, v) == (-p*p/t**3, -p*v[0]/t**2, 0, 0)


def check():
    changing_scale()
    u = (Q(5, 4), Q(3, 4), 0, 0)
    v = (Q(13, 12), 0, -Q(5, 12), 0)
    for x in product((-1, 0, 1), repeat=4):
        a, b = projection(ETA, x, u), projection(ETA, x, v)
        assert recover(ETA, u, a, v, b) == x
        # A nonconstant choice of representative, exp(2 lambda) times ETA.
        # At this point exp(lambda)=k and d lambda has raised components l.
        k, l = Q(7, 3), (2, -3, 1, 4)
        g = recover(scale(k*k, ETA), scale(1/k, u),
                    scale(1/k**2, diff(a, projection(ETA, l, u))),
                    scale(1/k, v), scale(1/k**2, diff(b, projection(ETA, l, v))))
        assert scale(k*k, g) == diff(x, l)
    for w, b in ((u, ZERO), (v, (0, 0, 0, 1))):
        try:
            recover(ETA, u, ZERO, w, b)
        except ValueError:
            continue
        raise AssertionError("Undetected singular or inconsistent comparison")
    # Local forces generated from the one-form x dt pass every pointwise
    # projection test. The opposite edges of a unit square differ by one.
    integral = 0
    for x, dt in ((0, 1), (1, -1)):
        z = (x, 0, 0, 0)
        g = recover(ETA, O, ZERO, u, projection(ETA, z, u))
        integral += dt * pair(ETA, O, g)
    assert integral == -1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
