"""A finite bound and two checks of the nonlocal, two-polarization clock comparison."""
from cmath import exp
from fractions import Fraction as F
from itertools import product
from math import cos, pi, sin, sqrt


def bound():
    # f=pi/4+(cos x+cos y+cos z)/8. Use eta<1/4, Lambda=1 and R=32.
    a = F(3, 128)
    d = F(5, 4)**4 + a
    gap = 2*a/3 - d/32**2
    assert d == F(631, 256) and gap > 0
    upper = F(6, 16)*gap**2  # d^(3/4)>1
    # ell=(0,1,0), k=(1,-1,0). Bounds on sqrt(2), J0 and J1.
    assert F(7, 5)**2 < 2 < F(3, 2)**2
    h = F(1, 16)
    lower = (F(2, 5)**2 / 6) * (1-h*h)**4 * (h-h**3/2)**2
    assert lower > upper > 0
    print(f"Per polarization, one coefficient squared > {float(lower):.8g}, "
          f"band lower bound < {float(upper):.8g}")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def unit(k):
    return tuple(z/sqrt(dot(k, k)) for z in k)


def cross(a, b):
    return tuple(a[j-2]*b[j-1] - a[j-1]*b[j-2] for j in range(3))


def frame(k):
    # The sign of the first nonzero coordinate fixes the same axes at -k.
    sign = next(1 if x > 0 else -1 for x in k if x)
    u = unit(tuple(x*sign for x in k))
    j = min(range(3), key=lambda i: abs(u[i]))
    w = unit(cross(u, tuple(int(i == j) for i in range(3))))
    v = cross(w, u)
    indices = tuple(product(range(3), repeat=2))
    plus = tuple((v[i]*v[j] - w[i]*w[j])/sqrt(2) for i, j in indices)
    other = tuple((v[i]*w[j] + w[i]*v[j])/sqrt(2) for i, j in indices)
    for e in (plus, other):
        assert abs(dot(e, e)-1) < 1e-14 and abs(sum(e[::4])) < 1e-14
        assert all(abs(dot(row, u)) < 1e-14 for row in (e[:3], e[3:6], e[6:]))
    assert abs(dot(plus, other)) < 1e-14
    return plus, other


def recover(tilt, n=16):
    # Real tidal readings from a finite sum of waves plus their conjugates.
    modes = {
        (1, 0, 0): (0, 1),
        (0, 1, 1): (0.3+0.1j, -0.4j),
        (-1, 1, 0): (0.25j, 0.25),
        (0, -1, -1): (0.5, -0.2),
        (1, 1, 1): (0, 0),
    }
    inputs = []
    for k, a in modes.items():
        e, b = frame(k)
        assert (e, b) == frame(tuple(-i for i in k))
        tidal = tuple(dot(k, k)*(a[0]*x + a[1]*y)/2 for x, y in zip(e, b, strict=True))
        inputs.append((k, sqrt(dot(k, k)), tidal))
    projections = [(j, e, value) for j, (k, a) in enumerate(modes.items())
                   for e, value in zip(frame(k), a, strict=True)]
    hit = [0j]*len(projections)
    wrong = [0j]*len(projections)
    for X in product([i*2*pi/n for i in range(n)], repeat=3):
        f = pi/4 + tilt*sum(map(cos, X))
        grad = tuple(-tilt*sin(x) for x in X)
        e, normal, flat = [0.0]*9, [0.0]*9, [0.0]*9
        factors = []
        for k, length, tensor in inputs:
            wave = exp(1j*(dot(k, X)-length*f))
            rate = length - dot(k, grad)
            factors.append((wave.conjugate(), rate, length))
            for i, z in enumerate(tensor):
                w = wave*z
                e[i] += 2*w.real
                normal[i] += 2*rate*w.imag
                flat[i] += 2*length*w.imag
        for i, (j, axis, _) in enumerate(projections):
            phase, rate, length = factors[j]
            factor = 1j*phase/(length**3*n**3)
            hit[i] += factor*(dot(axis, normal)-1j*rate*dot(axis, e))
            wrong[i] += factor*(dot(axis, flat)-1j*length*dot(axis, e))
    diff = max(abs(hit[i]-a) for i, (_, _, a) in enumerate(projections))
    control = max(abs(wrong[i]-a) for i, (_, _, a) in enumerate(projections))
    assert diff < 1e-10
    if tilt:
        assert control > 0.01
    else:
        assert control < 1e-10
    print(f"Tilt {tilt}, amplitude error {diff:.3g}, ignoring tilt {control:.6g}")


def check():
    bound()
    assert abs(abs(dot(frame((1, 0, 0))[1], frame((0, 1, 1))[0]))-0.5) < 1e-14
    recover(0.0)
    recover(0.125)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
