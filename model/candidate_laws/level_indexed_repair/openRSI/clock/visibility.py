"""Synthetic unread-clock scans for VISIBILITY.md. Run python3 -IBS visibility.py."""

from cmath import exp
from fractions import Fraction as F
from math import pi, prod, sin, sqrt

ROOT = exp(2j * pi / 25)
Z = [s * sqrt((35 + k * 2 * sqrt(70)) / 63)
     for s, k in [(-1, 1), (-1, -1)]] + [0.0]
Z += [-z for z in reversed(Z[0:2])]


def close(a, b):
    assert abs(a - b) < 2e-12, (a, b)


def quadrature():
    # A conjugate pair of squared roots has values (35 +/- 2 sqrt(70))/63.
    # Compute normalized moments exactly in Q[sqrt(70)].
    a, b = F(1), F(0)
    for k in range(5):
        moment = (F(64, 225) if k == 0 else F(0)) + (322*a - 13*70*b) / 450
        assert moment == F(1, 2*k + 1)
        a, b = (35*a + 140*b)/63, (35*b + 2*a)/63
    for j, z in enumerate(Z):
        close(z * (63*z**4 - 70*z**2 + 15), 0)
        deriv = (315*z**4 - 210*z**2 + 15) / 8
        w = 1 / ((1 - z*z) * deriv**2)
        close(w, F(64, 225) if not z else (322 + (13 if j in (1, 3) else -13)*sqrt(70))/1800)
        for m in range(1, 5):
            close(sum(ROOT**((j + 5*k)*m) for k in range(5)), 0)


def axis(d, i):
    return tuple(int(j == i) for j in range(d))


def prepare(p, q, z, phase):
    return tuple(sqrt((1 + z)/2)*u + phase*sqrt((1 - z)/2)*v
                 for u, v in zip(p, q))


def squared(m, psi):
    amp = sum(x.conjugate() * a * y
              for x, row in zip(psi, m) for a, y in zip(row, psi))
    return abs(amp)**2


def residual(matrices, psi):
    a, b, w = (squared(m, psi) for m in matrices)
    return a - b*w


def scan(matrices, p, q):
    return [[residual(matrices, prepare(p, q, z, ROOT**(j + 5*k)))
             for k in range(5)] for j, z in enumerate(Z)]


def reconstruct(grid, z, phase):
    # On each ring recover azimuthal orders -2,...,2. Remove transverse
    # powers before interpolating ordinary polynomials of degree at most four.
    out = 0j
    for j, t in enumerate(Z):
        lagrange = prod((z - u)/(t - u) for u in Z if u != t)
        for m in range(-2, 3):
            coeff = sum(val * ROOT**(-m*(j + 5*k))
                        for k, val in enumerate(grid[j])) / 5
            out += lagrange * phase**m * ((1 - z*z)/(1 - t*t))**(abs(m)/2) * coeff
    return out


def max_abs(grid):
    return max(abs(x) for row in grid for x in row)


def check_extension():
    a = ((.15 + .04j, -.21j, .12), (.13j, -.17, .08j), (.09j, .06, .2))
    b = ((.12, .04, .18j), (.09j, .23, .14), (.14, -.06, .16j))
    u = ((1, 0, 0), (0, -1, 0), (0, 0, ROOT**6))
    for matrix in (a, b):
        assert sum(abs(v)**2 for row in matrix for v in row) < 1
    i, j, k = [axis(3, index) for index in range(3)]
    for p, q in [(i, k), (prepare(i, j, 0, 1j), k)]:
        # The second plane compresses U to a rank-one matrix.
        grid = scan((a, b, u), p, q)
        for z in (-1, -.63, 0, .12, .71, 1):
            for phi in (.42, 2.38, 3.75):
                phase = exp(1j * phi)
                val = residual((a, b, u), prepare(p, q, z, phase))
                close(reconstruct(grid, z, phase), val)
                assert abs(val) <= 5 * max_abs(grid)


def controls():
    i, j, k = [axis(3, index) for index in range(3)]
    u = ((1, 0, 0), (0, 1, 0), (0, 0, -1))
    r, delta = .5, .25
    for tau in (1, 1j):
        # A=rU+i delta H and B=rI+i delta H for H=X or Y on the equal pair.
        def matrix(last):
            return ((r, delta*1j*tau.conjugate(), 0),
                    (delta*1j*tau, r, 0), (0, 0, last))
        mats = (matrix(-r), matrix(r), u)
        for p, q in ((i, j), (i, k), (j, k)):
            close(max_abs(scan(mats, p, q)), 0)
        opposite = prepare(i, j, 0, tau*1j)
        close(max_abs(scan(mats, opposite, k)), 0)
        extra = scan(mats, prepare(i, j, 0, tau), k)
        close(extra[2][0], delta**2 / 4)
    # Conditioning and amplitude obstructions in a qubit.
    c = (1+1j) / sqrt(2)
    m = ((c, 0), (0, c.conjugate()))
    theta = .31
    v = ((exp(1j*theta), 0), (0, exp(-1j*theta)))
    p, q = axis(2, 0), axis(2, 1)
    close(max_abs(scan((m, m, v), p, q)), sin(theta)**2/2)
    a = ((r, 1j*delta), (1j*delta, -r))
    b = ((r, 0), (0, r))
    z = ((1, 0), (0, -1))
    close(residual((a, b, z), prepare(p, q, 0, 1)), delta**2)


def forecast():
    assert {(j+5*k) % 25 for j in range(5) for k in range(5)} == set(range(25))
    for n in range(1, 25):
        close(sum(ROOT**(index*n) for index in range(25))/25, 0)
    for a in range(25):
        for b in range(a + 1, 25):
            u = ((ROOT**a, 0), (0, ROOT**b))
            for j, z in enumerate(Z):
                for k in range(5):
                    psi = prepare((1, 0), (0, 1), z, ROOT**(j + 5*k))
                    close(squared(u, psi), 1 - (1-z*z)*sin(pi*(a-b)/25)**2)
    reserved = abs((1 + ROOT**12)/2)**2
    close(reserved, sin(pi/50)**2)
    return reserved


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    quadrature()
    check_extension()
    controls()
    value = forecast()
    print("Synthetic visibility checks passed. Balanced 0,12 squared ratio", value)
