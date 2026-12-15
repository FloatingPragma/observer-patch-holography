"""Exact checks for two scalar responses on the same six kinetic coordinates."""

import sympy as sp

g = sp.sqrt(2) / 2
eye = sp.eye(6)
flip = eye[:, ::-1]
x, y, z = sp.symbols("x y z", real=True)
chain = sp.diag(x, y, z, z, y, x)
for i in range(5):
    chain[i, i + 1] = chain[i + 1, i] = g
native = chain.subs({x: g, y: 0, z: 0})


def test_kinetic_normalization():
    c, r, s, k, h, mu, nu, N = sp.symbols("c r s k h mu nu N", positive=True)
    # Arbitrary constant action multiplier. r,s are the square roots of
    # unscaled site kinetic coefficients. k and h denote local stiffnesses.
    assert sp.simplify(c * h / (sp.sqrt(c) * r * sp.sqrt(c) * s) - h / (r * s)) == 0

    def diagonal(scale, mass):
        return scale * (k + r**2 * N**2 * mass**2) / (sp.sqrt(scale) * r) ** 2

    assert sp.expand(diagonal(c, mu) - diagonal(1, nu)) == (mu**2 * N**2 - nu**2 * N**2)


def test_roots_and_anticommutator():
    # Imaginary parts for fourth roots rotated by -beta.
    a, b = sp.symbols("a b", real=True)
    parts = (-b, a, b, -a)
    disc = sp.prod(u - v for i, u in enumerate(parts) for v in parts[i + 1 :])
    assert sp.simplify(disc**2 - 16 * a**2 * b**2 * (a**2 - b**2) ** 4) == 0
    # Noncommutative expansion uses only R²=S²=I.
    r, s = sp.symbols("R S", commutative=False)
    d, t = r - s, r + s
    assert sp.expand(d * t + t * d).subs({r**2: 1, s**2: 1}) == 0
    assert sp.expand(d * d + t * t).subs({r**2: 1, s**2: 1}) == 4


def test_reflection_blocks():
    assert chain * flip == flip * chain
    spectra = []
    for sign in (1, -1):
        basis = g * (eye + sign * flip)[:, :3]
        half = sp.Matrix([[x, g, 0], [g, y, g], [0, g, z + sign * g]])
        assert (basis.T * basis) == sp.eye(3)
        assert (chain * basis - basis * half).expand().is_zero_matrix
        spectra.append(half)
    assert sp.trace(flip * chain) == 2 * g
    assert sp.expand(sp.trace(flip * chain**2) - 4 * g * z) == 0
    u, v, w = sp.symbols("u v w", positive=True)
    t = sp.Symbol("lambda")
    expected = sp.prod(t - g * root for root in [2, sp.sqrt(3), 1, 0, -1, -sp.sqrt(3)])
    assert (native.charpoly(t).as_expr() - expected).expand() == 0
    signs = [1, -1] * 3
    assert sum(t * e**2 for t, e in zip(signs, [u, v, w, -w, -v, -u], strict=True)) == 0
    assert sum(t * e for t, e in zip(signs, [u, v, 0, -v, -u, -w], strict=True)) == w
    plus = spectra[0]
    assert sp.trace(plus) == x + y + z + g
    assert (
        sp.simplify(plus.det() - y * (x * (z + g) + g**2) + g**2 * sp.trace(plus)) == 0
    )
    # Positive entries of a definite subtracted diagonal would make both
    # terms on the right positive when x+y+z+g=0.
    assert (
        sp.expand(x * (z + g) + g**2 - ((g - x) * (-z) - g * y) - g * sp.trace(plus))
        == 0
    )


def test_signed_wait_control():
    # A acts on 12,34. B acts on 01,23,45. Change the two A waits only.
    b = eye.extract([1, 0, 3, 2, 5, 4], range(6))
    for end in (1, -1):
        a = eye.extract([0, 2, 1, 4, 3, 5], range(6))
        a[0, 0] = a[5, 5] = end
        first, second = [(1 - sp.I) * (eye + sp.I * t) / 2 for t in (a, b)]
        for layer in (first, second):
            assert (layer.H * layer - eye).expand().is_zero_matrix
            assert (layer**4 - eye).expand().is_zero_matrix
        m = g * ((1 - sp.I) * first + (1 + sp.I) * second.H)
        assert (
            (m - native + (1 - end) * g * sp.diag(1, 0, 0, 0, 0, 1))
            .expand()
            .is_zero_matrix
        )
