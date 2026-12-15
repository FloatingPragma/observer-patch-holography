"""Read the unmodified relay arm separately on the C5 launches."""

import numpy as np
import sympy as sp

from . import guide_echo as e
from .test_guide_echo import records


def no_relay(k, n):
    j = e.lift(k)
    arm = j.copy()
    u = e.g.f.propagator(e.LAYERS, 5, n)
    if k == 2:
        arm = u @ j
    else:
        for t in range(5, n):
            for edge in e.LAYERS[t % 4]:
                arm = e.p.turn(arm, edge) / (1 + 1j)
    read = u.conj().T @ j.conj().T @ arm
    return np.einsum(
        "xij,aji->xa", np.stack([(np.eye(7) - j.conj().T @ j) @ read, read]), e.CARDS
    )


def finite(terms):
    # Exact affine evaluation at c=3/5 from Gaussian dyadics.
    return sp.Matrix(
        [(2 * e.exact(a) + 3 * e.exact(b)) / 5 for a, b in zip(*terms, strict=True)]
    )


def test_signs_and_material_control():
    for r in (e.D, e.B):
        m = e.rendezvous(5, r)
        for k in (2, 1):
            # Actual full colour words with both launch signs, relay left alone.
            plain = (
                sum(sign * records(k, 5, r, 0.6, sign * 0.8, 1) for sign in (1, -1))
                / 3.2
            )
            tags = e.trace(5, r, k)
            for n in (10, 13, 14) if r == e.D else (13, 14, 17):
                b = finite(no_relay(k, n))
                np.testing.assert_allclose(
                    np.array(b, dtype=complex).ravel(), plain[n - m], atol=2e-14, rtol=0
                )
                a = finite(tags[n - m])
                z = sp.expand_complex(a[0] / b[0])
                x, y = [sp.expand_complex((a[j] - z * b[j]) / b[0]) for j in (1, 2)]
                if k == 2:
                    expected = {
                        (e.D, 10): sp.I,
                        (e.D, 13): (1 + sp.I) / 2,
                        (e.D, 14): (17 - 6 * sp.I) / 25,
                        (e.B, 13): (1 + sp.I) / 2,
                        (e.B, 14): (1 + 7 * sp.I) / 25,
                        (e.B, 17): (28 - 3 * sp.I) / 61,
                    }
                    assert z == expected[r, n] and x == y == 0
                    u = e.g.f.propagator
                    assert (
                        abs(
                            complex(z) * u(e.LAYERS, 5, n)[e.C, e.C]
                            - u(e.LAYERS, m, n)[e.C, r] * u(e.LAYERS, 5, m)[r, e.C]
                        )
                        < 1e-14
                    )
                elif r == e.D and n == 10:
                    assert z == (528 + 18107 * sp.I) / 20498
                    assert sp.im(sp.conjugate(x) * y) == sp.Rational(1493350, 105042001)
                if r == e.D and n == 10:
                    assert abs(b[0]) / 7 > sp.Rational(17, 1000)
