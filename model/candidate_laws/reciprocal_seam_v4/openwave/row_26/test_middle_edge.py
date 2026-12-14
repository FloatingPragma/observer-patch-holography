"""Middle triple on a live five-holder path. Exact dyadic checks."""

import numpy as np
from sympy import I, Matrix

from . import live_source as src


def operators(dim):
    ident = np.eye(dim)
    if dim == 5:
        p = [np.outer(d, d) / 2 for d in np.diff(ident, axis=0)]
    else:
        p = [(ident - src.o.swaps(3)(j, j + 1)) / 2 for j in range(4)]
    v = [ident - (1 + 1j) * x for x in p]
    a = v[0] @ v[2]
    b = v[1] @ v[3]
    f = b @ a
    m = 3 * p[2] + 2 * p[1] + 2 * v[2].conj().T @ p[1] @ v[2]
    stops = [
        b @ p[1] @ b.conj().T,
        p[0],
        p[2],
        a.conj().T @ p[1] @ a,
        f.conj().T @ p[0] @ f,
    ]
    return p, a, f, m, stops


def test_middle_signed_and_single_complement():
    p, _, _, m, stops = operators(243)
    assert np.array_equal(stops[0], p[1])
    assert np.array_equal(
        m, sum(w * x for w, x in zip((2, -1, 3, 1, 2), stops, strict=True))
    )
    eye = np.eye(243)
    repeat = [(3 * eye - x) / 4 for x in stops]
    nine_pool = (
        2 * repeat[0] + eye - repeat[1] + 3 * repeat[2] + repeat[3] + 2 * repeat[4]
    )
    assert np.array_equal(4 * nine_pool, 25 * eye - m)
    # The same ordinary colour comparison works on either side of a visit.
    for right in (False, True):
        assert (
            np.max(
                abs(4 * src.repeat_effect(right) + src.o.patch.a.ODD - 3 * np.eye(9))
            )
            < 1e-13
        )


def test_stationary_repeat_control():
    p, _, f, m, (_, outer, inner, following, _) = operators(243)
    # The residual is a sweep difference, including on the repeated phase.
    gap = 2 * (p[0] - p[1])
    score = outer + 3 * inner + 3 * following
    assert np.array_equal(m - score, f.conj().T @ gap @ f - gap)
    assert (m != score).any()
    states, _ = src.inputs()
    rho = states["second_harmonic"]
    x, y = [np.trace(rho @ op).real for op in (outer, inner)]
    assert abs(x - y) > 0.01
    assert abs(np.trace(rho @ score) - (x + 6 * y)) < 1e-12


def test_any_active_time_and_two_preparations():
    p, a, f, m, stops = operators(5)
    z = f + f @ f
    h = (z + z.conj().T) / 2
    e = np.diag([1, 0, 0, 0, 1])
    eye = np.eye(5)
    assert np.array_equal(f.conj().T @ h @ f, h)
    for j, op in enumerate(p):
        lifted = a.conj().T @ op @ a if j % 2 else op
        assert np.trace(lifted) == 1
        assert np.trace(h @ lifted) == (-0.5 if j in (0, 3) else -0.125)
    cert = 24 * h + 10 * eye + 288 * e
    assert np.array_equal(cert, cert.round()) and np.array_equal(cert, cert.conj().T)
    mat = Matrix(cert.real.astype(int)) + I * Matrix(cert.imag.astype(int))
    assert [mat[:j, :j].det() for j in range(1, 6)] == [316, 4444, 47164, 85429, 791362]
    assert np.trace(h @ m) == -1.25 and np.trace(e @ m) == 0 and np.trace(m) == 7
    plus = 32 * h + 69 * eye + 1728 * e
    assert np.trace(plus) == 3873
    assert np.array_equal(plus, plus.conj().T)
    # Minus numerator times 5 avoids fractions from the symmetric ray.
    minus5 = 320 * eye + 3553 * np.ones((5, 5))
    assert np.trace(minus5) == 5 * 3873
    assert [np.trace(x @ plus) for x in stops + [m]] == [65, 917, 65, 497, 269, 443]
    assert [np.trace(x @ minus5) for x in stops + [m]] == [320] * 5 + [2240]
