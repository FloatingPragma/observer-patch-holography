"""Independent six-colour tests. All matrices use integer coordinates in Z[omega]."""

from itertools import combinations, permutations, product

import numpy as np
import sympy as sp


BASIS = list(product(range(3), repeat=3))
MEASURE = np.array(list(product(range(3), repeat=6)))
IDENTITY = np.eye(27, dtype=np.int64)
# Unnormalized odd vectors have squared norm 2. Each of six Fourier columns
# contributes a factor 1/sqrt(3). Use this denominator in every setting.
DEN = 2**3 * 3**6
ROOTS = np.array(((1, 0), (0, 1), (-1, -1)), dtype=np.int64)


def physical_amplitudes(chirp):
    """Columns of the three local odd encodings, then six physical colour reads."""
    x = np.array(BASIS)
    amplitude = np.zeros((729, 27, 2), dtype=np.int64)
    for directions in product((-1, 1), repeat=3):
        d = np.array(directions)
        word = np.stack(((x + d) % 3, (x - d) % 3), axis=2).reshape(27, 6)
        sign = np.prod(d)
        if chirp is None:
            rows = word @ (3 ** np.arange(5, -1, -1))
            amplitude[rows, np.arange(27), 0] += 27 * sign
        else:
            # Bra of the physical basis with column y and row u proportional
            # to omega**(u*y + chirp*u**2), applied separately to every tip.
            phase = -(MEASURE @ word.T + chirp * (word**2).sum(axis=1))
            amplitude += sign * ROOTS[phase % 3]
    return amplitude.transpose(2, 0, 1)


def compress(amplitude, weights):
    """V† diag(weights) V times DEN with omega² = -1-omega."""
    a, b = amplitude
    wa, wb = (weights[:, None] * v for v in (a, b))
    return a.T @ wa + b.T @ wb - b.T @ wa, a.T @ wb - b.T @ wa


def collisions():
    pairs = MEASURE.reshape(729, 3, 2)
    allowed = np.all(pairs[:, :, 0] != pairs[:, :, 1], axis=1)
    missing = 3 - pairs.sum(axis=2)
    weight = sum(
        (missing[:, i] == missing[:, j]).astype(int)
        for i, j in combinations(range(3), 2)
    )
    scores = []
    for h in (None, 0, 1, 2):
        amplitude = physical_amplitudes(h)
        assert not amplitude[:, ~allowed].any()
        r, t = compress(amplitude, np.ones(729, dtype=int))
        assert np.array_equal(r, DEN * IDENTITY) and not t.any()
        scores.append(compress(amplitude, weight))
    return scores


def exchange(i, j):
    return IDENTITY.reshape((3,) * 6).swapaxes(i, j).reshape(27, 27)


def sign_vector():
    v = np.zeros(27, dtype=int)
    for p in permutations(range(3)):
        v[BASIS.index(p)] = (-1) ** sum(i > j for i, j in combinations(p, 2))
    return v


def test_four_settings_operator_and_gap():
    real, omega = sum(np.array(collisions()))
    assert not omega.any() and not (real % DEN).any()
    c = real // DEN
    swap = sum(exchange(i, j) for i, j in combinations(range(3), 2))
    np.testing.assert_array_equal(c, 3 * IDENTITY + swap)
    # Six times the alternating projector and six times the symmetric projector.
    alt = np.outer(sign_vector(), sign_vector())
    sym = sum(
        IDENTITY.reshape((3,) * 6).transpose((*p, 3, 4, 5)).reshape(27, 27)
        for p in permutations(range(3))
    )
    assert not (sym @ alt).any()
    for projector, rank in ((alt, 1), (sym, 10), (6 * IDENTITY - alt - sym, 16)):
        assert projector.trace() == 6 * rank
        assert np.array_equal(projector @ projector, 6 * projector)
    # Exact identity C = 3(I - P_alt) + 3 P_sym.
    np.testing.assert_array_equal(2 * c, 6 * IDENTITY - alt + sym)


def test_two_settings_spectrum():
    real, omega = sum(np.array(collisions()[:2]))
    assert not omega.any() and not ((3 * real) % DEN).any()
    triple = 3 * real // DEN
    assert not (triple @ sign_vector()).any()
    x = sp.Symbol("x")
    expected = x * (x - 12) ** 4 * (x - 6) ** 12 * (x - 3) ** 8 * (x**2 - 18 * x + 54)
    assert sp.Matrix(triple).charpoly(x).as_expr() == sp.expand(expected)
    # The smallest nonzero eigenvalue of C2 is one, so C2 >= I - P_alt.
    # The alternating vector has largest squared Schmidt coefficient 1/3.
    for leg in range(3):
        view = sign_vector().reshape(3, 3, 3).swapaxes(0, leg).reshape(3, 9)
        np.testing.assert_array_equal(view @ view.T, 2 * np.eye(3, dtype=int))


def test_separable_certificates_and_tight_examples():
    scores = collisions()
    total = sum(k[0] for k in scores)
    two = sum(k[0] for k in scores[:2])
    # Partial transpose of a swap is a positive unnormalized Bell projector.
    # On a cut i | jk the leftover I + swap(j,k) is positive too.
    for i in range(3):
        for j in range(3):
            if j == i:
                continue
            bell = exchange(i, j).reshape((3,) * 6).swapaxes(i, i + 3).reshape(27, 27)
            assert np.array_equal(bell, bell.T) and np.array_equal(
                bell @ bell, 3 * bell
            )
        j, k = sorted({0, 1, 2} - {i})
        plus = IDENTITY + exchange(j, k)
        assert np.array_equal(plus @ plus, 2 * plus)
    for i, j, k in permutations(range(3)):
        prod = IDENTITY[BASIS.index((i, j, k))]
        bisep = prod - IDENTITY[BASIS.index((i, k, j))]
        # The antisymmetric two-leg factor is independent of the first leg.
        assert bisep @ total @ bisep == 2 * DEN * (bisep @ bisep)
        assert 3 * (bisep @ two @ bisep) == 2 * DEN * (bisep @ bisep)
        assert prod @ total @ prod == 3 * DEN
        assert prod @ two @ prod == DEN
        assert (bisep @ sign_vector()) ** 2 * 3 == 6 * (bisep @ bisep)


def test_one_contact_uncertainty():
    """Reconstruct the encoded Z and F projectors from six-colour counts."""
    missing = 3 - MEASURE[:, 0] - MEASURE[:, 1]
    frames = []
    for h in (None, 0):
        amplitude = physical_amplitudes(h)
        entries = []
        for label in range(3):
            r, t = compress(amplitude, (missing == label).astype(int))
            # Hold the two other inputs fixed and sum out their outcomes.
            real, omega = r[::9, ::9], t[::9, ::9]
            assert np.array_equal(r, np.kron(real, np.eye(9, dtype=int)))
            assert np.array_equal(t, np.kron(omega, np.eye(9, dtype=int)))
            assert np.array_equal(omega.T, -omega)
            assert np.array_equal(real.T, real - omega)
            entries.append((real, omega))
        frames.append(entries)
    # Hilbert-Schmidt products: two orthogonal traceless diagonal subspaces.
    # Bessel applied to rho-I/3 gives sum of both collision probabilities
    # <= Tr(rho²)+1/3 <= 4/3. For three independent outputs the two
    # squared lengths of the summed probability vectors are each >= 3.
    for h, k in product(range(2), repeat=2):
        for i, j in product(range(3), repeat=2):
            a, b = frames[h][i]
            c, d = frames[k][j]
            assert np.trace(a @ d + b @ c - b @ d) == 0
            want = DEN**2 * (i == j) if h == k else DEN**2 // 3
            assert np.trace(a @ c - b @ d) == want
