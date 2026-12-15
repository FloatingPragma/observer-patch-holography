"""Exact signed and positive shortest windows for time-independent readings."""

from itertools import permutations

from flint import nmod_mat, fmpz_poly
import numpy as np
from . import steady_source as s, steady_window as win


def vanishes(poly, probes):
    # Horner at Ad_F, clearing 32 at each step.
    z = probes * int(poly[poly.degree()])
    for t in range(1, poly.degree() + 1):
        z = win.cycle(z) + probes * (int(poly[poly.degree() - t]) << (5 * t))
    # A coefficient in S6 need not vanish on its own. Sum all coefficients
    # acting alike on each input letter string to test the actual operator.
    inverse = np.argsort(win.GROUP, axis=1)
    for j in range(7):
        for k in range(7 - j):
            word = np.array([0] * j + [1] * k + [2] * (6 - j - k))
            # Vary the arrangements, with the other colour namings equivalent.
            if j < k or k < 6 - j - k:
                continue
            for x in set(permutations(word)):
                row = s.index(np.array(x)[inverse])
                bins = np.zeros((729, *z.shape[:1], z.shape[-1]), dtype=object)
                np.add.at(bins, row, z.transpose(1, 0, 2))
                assert not np.any(bins)


def test_exact_endpoint_windows():
    odd, full = s.filters()
    assert odd.degree() == 126 and full.degree() == 240
    assert full(-1) != 0 and min(full) > 0 and full(1) > 0
    one, mean, positive = win.windows()
    assert sum(abs(int(x)) for x in mean) < 165 * int(mean(1))
    assert sum(abs(int(x)) for x in mean) > 164 * int(mean(1))
    assert positive % mean == 0 and min(positive) > 0

    # Joint probes on 12, 34, 01, 23 and 45 at their own turns.
    m = win.probes()
    vanish = fmpz_poly([-1, 1])
    vanishes(mean * vanish, m[:, :, :4])
    vanishes(one * vanish, m[:, :, 4:])


def test_minimum_lags():
    # Full 222 block, simultaneous coefficients reduced into the field.
    # Here i is represented by 256. Every input entry has denominator dividing 32.
    prime = 65537
    w = s.WORDS
    w = w[((w == 0).sum(1) == 2) & ((w == 1).sum(1) == 2)]
    f, meas = s.active(w)

    def encode(x):
        a = x * 32
        assert np.array_equal(np.rint(a), a)
        return (
            np.rint(a.real + 256 * a.imag).astype(np.int64) * pow(32, -1, prime) % prime
        )

    u = encode(f)
    inv = encode(f.conj().T)
    np.testing.assert_array_equal(inv @ u % prime, np.eye(len(w)))
    q = encode(meas[5])
    reverse = np.searchsorted(s.index(w), s.index(w[:, ::-1]))
    ids = np.random.default_rng(123).choice(q.size, 300, replace=False)
    one = []
    mean = []
    for _ in range(213):
        one.append(q.ravel()[ids])
        mean.append((q + q[reverse][:, reverse]).ravel()[ids] % prime)
        q = inv @ q @ u % prime
    assert nmod_mat(np.asarray(one).tolist(), prime).rank() == 213
    assert nmod_mat(np.asarray(mean).tolist(), prime).rank() == 107
