"""Exact five-site obstruction and replay of a six-holder detector."""

from fractions import Fraction
from itertools import combinations, permutations
import json

from flint import nmod_mat
import numpy as np

from . import singlet_modes as s

n = s.n


def test_five_holders_never_suffice_for_a_conserved_slope():
    # The reduction sends i to 10. Each witness is a signed conjugation
    # sum on three disjoint triples and annihilates every term on <=5 sites.
    p = 101
    a, b = n.sweep()
    f = (a + 10 * b) % p
    powers = [n.EYE]
    for _ in range(41):
        powers.append((powers[-1] @ f) % p)
    assert nmod_mat([u[:, 0].tolist() for u in powers], p).rank() == 42
    rng = np.random.default_rng(440)
    witnesses = []
    for _ in range(52):
        labels = rng.permutation(list(n.LABELS))
        z = rng.integers(0, p, (42, 42), dtype=np.int64)
        for k in range(0, 9, 3):
            # All six terms, via the three cosets of the first two letters.
            i, j, h = labels[k : k + 3]
            x, y, t = (n.swap(e) for e in (i + j, i + h, j + h))
            z = z - x @ z @ x
            z = (z - y @ z @ y - t @ z @ t) % p
        witnesses.append(z)
    # Pair by ordinary trace even in nonorthogonal determinant coordinates.
    m = (
        np.array(witnesses).transpose(0, 2, 1).reshape(52, -1)
        @ np.array(powers).reshape(42, -1).T
    )
    assert not np.any(m[:, 0] % p)
    assert nmod_mat((m % p).tolist(), p).rank() == 41
    # Even seven fixed sites must leave one pair untouched. The first
    # five columns already imply only a scalar commutes with that swap.
    powers = np.array(powers)
    for i, j in combinations(n.LABELS, 2):
        x = n.swap(i + j)
        comm = (powers @ x - x @ powers)[:, :, :5].reshape(42, -1)
        assert nmod_mat((comm % p).tolist(), p).rank() == 41


def test_scores_and_controls():
    saved = json.loads(s.OUT.read_bytes())
    rec = s.report()
    assert saved == json.loads(json.dumps(rec, default=str))
    f = sum(z * w for z, w in zip(n.sweep(), (1, 1j), strict=True)) / 16
    w = n.basis()[0]
    change = np.linalg.cholesky(w.T @ w).T
    f = change @ f @ np.linalg.inv(change)
    cosines = []
    for k in s.LAGS:
        u = np.linalg.matrix_power(f, k)
        c = (u + u.conj().T) / 2
        np.testing.assert_allclose(f.conj().T @ c @ f, c, rtol=0, atol=1e-12)
        np.testing.assert_allclose(
            np.eye(42) - c,
            (np.eye(42) - u).conj().T @ (np.eye(42) - u) / 2,
            rtol=0,
            atol=1e-12,
        )
        cosines.append(c)
    for line, c in zip(rec["defect_slopes"], cosines, strict=True):
        rescored = [
            np.trace((np.eye(42) - c) @ (v - v.trace() * np.eye(42) / 42)) / 42
            for v in cosines
        ]
        np.testing.assert_allclose(rescored, list(map(float, line)), atol=1e-12, rtol=0)
    assert rec["determinant"] > Fraction(1, 5)
    # Dropping the unchanged-sweep assumption can break conservation.
    e = change @ n.swap("DG") @ np.linalg.inv(change)
    assert np.linalg.norm(e @ cosines[0] - cosines[0] @ e) > 1


def test_explicit_six_holder_readout():
    # Hide G,H,I. An ordinary matrix on A..F measures the twirled operator.
    w, words, *_ = n.basis()
    v, change = np.linalg.qr(w)
    amp = np.zeros((27, 729, 42))
    amp[words[:, 6:] @ [9, 3, 1], words[:, :6] @ (3 ** np.arange(5, -1, -1))] = v
    flat = amp.transpose(1, 0, 2).reshape(729, -1)
    vals, u = np.linalg.eigh(flat @ flat.T)
    live = vals > 0.05
    np.testing.assert_allclose(
        vals[live], np.repeat([0.1, 0.25, 1], [50, 128, 5]), atol=1e-12, rtol=0
    )
    inv = (u[:, live] / vals[live]) @ u[:, live].T
    x = change @ n.swap("GH") @ np.linalg.inv(change)
    y = change @ n.swap("GI") @ np.linalg.inv(change)
    for k in s.LAGS:
        a, b, d = s.meter(k)
        lift = (np.array(a.tolist(), float) + 1j * np.array(b.tolist(), float)) / float(
            d
        )
        lift = change @ lift @ np.linalg.inv(change)
        partial = (amp @ lift).transpose(1, 0, 2).reshape(729, -1) @ flat.T
        detector = inv @ partial
        np.testing.assert_allclose(detector, detector.conj().T, atol=1e-11, rtol=0)
        compressed = flat.T @ detector @ flat
        compressed = np.trace(compressed.reshape(27, 42, 27, 42), axis1=0, axis2=2)
        group = [np.eye(42), x, y, x @ y, y @ x, x @ y @ x]
        target = sum(p @ lift @ p.T for p in group) / 6
        np.testing.assert_allclose(compressed, target, atol=1e-11, rtol=0)


def form_and_gram():
    # Real invariant form on the 42-dimensional singlet. Solve it from
    # orthogonality of the 9x9 paired words, via the Levi-Civita expansion.
    w, words, *_ = n.basis()
    # For each first word, the second assigns a permutation to each of
    # its three colour classes. The paired word then has all nine symbols.
    idx = np.argsort(words, axis=1, kind="stable")
    sign = (-1) ** sum(
        (idx[:, i] > idx[:, j]).astype(int) for i in range(9) for j in range(i + 1, 9)
    )
    power = 3 ** np.arange(8, -1, -1)
    h = np.zeros_like(w)
    codes = words @ power
    for a in permutations(range(3)):
        for b in permutations(range(3)):
            for c in permutations(range(3)):
                perm = a + b + c
                parity = (-1) ** sum(
                    perm[i] > perm[j] for i in range(9) for j in range(i + 1, 9)
                )
                # Three cross-block contributions of 3 inversions each.
                h -= parity * w[np.searchsorted(codes, power[idx] @ perm)]
    form = w.T @ (sign[:, None] * h)
    assert np.array_equal(form, -form.T) and np.any(form)
    for pair in n.VISITS:
        x = n.swap(pair)
        assert np.array_equal(x.T @ form @ x, -form)
    gram = w.T @ w
    intertwiner = np.linalg.solve(gram, form)
    norm = np.linalg.norm(intertwiner @ intertwiner)
    np.testing.assert_allclose(
        intertwiner @ intertwiner / norm, -np.eye(42) / np.sqrt(42), atol=1e-12
    )
    return form, gram


def test_full_class_slope_needs_eight_even_with_varying_subsets():
    # Trace pairing with the alternating matrix kills terms on <=7 sites.
    # The conserved extension of the three swaps fails that test.
    p, imag = 109, 33
    assert (imag**2 + 1) % p == 0

    def mod(a):
        return nmod_mat((a % p).tolist(), p)

    form, gram = form_and_gram()
    j = np.array((mod(gram).inv() * mod(form)).tolist(), int)
    x, y = n.sweep()
    f = (x + imag * y) % p
    powers = [n.EYE]
    for _ in range(41):
        powers.append(powers[-1] @ f % p)
    powers = np.array(powers)
    moments = mod(powers.reshape(42, -1) @ powers.transpose(0, 2, 1).reshape(42, -1).T)
    assert moments.rank() == 42

    def pinched(z):
        rhs = mod(np.einsum("ijk,kj->i", powers, z)[:, None])
        coeff = np.array((moments.inv() * rhs).tolist(), int).ravel()
        return np.einsum("ijk,i->jk", powers, coeff) % p

    for (a, b, c), residue, sine in [("GHI", 1, 84), ("BFA", 101, 136)]:
        u, v = n.swap(a + b), n.swap(b + c)
        sigma = u + v + n.swap(a + c)
        switch4 = 2 * n.EYE - u @ v - v @ u
        assert np.trace(j @ pinched(sigma)) % p == residue
        assert np.trace(j @ pinched(switch4)) % p == 0
        assert np.trace(y @ sigma) == sine
        assert np.trace(y @ switch4) == np.trace(y) == 0
        # The logical class score of test_class_screen is represented
        # by the log(2) and log(3) coefficients, in units of 1/120.
        sym6 = n.EYE + sigma + u @ v + v @ u
        np.testing.assert_array_equal(20 * sym6 + 20 * switch4, 60 * n.EYE + 20 * sigma)
        np.testing.assert_array_equal(
            6 * sym6 + 15 * switch4, 18 * n.EYE + 6 * sigma + 9 * switch4
        )


def test_all_real_cosine_drives_and_charged_nulls():
    # The exact cycle checks include intermediate cuts across the sweep.
    switches = s.src.price.matrices()[1][1:, :4]
    for k in (1, 2, 3, 4):
        assert s.src.cycle_slopes(k) == -2 * switches[:, k - 1]
    data = s.crosscheck()
    for entry in data["nulls"]:
        assert all(entry["defect_slopes"])
    assert all(x > 0 for row in data["fit_25"] for x in row["coefficients"])
    assert data["fit_13"][1]["coefficients"][1] < 0
    for row in data["fit_13"] + data["fit_25"]:
        assert abs(row["held_Y2"] - row["required_Y2"]) > Fraction(8, 100000)


def test_conserved_switch_on_all_stationary_modes():
    w = n.basis()[0]
    change = np.linalg.cholesky(w.T @ w).T
    inv = np.linalg.inv(change)
    f = change @ sum(z * x for z, x in zip(n.sweep(), (1, 1j), strict=True)) @ inv / 16
    values, basis = np.linalg.eig(f)
    assert np.min(np.abs(values[:, None] - values[None, :]) + np.eye(42)) > 1e-6
    np.testing.assert_allclose(basis.conj().T @ basis, np.eye(42), rtol=0, atol=1e-10)
    terms = s.terms()
    mats = np.array(
        [x.tolist() for x in terms[0].values()] + [x.tolist() for x, _ in terms[1]],
        float,
    )
    mats = change @ mats @ inv
    weights = np.array([7] * 36 + [1] * 168)[:, None, None]

    def apply(z):
        return 84 * z + np.sum(weights * ((mats @ z) @ mats.transpose(0, 2, 1)), axis=0)

    for i, j, k in ["HGI", "FBA"]:
        x, y = [change @ n.swap(pair) @ inv for pair in (i + j, j + k)]
        z = (2 * np.eye(42) - x @ y - y @ x) / 4
        observed = np.diag(basis.conj().T @ z @ basis).real
        assert observed.min() > -1e-12 and observed.max() < 0.75 + 1e-12
        averaged = (basis * observed) @ basis.conj().T
        np.testing.assert_allclose(
            f.conj().T @ averaged @ f, averaged, atol=1e-11, rtol=0
        )
        assert np.linalg.norm(f.conj().T @ z @ f - z) > 1
        lift = np.zeros_like(averaged)
        residual = averaged
        # Reapply the four largest factors to damp late roundoff.
        for c in s.FACTORS + s.FACTORS[:4]:
            lift += residual * (504 / c)
            residual = residual - apply(residual) / c
        np.testing.assert_allclose(apply(lift) / 504, averaged, atol=1e-10, rtol=0)
        assert np.linalg.norm(lift) < 32
