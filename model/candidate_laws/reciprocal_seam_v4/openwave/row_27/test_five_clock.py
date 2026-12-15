"""The two end clocks on the five occupied holders, without a receiver reset."""

from flint import fmpz_mat
import numpy as np

from .five_signal import VISITS

GRID = np.arange(243).reshape((3,) * 5)
SWAPS = [GRID.swapaxes(i, i + 1).ravel() for i in range(4)]
FIRST = {4: (6, 5, 4, 7), 0: (11, 10, 13, 12)}


def reorder(actual, target):
    """Bubble each requested contact forward through disjoint ones only."""
    pending = list(actual)
    for j in target:
        i = pending.index(j)
        assert all(abs(k - j) > 1 for k in pending[:i])
        pending.pop(i)
    assert not pending


def support(sender, word):
    reach = {sender}
    for j in word:
        if j in reach or j + 1 in reach:
            reach.update((j, j + 1))
    return reach


def test_earliest_and_factors_all_cuts():
    for sender, first in FIRST.items():
        receiver = 4 - sender
        for start, n in enumerate(first):
            word = (VISITS * 6)[start:]
            assert receiver not in support(sender, word[: n - 1])
            assert receiver in support(sender, word[:n])
            k = word.index(3 if sender == 4 else 0)
            for rep in (1, 2):
                prefix = word[: n + 4 * (rep - 1)]
                if sender == 4:
                    assert prefix[k:] == (3, 2, 1, 0) * rep
                else:
                    reorder(prefix[k:], (3, 2, 3) + (0, 1, 2, 3) * rep + (0, 1, 0))

    # Measurement at 0 after count 10 cannot reach 4 by 15.
    sequence = VISITS * 4
    assert 4 not in support(0, sequence[10:15])
    assert [i + 1 for i, j in enumerate(sequence) if j == 0] == [2, 6, 10, 14]
    assert [i + 1 for i, j in enumerate(sequence) if j == 3] == [3, 7, 11, 15]


def transfer(n):
    """Numerator of U, with denominator (1+i)^n left out."""
    u = np.eye(243)
    for j in (3, 2, 1, 0) * (n // 4):
        u = u + 1j * u[SWAPS[j]]
    return u.reshape(3, 81, 81, 3)


def test_exact_spectra_and_blind_subspace():
    for n, minimum, multiplicity in [(4, 4, 15), (8, 464, 15)]:
        w = transfer(n).trace(axis1=0, axis2=3)
        a = w.conj().T @ w
        # Gaussian integers. All products and partial sums fit in 53 bits.
        assert np.max(abs(w)) <= 3 * 2**n and 162 * (3 * 2**n) ** 2 < 2**53
        block = np.block([[a.real, -a.imag], [a.imag, a.real]])
        assert np.array_equal(block, block.astype(np.int64))
        real = fmpz_mat(block.astype(np.int64).tolist())
        one = fmpz_mat(np.eye(162, dtype=int).tolist())
        # det(xI + a - minimum I) has no positive roots, and zero is a root.
        poly = (minimum * one - real).charpoly()
        assert all(c >= 0 for c in poly)
        assert next(j for j, c in enumerate(poly) if c) == 2 * multiplicity
        assert a[0, 0] == minimum
        if n == 4:
            assert (real - 16 * one).rank() == 2 * (81 - 15)


def bases():
    j = np.arange(3)
    return np.vstack(
        [
            np.eye(3),
            *[
                np.exp(2j * np.pi * (k * j**2 + np.outer(j, j)) / 3) / np.sqrt(3)
                for k in range(3)
            ],
        ]
    )


def test_actual_twelve_filters():
    rays = bases()
    for n in (4, 8):
        u = transfer(n) / (1 + 1j) ** n
        w = u.trace(axis1=0, axis2=3)
        amp = np.einsum("ka,aijb,kb->kij", rays.conj(), u, rays, optimize=True)
        measured = (amp.conj().transpose(0, 2, 1) @ amp).mean(axis=0)
        np.testing.assert_allclose(
            measured, np.eye(81) / 4 + w.conj().T @ w / 12, atol=2e-15, rtol=0
        )
        # Independent random bases. The receiver keeps one full letter in every run.
        joint = measured / 4
        r, h = 1 / 2, 1 / 3
        weak = r * h * joint + (1 - r * h) * np.eye(81) / 12
        expected = 13 / 48 if n == 4 else 77 / 192
        assert abs(weak[0, 0] - (1 / 3 + r * h * (expected - 1 / 3)) / 4) < 1e-15
        assert np.linalg.eigvalsh(weak).min() > 0


def test_blind_first_channel_and_unknown_basis_second():
    u = transfer(4) / (1 + 1j) ** 4
    w = u.trace(axis1=0, axis2=3)
    vals, v = np.linalg.eigh(w.conj().T @ w)
    blind = v[:, abs(vals - 1) < 1e-10]
    assert blind.shape == (81, 15)
    amp = np.einsum("aijb,jk->aibk", u, blind, optimize=True)
    channel = np.einsum("aibk,cidk->acbd", amp, amp.conj(), optimize=True) / 15
    np.testing.assert_allclose(
        channel, np.einsum("ac,bd->acbd", np.eye(3) / 3, np.eye(3)), atol=1e-15, rtol=0
    )

    # The lowest-pass product input. The terminal detector's basis differs.
    rays = bases()
    receive = rays @ np.diag(np.exp(1j * np.array([0.3, -0.1, 0.7]))) @ rays[3:6]
    out = np.einsum("aib,lb->lai", transfer(8)[:, :, 0, :] / (1 + 1j) ** 8, rays)
    full = np.sum(abs(np.einsum("ra,lai->lri", receive.conj(), out)) ** 2, axis=2)
    centred = full - full.mean(axis=0)
    np.testing.assert_allclose(centred.reshape(12, 4, 3).sum(axis=2), 0, atol=2e-15)
    assert np.max(abs(centred)) >= np.sqrt(3) / 4 * 13 / 192
