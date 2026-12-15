"""Independent end readings of the two ordered A-input triples."""

from itertools import product

import numpy as np

from . import boundary_read as b, test_boundary_bare as bare


def swap(left):
    labels = np.arange(81).reshape((3,) * 4)
    return np.eye(81)[labels.swapaxes(left, left + 1).ravel()]


EYE = np.eye(81)
S = np.array([swap(j) for j in range(3)])
L, C, R = (EYE - S) / 2
A1, B, A2 = (EYE + 1j * S) / (1 + 1j)
U = B @ A1 @ A2
SCORES = np.array([L + 2 * A1.conj().T @ C @ A1, R + 2 * A2.conj().T @ C @ A2])
D = 2j * (C @ L - L @ C)


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=3e-13)


def receiver(f, h):
    first, last = bare.BASES[f], bare.BASES[h]
    # Original mismatch instrument, with all three exchanges and no phase adjustment.
    effects = b.receiver(first, last, correct=False).reshape(9, 81)
    x = np.array([bare.undo(bare.dual(v), first, y) for y in range(3) for v in last.T])
    return effects, x


def assemble(row):
    # Receiver input pairs are (1,2) and (4,3). Return to physical order.
    return row.reshape((3,) * 8).transpose(0, 1, 5, 4, 2, 3, 7, 6).reshape(81, 81)


def weights(f, h, k, x, z):
    y, s, t, w = np.indices((3,) * 4).reshape(4, 9, 9)
    # Left and right terminal letters are s and w. First letters are y and t.
    proj = np.array([np.outer(v, v.conj()) for v in bare.BASES[f].T])
    comm = x[:, None] @ z - z @ x[:, None]
    chi = -0.25j * np.trace((proj[y] + proj[t]) @ comm, axis1=-1, axis2=-2)
    close(chi.imag, 0)
    if f == h == k:
        close(chi, 0)
        d = -(y == s).astype(float) - (y == w) + (t == w) + (t == s)
        c = 11 / 4 - 8 * (s == w)
        return np.array([c + 1.5 - 4 * (t == w) + d, c + 1.5 - 4 * (y == s) - d])
    if len({f, h, k}) < 3:
        close(chi, 0)
    return np.array([chi.real, -chi.real])


def test_joint_decoder_every_column():
    tables = {key: receiver(*key) for key in product(range(4), repeat=2)}
    found = np.zeros_like(SCORES)
    gain = np.zeros(2)
    for f, h, k in product(range(4), repeat=3):
        left, x = tables[f, h]
        right, z = tables[f, k]
        row = weights(f, h, k, x, z)
        if f != h or h != k:
            if len({f, h, k}) < 3:
                continue
            assert np.max(abs(row)) < 2.19
        gain += np.ptp(row, axis=(1, 2))
        for j in range(2):
            found[j] += assemble(left.T @ row[j] @ right)
    assert np.all(gain < 158)
    # Pull back through the undisturbed A and the interior contact of B.
    close(U.conj().T @ found @ U, SCORES)


def test_same_basis_blind_pair():
    # D on 123 with identity on 4. Invert both visits to prepare at A.
    gap = 1 / 81
    tau = EYE / 81 + np.array([gap, -gap])[:, None, None] * D
    rho = U.conj().T @ tau @ U
    assert np.min(np.linalg.eigvalsh(rho)) > 0
    close(np.trace(rho, axis1=1, axis2=2), 1)
    close(np.einsum("bij,aji->ba", rho, SCORES), [[7 / 9, 11 / 9], [11 / 9, 7 / 9]])
    diff = (tau[0] - tau[1]).reshape((3,) * 8)
    # For all 81 histories at each setting, in detector order (1,2) (4,3).
    contrast = diff.transpose(4, 5, 0, 1, 7, 6, 3, 2).reshape(81, 81)
    split = 0.0
    for f, h, k in product(range(4), repeat=3):
        if f == h == k or len({f, h, k}) == 3:
            left, _ = receiver(f, h)
            right, _ = receiver(f, k)
            rates = left @ contrast @ right.T
            if f == h == k:
                close(rates, 0)
            else:
                split = max(split, np.max(abs(rates)))
    assert split > 1e-5
