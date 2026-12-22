"""Prepare the native writes, perform the parity herald and read actual terminal loads."""

from functools import lru_cache
import numpy as np
from scipy.linalg import expm

from model.candidate_laws.contrast_memory_spherical_v1 import law
from .algebra import native_matrices


def tensor(head, loads):
    word = np.eye(9)[law.SRC.index(loads)]
    return np.kron(head, word)


@lru_cache(maxsize=3)
def instruments(kappa):
    h0, h1 = law.local_term_parts()
    _, _, x, y, _ = native_matrices()
    np.testing.assert_allclose(4 * h0, x, rtol=0, atol=4e-14)
    np.testing.assert_allclose(2 * h1, y, rtol=0, atol=4e-14)
    h = h0 + kappa * h1
    head_eye = np.eye(11)
    blank = head_eye[0]
    unit = expm(-1j * np.pi * h)
    # Ramsey on evacuated endpoints. At odd stiffness the output labels of this
    # circuit reverse. The independent direct sign-parity reader still uses its original labels.
    vac = unit[::9, ::9]
    herald = [(np.eye(11) + (-1) ** (s + kappa) * vac) / 2 for s in (0, 1)]
    sign = {d: [] for d in (-1, 1)}
    for a, b in ((0, 1), (1, 0)):
        written = law.echo() @ tensor(blank, (a, b))
        for i in np.flatnonzero(abs(written) > 1e-10):
            assert np.isclose(abs(written[i]) ** 2, 0.5)
            c, d = law.LABELS[i // 9 - 1]
            assert d == a - b
            sign[d].append(head_eye[i // 9])
    parity = []
    for s in (0, 1):
        states = []
        for sharp in sign[1]:
            p = herald[s] @ sharp
            assert np.isclose(np.vdot(p, p).real, 0.5)
            states.append(p * np.sqrt(2))
        # Starting with the other source sign gives the same heralded density.
        for sharp, known in zip(sign[-1], states, strict=True):
            v = herald[s] @ sharp * np.sqrt(2)
            assert abs(abs(np.vdot(v, known)) - 1) < 1e-12
        parity.append(states)

    def transfers(heads, q, t):
        U = unit if t == np.pi else expm(-1j * t * h)
        result = []
        for head in heads:
            z = []
            for a, b in ((q, 0), (0, q)):
                out = (U @ tensor(head, (a, b))).reshape(11, 9)
                z.append(float(np.linalg.norm(out[:, law.SRC.index((b, a))]) ** 2))
            result.append(z)
        return np.clip(np.mean(result, axis=0), 0, 1)

    # A 16-bin Fourier pointer independently reads the parked energy, with vacuum zero.
    # The selected eigenlines lie between 0 and 15; no modulo-16 identification is needed here.
    ticks = np.stack([expm(-2j * np.pi * j * h / 16)[::9, ::9] for j in range(16)])

    def spectroscopy(heads):
        bank = []
        for head in heads:
            amplitudes = np.fft.ifft(ticks @ head, axis=0)
            bank.append(np.sum(abs(amplitudes) ** 2, axis=1))
        p = np.mean(bank, axis=0)
        np.testing.assert_allclose(p.sum(), 1, atol=2e-12)
        return p / p.sum()

    groups = [[blank], parity[0], parity[1], sign[1] + sign[-1]]
    crossing = np.array(
        [[transfers(group, q, np.pi) for q in (1, 2)] for group in groups]
    )
    spectral = np.array([spectroscopy(group) for group in groups])
    half = transfers([blank], 1, np.pi / 2).mean()
    return h, parity, crossing, spectral, half


def compressed_contact(kappa, parity, q):
    """Compress the full 99-dimensional Hamiltonian using two heralded coin records."""
    h, states, *_ = instruments(kappa)
    # Source order in the write program is coin-major on each fixed sign.
    basis = np.column_stack(
        [tensor(head, loads) for head in states[parity] for loads in ((q, 0), (0, q))]
    )
    hsmall = basis.conj().T @ h @ basis
    np.testing.assert_allclose(h @ basis, basis @ hsmall, atol=3e-12)
    v = np.zeros(4)
    # Determine the coin orientation from the native projection itself and the written label.
    for j, head in enumerate(states[parity]):
        support = np.flatnonzero(abs(head) > 1e-8)
        c = law.LABELS[support[0] - 1][0]
        v[2 * j + int(c == 0)] = 1 / np.sqrt(2)
    factor = kappa + parity
    direct = -factor * np.outer(v, v) if q == 1 else np.zeros((4, 4))
    np.testing.assert_allclose(hsmall - factor * np.eye(4), direct, atol=3e-12)
    return np.real_if_close(hsmall - factor * np.eye(4)).real
