"""Three successive positive exposures of the same exterior dimer."""

from itertools import product
import numpy as np


def covariance(n):
    """Independent finite-period c5 check through lag two."""
    k = np.pi * np.arange(n) / n
    d = 4 * np.sin(k) ** 2
    lam = d[:, None] + d + 4 * np.sin(k[:, None] - k) ** 2
    lam[0, 0] = 1
    omega = np.sqrt(lam * (1 - lam / 36))
    phase = 1 - lam / 18 + 1j * omega / 3
    a = d / (36 * lam * omega)
    return np.array([(a * phase**j).mean() for j in range(3)])


def amplitude(G, bra, ket, p=4):
    """Vacuum expectation of the ordered bra and ket displacement products."""
    t = np.array([0, 1, 2, 2, 1, 0])
    lag = t[:, None] - t
    w = np.r_[-bra, ket[::-1]]
    c = G[abs(lag)]
    phase = w @ np.triu(np.sign(lag) * c.imag, 1) @ w
    return np.exp(p**2 * (-(w @ c.real @ w) / 2 + 1j * phase))


def paths():
    """Start word, oriented writes and phase for each final-right history."""
    out = []
    for a, b in product((0, 1), repeat=2):
        start = (a + b) % 2
        orders = np.array([start, start ^ a, 1 - b, 1])
        out.append((start, np.diff(orders), 1j ** (1 + a + b)))
    return out


def pairs(G):
    """Weights of all cross histories at last angle π/2, first angle π/2."""
    states = paths()
    for i, (s, x, a) in enumerate(states):
        for t, y, b in states[i + 1 :]:
            diff = y - x
            assert diff[1] == -2 * diff[2] and diff.sum() == s - t
            yield diff, 1 - s - t, a.conjugate() * b * amplitude(G, x, y) / 2


def calibrate(G):
    """A static test on one isolated receiver fixes the final aperture."""
    F = np.exp(-8 * G[0].real)
    active = np.zeros(3)
    parked = np.zeros(3)
    for diff, same, w in pairs(G):
        (parked if same else active)[:] += diff * w.imag
    assert abs(active[1] + 2 * active[2]) < 1e-13
    assert abs(parked.sum()) < 1e-13
    g = np.arctan2(F, active.sum())
    C = F + active[2] * np.sin(g)
    return dict(
        visibility=F,
        aperture=g,
        gain=C,
        dephased_gain=parked[2] * np.sin(g),
        bias=-parked[2] * np.sin(g) / C,
        uncorrected_static=active.sum(),
        active=active.tolist(),
        diagonal=parked.tolist(),
    )
