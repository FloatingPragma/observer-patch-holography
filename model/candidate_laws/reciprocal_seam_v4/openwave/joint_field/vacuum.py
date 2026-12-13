"""Local electric samples of the complete chart on a coherent c5 input."""

from itertools import combinations_with_replacement
from functools import cache
from math import comb, sqrt

import numpy as np
from scipy.sparse import coo_matrix

from ...dynamics import RATE, PHASE_DENOMINATOR
from ...research.observer_clock.action import source

CHI = 1 / PHASE_DENOMINATOR
H = float(source.STEP)
KAPPA = H / (2 * CHI)
J = 3
G = RATE
LINKS = ((10, 11), (10, 13), (0, 3))


def modes():
    c = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    assert (len(c.seams), c.faces, KAPPA) == (105, 27, 18)
    support = [c.index[e] for e in LINKS]
    wires = np.zeros((len(c.seams), c.faces))
    for j, face in enumerate(c.curl):
        for i, sign in face.items():
            wires[i, j] = sign
    areas = np.array(c.areas, float)
    normalized = wires / np.sqrt(areas)
    lam, axes = np.linalg.eigh(normalized.T @ normalized)
    assert abs(lam[0]) < 1e-12 and lam[1] > 0 and max(lam) * H**2 < 4
    lam = lam[1:]
    freq = np.sqrt(lam * (1 - H**2 * lam / 4))
    lift = (normalized @ axes[:, 1:]) * np.sqrt(KAPPA / (2 * freq))
    rotation = 1 - H**2 * lam / 2 + 1j * H * freq  # creation, not annihilation

    e = np.zeros(len(c.seams))
    for edge, value in [((10, 36), -3), ((36, 39), -1), ((36, 74), -1)]:
        e[c.index[edge]] = value
    assert {i: q for i, q in c.divergence(e).items() if q} == {
        10: -3,
        36: 1,
        39: 1,
        74: 1,
    }
    assert not e[support].any()
    return c, support, wires, areas, lam, axes[:, 1:], lift, rotation, e


def bank(ticks):
    c, support, wires, areas, _, _, lift, rotation, e = modes()
    wave = np.stack([lift[support] * rotation**k for k in range(ticks + 1)])
    b = np.zeros(c.faces)
    mean = [e[support]]
    for _ in range(ticks):
        b -= H * (wires.T @ e) / areas
        e += H * (wires @ b)
        mean.append(e[support])
    return wave, np.array(mean)


def compress(wave, case):
    # Each column multiplies one creation operator vector. QR removes all
    # oscillator directions that the contacts cannot reach by the horizon.
    x = wave[:-1, :2].reshape(-1, wave.shape[-1]).T
    if case == "joint":
        q, r = np.linalg.qr(x)
        home = wave[1:, 2] @ q.conj()
        assert np.max(abs(q @ r - x)) < 1e-12
    else:
        gram = (x.conj().T @ x).real
        if case == "fresh":
            t = np.arange(len(gram)) // 2
            gram *= t[:, None] == t[None, :]
        elif case == "mean":
            gram *= 0
        else:
            assert case == "symmetric"
        r = np.linalg.cholesky(gram).T if case != "mean" else gram
        home = None
    return r.T.reshape(len(wave) - 1, 2, -1), home


@cache
def oscillator(modes, cap):
    # Occupation words with at most cap quanta in total.
    words = [
        w
        for k in range(cap + 1)
        for w in combinations_with_replacement(range(modes), k)
    ]
    assert len(words) == comb(modes + cap, cap)
    index = {w: i for i, w in enumerate(words)}
    hops = [
        (i, index[w[:j] + w[j + 1 :]], a, sqrt(w.count(a)))
        for i, w in enumerate(words)
        for j, a in enumerate(w)
        if not j or w[j - 1] != a
    ]
    dest, src, mode, factor = map(np.array, zip(*hops, strict=True))
    return len(words), dest, src, mode, factor


def field(vector, cap):
    n, d, s, j, a = oscillator(len(vector), cap)
    op = coo_matrix((vector[j] * a, (d, s)), shape=(n, n)).tocsr()
    op.eliminate_zeros()
    return op + op.conjugate().T
