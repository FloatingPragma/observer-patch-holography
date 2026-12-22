"""Native clock preparation and exact factorization of a magnitude-two write."""

from functools import lru_cache
import numpy as np
from scipy.linalg import expm

from model.candidate_laws.contrast_memory_spherical_v1 import law
from ...algebra import native_matrices


def integer_columns():
    words, labels, exchange, cost, _ = native_matrices()
    h4, c2 = np.array(exchange), np.array(cost)
    x, y = law.local_term_parts()
    np.testing.assert_allclose(h4, 4 * x, atol=4e-14, rtol=0)
    np.testing.assert_allclose(c2, 2 * y, atol=4e-14, rtol=0)
    basis = np.eye(99, dtype=np.int64)
    # After writing a double, route each outgoing single to its own external
    # blank port. Both addressed full exchanges preserve the stored head,
    # including its coherence. These occupied ports remain on the source rack.
    for k in (7, 8):
        swap = expm(-1j * np.pi * (x + k * y))
        for w, target in (((1, 0), (0, 1)), ((0, 1), (1, 0)), ((0, 0), (0, 0))):
            wanted = basis[:, words.index(target)] * np.exp(
                -1j * np.pi * k * (w[0] - w[1]) ** 2
            )
            np.testing.assert_allclose(
                swap[:, words.index(w)], wanted, atol=2e-12, rtol=0
            )
    for w, word in enumerate(words):
        a, b = word
        np.testing.assert_array_equal(
            h4[:, w], 2 * (basis[:, w] - basis[:, words.index((b, a))])
        )
        np.testing.assert_array_equal(c2[:, w], 2 * (a - b) ** 2 * basis[:, w])
    tested = 0
    for j, (coin, d) in enumerate(labels, 1):
        if abs(d) != 2:
            continue
        flipped = 1 + labels.index((coin, -d))
        for w, word in enumerate(words):
            col = 9 * j + w
            if word == (1, 1):
                # The excluded pair is a genuine obstruction to extending this block.
                assert not np.array_equal(c2[:, col], 8 * basis[:, col])
                continue
            np.testing.assert_array_equal(
                h4[:, col], 2 * (basis[:, col] - basis[:, 9 * flipped + w])
            )
            np.testing.assert_array_equal(c2[:, col], 8 * basis[:, col])
            tested += 1
    # A magnitude-one write fails the same transport factorization for a single.
    col = 9 * (1 + labels.index((0, 1))) + words.index((0, 1))
    assert not np.array_equal(c2[:, col], 2 * basis[:, col])
    return tested


@lru_cache(maxsize=2)
def instruments(k):
    zero, price = law.local_term_parts()
    h = zero + k * price
    energy, vec = np.linalg.eigh(h)
    indices = np.rint(energy).astype(int)
    assert (
        np.max(abs(energy - indices)) < 4e-13
        and indices.min() == 0
        and indices.max() <= 4 * k + 1
    )
    sharp = []
    for word in ((2, 0), (0, 2)):
        wave = law.echo()[:, law.SRC.index(word)]
        idx = np.flatnonzero(abs(wave) > 1e-9)
        assert len(idx) == 2 and all(law.SRC[i % 9] == (1, 1) for i in idx)
        np.testing.assert_allclose(abs(wave[idx]) ** 2, [0.5, 0.5], atol=2e-14)
        sharp.extend(int(i // 9) for i in idx)
    heads = ((0,), tuple(sharp))
    spectra = {}
    for bit, values in enumerate(heads):
        for a, b in law.SRC:
            cs = [9 * j + law.SRC.index((a, b)) for j in values]
            weights = (abs(vec[cs, :]) ** 2).mean(axis=0)
            spectra[bit, a, b] = np.bincount(indices, weights=weights, minlength=64)
    uniform = {}
    controls = {}
    pulse = expm(-1j * np.pi * h)
    for q in (1, 2):
        u, v = (law.SRC.index(z) for z in ((q, 0), (0, q)))
        symmetric = (vec[u, :] + vec[v, :]) / np.sqrt(2)
        uniform[q] = np.bincount(indices, weights=abs(symmetric) ** 2, minlength=64)
        prep = expm(-0.5j * np.pi * h)[:, u]
        assert np.sum(abs(prep[[u, v]]) ** 2) > 1 - 3e-13
        # The private q² clock acts on v, yielding the two real launch phases.
        phases = []
        for delay in (np.pi / (2 * k * q * q), 3 * np.pi / (2 * k * q * q)):
            amp = prep[[u, v]].copy()
            amp[1] *= np.exp(-1j * k * q * q * delay)
            phases.append(amp / amp[0])
        np.testing.assert_allclose(phases, [[1, 1], [1, -1]], atol=5e-13)
        beam = expm(-0.5j * np.pi * h)[np.ix_([u, v], [u, v])]
        y = np.array([[0, -1j], [1j, 0]])
        np.testing.assert_allclose(
            beam.conj().T @ np.diag([1, -1]) @ beam, -y, atol=5e-13
        )
        checks = []
        for values in heads:
            checks.append(
                float(
                    np.mean([np.sum(abs(pulse[v::9, 9 * j + u]) ** 2) for j in values])
                )
            )
        np.testing.assert_allclose(checks, [1, 0], atol=5e-13)
        controls[q] = checks
    return spectra, uniform, controls


def uniform_launch(car, q, k):
    """Prepare the zero mode by native blank rotations along an addressed spanning tree."""
    order = [0]
    parents = {0: None}
    for x in order:
        for y in car.neighbours[x]:
            if y not in parents:
                parents[y] = x
                order.append(y)
    sizes = np.ones(car.n, dtype=int)
    for y in reversed(order[1:]):
        sizes[parents[y]] += sizes[y]
    wave = np.zeros(car.n, complex)
    wave[0] = 1
    for y in order[1:]:
        x = parents[y]
        t = 2 * np.arcsin(np.sqrt(sizes[y] / sizes[x]))
        phase = np.exp(-1j * (k * q * q + 0.5) * t)
        start = wave[x]
        wave[x] = start * phase * np.cos(t / 2)
        wave[y] = start * phase * 1j * np.sin(t / 2)
        # Addressed private phases have period 2π/(κ q²); each target can be restored separately.
        for v in (x, y):
            wait = np.angle(wave[v]) % (2 * np.pi) / (k * q * q)
            wave[v] *= np.exp(-1j * k * q * q * wait)
        sizes[x] -= sizes[y]
    np.testing.assert_allclose(
        wave, np.ones(car.n) / np.sqrt(car.n), atol=4e-13, rtol=0
    )
    return wave
