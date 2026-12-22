"""Local preparation, material readout, and native columns on a unit-filled board."""

from functools import lru_cache
from itertools import product

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.contrast_memory_spherical_v1 import law
from ....algebra import native_matrices
from ....flight import layout


def ports(car):
    sites, x, _ = layout(car)
    w = next(v for v in sites[0] if v != x)
    neighbours = [v for v in car.neighbours[x] if v != w and v not in sites[1]]
    outer = next(v for v in neighbours if v not in car.neighbours[w])
    common = next(v for v in neighbours if v in car.neighbours[w])
    return x, w, {"outside": outer, "shared": common}


def delivery_route(car):
    """Transport the right station's stock before release with full blank swaps."""
    sites, x, start = layout(car)
    w = next(v for v in sites[0] if v != x)
    tree = [start]
    parent = {start: None}
    for p in tree:
        if p == w:
            break
        for v in car.neighbours[p]:
            if v != x and v not in parent:
                parent[v] = p
                tree.append(v)
    route = [w]
    while route[-1] != start:
        route.append(parent[route[-1]])
    route.reverse()
    for stock in (-1, 0, 1):
        word = np.ones(car.n, dtype=int)
        word[start] += stock
        for a, b in zip(route[:-1], route[1:], strict=True):
            assert b in car.neighbours[a] and x not in (a, b)
            word[a], word[b] = word[b], word[a]
        expected = np.ones(car.n, dtype=int)
        expected[w] += stock
        np.testing.assert_array_equal(word, expected)
    return route


def verify_columns():
    words, labels, exchange, cost, _ = native_matrices()
    h4, c2 = np.array(exchange), np.array(cost)
    a, b = law.local_term_parts()
    np.testing.assert_allclose(4 * a, h4, atol=5e-14, rtol=0)
    np.testing.assert_allclose(2 * b, c2, atol=5e-14, rtol=0)
    basis = np.eye(99, dtype=int)
    for i, (v, w) in enumerate(words):
        np.testing.assert_array_equal(
            h4[:, i], 2 * (basis[i] - basis[words.index((w, v))])
        )
        np.testing.assert_array_equal(c2[:, i], 2 * (v - w) ** 2 * basis[i])
    for i, (v, w) in enumerate(words):
        for parity in (0, 1):
            wave = sum(
                (-1) ** (parity * int(d < 0))
                * basis[9 * (1 + labels.index((c, d))) + i]
                for c, d in product((0, 1), (-2, 2))
            )
            occupied = int((v, w) != (1, 1))
            np.testing.assert_array_equal(h4 @ wave, 4 * parity * occupied * wave)
            np.testing.assert_array_equal(c2 @ wave, 8 * occupied * wave)
    # Compress with a sharp arm load while leaving the neighbouring spectator
    # completely unrestricted. The matrix identities include its coherences.
    deviant = np.diag([1, 0, 1])
    for term, even in ((h4, 6), (c2, 0)):
        blocks = []
        for value in (0, 1, 2):
            loc = [words.index((value, t)) for t in (0, 1, 2)]
            blocks.append(term[np.ix_(loc, loc)])
        gain = sum(
            (blocks[q][1, 1] - blocks[1][1, 1]) * np.eye(3, dtype=int)
            + blocks[1]
            - blocks[q]
            for q in (0, 2)
        )
        np.testing.assert_array_equal(gain, even * deviant)
        np.testing.assert_array_equal(blocks[1], 2 * deviant)
    return {
        "blank_word_columns": 9,
        "written_word_and_parity_columns": 18,
        "ordinary_spectator_operator_identities": 4,
    }


@lru_cache(maxsize=2)
def instruments(k):
    exchange, contrast = law.local_term_parts()
    h = exchange + k * contrast
    ev, vec = np.linalg.eigh(h)
    lines = np.rint(ev).astype(int)
    assert max(abs(ev - lines)) < 5e-13 and min(lines) == 0 and max(lines) == 4 * k + 1
    echo = law.echo()
    swap = expm(-1j * np.pi * h)
    beam = expm(-0.5j * np.pi * h)
    tick = expm(-2j * np.pi * h / 64)
    for i, (v, w) in enumerate(law.SRC):
        assert abs(swap[law.SRC.index((w, v)), i]) > 1 - 5e-13
    for sign in (-1, 1):
        idx = [law.SRC.index(t) for t in ((1 + sign, 1), (1, 1 + sign))]
        splitter = beam[np.ix_(idx, idx)]
        yy = np.array([[0, -1j], [1j, 0]])
        np.testing.assert_allclose(
            splitter.conj().T @ np.diag([1, -1]) @ splitter, -yy, atol=3e-13
        )
        rate = k * ((1 + sign) ** 2 - 1)
        for desired in (-1, 1):
            arm = splitter[:, 0].copy()
            # The inner endpoint has its own degree-five private reference.
            wait = (np.angle(complex(desired)) - np.angle(arm[1] / arm[0])) / rate
            wait %= 2 * np.pi / abs(rate)
            arm[0] *= np.exp(-1j * rate * wait)
            np.testing.assert_allclose(arm / arm[0], [1, desired], atol=4e-13)
    # Depositing a definite rack word leaves the coherent coin intact. The two
    # possible input orientations each have equal weight in both reversal parities.
    spectra, recovery = {}, {}
    for bit in (0, 1):
        for i, word in enumerate(law.SRC):
            probs = np.zeros(64)
            recover = 0.0
            for original in ((2, 0), (0, 2)):
                wave = np.zeros(99)
                if bit:
                    head = echo[:, law.SRC.index(original)].reshape(11, 9)[
                        :, law.SRC.index((1, 1))
                    ]
                    wave[i::9] = head
                else:
                    wave[i] = 1.0
                readings = np.abs(vec.conj().T @ wave) ** 2
                expected = np.bincount(lines, weights=readings, minlength=64)
                # Register j controls the duration of this actual 99-dimensional
                # contact. The inverse Fourier receiver reads only its six bits.
                frames = [wave]
                for _ in range(63):
                    frames.append(tick @ frames[-1])
                clicks = (abs(np.fft.ifft(frames, axis=0)) ** 2).sum(axis=1)
                np.testing.assert_allclose(clicks, expected, atol=8e-14, rtol=0)
                probs += clicks / 2
                restored = (echo @ wave).reshape(11, 9)
                recover += (
                    sum(
                        np.sum(abs(restored[:, law.SRC.index(t)]) ** 2)
                        for t in ((0, 2), (2, 0))
                    )
                    / 2
                )
            spectra[bit, *word] = probs
            recovery[bit, *word] = recover
    return spectra, recovery
