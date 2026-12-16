"""Independent forward controls for the shared class and exterior labels."""

from fractions import Fraction
from itertools import product
import json

import numpy as np

from . import exterior_bins as ex

n = ex.h.n


def test_catalogue():
    r = json.loads(ex.OUT.read_text())
    assert json.loads(json.dumps(ex.report())) == r
    assert r["score_assignments"] == 10080
    assert r["class_zero_sets"] == 532
    assert r["exterior_histograms"] == 202
    assert r["half_gaps_out_of_160"] == {"single": 10, "any_bit": 1}
    assert r["four_bins_capped_at_81_out_of_320"] == [
        [77, 81, 81, 81],
        [78, 80, 81, 81],
        [79, 79, 81, 81],
    ]
    assert min(r["terminal_parity_gaps_out_of_1280"].values()) == 64
    assert r["refined_out_of_2560"] == [320] * 8
    for keys, low, high, gain in ex.allocations():
        assert gain == Fraction(9, 32)
        # Reconstruct one representative per allocation in original coordinates.
        score = np.zeros_like(n.Q)
        e = ex.h.panel()
        for group, z, t in zip(keys, low, high, strict=True):
            for j, idx in enumerate(group):
                score += (int(j >= z) + int(j >= len(group) - t)) * e[idx]
        assert ex.h.c.exact_rows([32 * score - 9 * n.Q]).is_zero()


def test_direct_forward():
    # Include B's actual turns before the final three signs.
    edges = np.zeros((8, 20, 20), complex)
    post = ex.labels()
    for i, bits in enumerate(product((0, 1), repeat=5)):
        k = n.ID
        for j, bit in zip((1, 3, 0, 2, 4), bits, strict=True):
            if j == 0:
                k = n.B @ k
            k = ((n.ID + (-1) ** bit * n.swap(j)) / 2) @ k
        assert np.array_equal((k @ k.conj().T).diagonal() * 128, post[i])
        for t, word in enumerate(n.WORDS):
            edges[ex.read(i, word)] += np.outer(k[t].conj(), k[t])
    assert np.array_equal(sum(edges), n.ID)
    assert np.array_equal(np.trace(edges, axis1=1, axis2=2), [2.5] * 8)
    score = edges[4:6].sum(0) + 2 * edges[6:].sum(0)
    assert ex.h.c.exact_rows([32 * score - 9 * n.Q]).is_zero()
    # Omitting the 56 test fails, using only 1 and 2 for the two bits.
    counts = np.zeros((2, 2), int)
    for i in ex.BINS[0]:
        for t, word in enumerate(n.WORDS):
            counts[i % 2, int(word[0] != word[1])] += post[i, t]
    assert np.array_equal(counts, 8 * np.array([[40, 80], [12, 28]]))
