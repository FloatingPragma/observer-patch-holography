"""Cross-check integer effects on coherent launches against the registered v5 evolution."""

import json

import numpy as np

from ..... import dynamics as law
from .exact import RESULT, audit, contact, records

EDGES = ((0, 1), (1, 2), (2, 3), (3, 4))


def test_rank_receipt():
    assert json.loads(RESULT.read_text()) == audit()


def test_law():
    read = records(5)
    for pair in ((1, 8), (2, 16), (9, 18), (11, 19), (0, 1)):
        for phase in [1, -1, 1j]:
            launch = np.zeros(32, dtype=complex)
            launch[list(pair)] = np.array([1, phase]) / np.sqrt(2)
            states = {}
            for i in pair:
                word = tuple(4 * ((i >> j) & 1) for j in range(5))
                states[word, (0,) * 4, ()] = launch[i]
            for n in [1, 2, 5]:
                R, I = read[n + 1]
                expected = (
                    launch.conj() @ (R + 1j * I).astype(complex) @ launch
                ) / 16**n
                terminal = law.distribution(law.release(states, EDGES, 4 * n))
                actual = sum(p for (word, _), p in terminal.items() if word[2] == 4)
                assert abs(actual - expected) < 1e-12


def test_single_contact_control():
    # Two extra exchanges of the same edge reduce exactly to a permutation.
    for effect in records(3):
        a, b = contact(contact(effect, 1), 1)
        s = [i if i % 4 in (0, 3) else i ^ 3 for i in range(32)]
        assert np.array_equal(a, 4 * effect[0][s, :][:, s])
        assert np.array_equal(b, 4 * effect[1][s, :][:, s])
