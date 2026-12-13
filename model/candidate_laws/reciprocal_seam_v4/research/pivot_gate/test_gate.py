"""Charge, two-contact scope and exact obstruction for uncontrolled binary gates."""

from itertools import product
from math import cos

import numpy as np

from .circuit import Word, circuit, transfer, Q
from .detector import run


def test_exchanges_and_orientations():
    for i, j in product(range(1, 6), repeat=2):
        w = Word(i, j, 0, 37, -41)
        dest = Word(0, j, i, w.f - Q[i], w.g - Q[i])
        assert transfer(w) == dest
        assert transfer(dest) == w

        def flip(x):
            return Word(x.right, x.middle, x.left, -x.g, -x.f)

        assert circuit(flip(w)) == {flip(x): a for x, a in circuit(w).items()}
        assert circuit(w._replace(middle=0)) == {w._replace(middle=0): 1}
        p = sum(
            a * b * np.exp(-1j * (x.f**2 + x.g**2) / 108)
            for x, a in circuit(Word(i, j, 0, 0, 0)).items()
            for y, b in circuit(x).items()
            if y.right == i
        )
        assert abs(abs(p) ** 2 - cos(Q[i] ** 2 / 108) ** 2) < 1e-13
    # Without the occupied MR swap the charged stock cannot cross M.
    w = Word(5, 4, 0, 0, 0)
    v = transfer(w)
    assert v.f**2 + v.g**2 - (w.f**2 + w.g**2) == 18


def test_no_word_of_unconditional_swaps_and_ties():
    # Zero charge on both binary letters. Every plain swap and T commutes
    # with the sum of the three raising maps, an algebraic witness only.
    words = list(product((0, 4), repeat=3))
    pos = {w: j for j, w in enumerate(words)}
    raise_one = np.zeros((8, 8))
    gate = np.zeros((8, 8), complex)
    for w, j in pos.items():
        for i in range(3):
            if w[i] == 0:
                raise_one[pos[w[:i] + (4,) + w[i + 1 :]], j] = 1
        for v, a in circuit(Word(*w, 0, 0)).items():
            gate[pos[v[:3]], j] = a
    for i in range(2):
        change = [pos[w[:i] + w[i : i + 2][::-1] + w[i + 2 :]] for w in words]
        swap = np.eye(8)[change]
        for op in (swap, (np.eye(8) + 1j * swap) / (1 + 1j)):
            assert np.array_equal(op @ raise_one, raise_one @ op)
    assert np.array_equal(gate.conj().T @ gate, np.eye(8))
    assert np.linalg.norm((gate @ raise_one - raise_one @ gate)[:, pos[4, 0, 0]]) == 1


def test_all_turns():
    data = run()
    assert data["circuit"] == dict(fixed=14357, active=2450)
    assert data["probabilities"] == 904320 and data["largest_error"] < 5e-12
    assert sorted(data["sector_sizes"].values()) == [1, 1, 11]
    assert data["returned"]["rank"] == [9, 10, 12]
    assert data["returned"]["joint_min"] > 0.004
    assert data["arrival_link_copied"]["rank"] == [4, 8, 8]
    assert data["arrival_link_copied"]["max_shift"] > 0.199
