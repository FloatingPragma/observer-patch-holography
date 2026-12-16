"""Independent local operator and first-arrival checks for the two terminal questions."""

import json
from fractions import Fraction as F
from itertools import product

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import breakup_window as b


def test_weights_and_cuts():
    data = b.report()
    assert data == json.loads(b.OUT.read_text())
    assert data["twice_kernel"] == [7] * 13
    # Independent shortest-distance assignment of all ten gap indices.
    for key, targets in [("gap_3_or_6", (3, 6)), ("gap_6", (6,))]:
        d = [min(abs(i - j) for j in targets) for i in range(10)]
        assert F(data[key]["floor"]) == 1 / sum(F(91, 2) ** x for x in d)
        assert len(data[key]["stop_weights"]) == 1 + 12 * max(d)
    for m in (1, 2):
        for u in range(m + 1):
            assert (-3 * (m - 1) + 6 - u) % 4 != 0
    assert (-3 + 3) % 4 == 0  # P can screen the other gap.


def test_local_gate_and_either_time_direction():
    w2 = F(11, 14) ** 2 + F(1, 6) ** 2
    assert (F(157, 200) * (1 - w2 / 6)) ** 2 > F(24, 49)
    # Take every relative order of three registered contacts. Test the
    # projector inequality on all coherent inputs of a four-site sector.
    sec = Sector([(0, 1), (1, 2), (2, 3)], {0: 1, 1: 0, 2: 5, 3: 0}, [1, 1, -2])
    left = np.diag([int(w[0] and w[2] and not w[1]) for w in sec.words])
    right = [
        np.diag(
            [
                int(w[y] and not w[y + 1] and sum(v != 0 for v in w[:y]) == 1)
                for w in sec.words
            ]
        )
        for y in range(3)
    ]
    for phases in product(range(7), repeat=3):
        if phases[0] == phases[1] or phases[1] == phases[2]:
            continue
        if sorted(set(phases)) not in ([0, 2, 6], [0, 6]):
            continue
        U = [
            expm(-1j * sec._generator([i for i, a in enumerate(phases) if a == p]))
            for p in range(7)
        ]
        for t in range(7):
            step = {t: np.eye(len(sec.words))}
            for a in range(6):
                step[t + a + 1] = U[(t + a) % 7] @ step[t + a]
                step[t - a - 1] = U[(t - a - 1) % 7].conj().T @ step[t - a]
            residual = (
                sum(
                    w * step[s].conj().T @ right[y] @ step[s]
                    for y, s, w in b.charges(phases, 2, t)
                )
                - 2 * left
            )
            assert np.linalg.eigvalsh(residual)[0] > -1e-12


def test_front_and_missing_activation():
    sites, phases = b.route()
    assert sites[449] == 1557804864
    assert b.front(phases) == [[4, 446, 447], [9, 447, 448], [15, 448, 449]]
    for withheld in (False, True):
        words = {tuple(range(447, 456))}
        for t in range(15):
            for i, p in enumerate(phases):
                if p != t % 7 or (withheld and i == 448 and t == 14):
                    continue
                words |= {
                    tuple(
                        sorted(i + (i + 1 - x) if x in (i, i + 1) else x for x in word)
                    )
                    for word in words
                    if i in word or i + 1 in word
                }
            for word in words:
                assert (word[3] - word[2] > 1) == (449 not in word)
                assert word[6] - word[5] == 1
            assert any(449 not in w for w in words) == (t == 14 and not withheld)
