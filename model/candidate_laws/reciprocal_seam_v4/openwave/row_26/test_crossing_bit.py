"""Independent checks on the neutral two-holder readout."""

from fractions import Fraction as Fr
from itertools import product
import json
from math import isclose, pi

import numpy as np

from . import crossing_bit as cb


def test_factorization_and_projectors():
    assert cb.certificate() == json.loads(cb.OUT.read_text())["exact"]
    for u, v in product((Fr(0), Fr(1, 4), Fr(1)), repeat=2):
        e = (u + 5 * v) / 6
        for c, b in [(Fr(1, 51), Fr(-1, 35)), (Fr(-1, 10), Fr(1, 20)), (0, 0)]:
            probabilities = [
                k + z
                for k, z in zip(
                    (Fr(1, 5), Fr(1, 5), Fr(3, 10), Fr(3, 10)), cb.response(c, b)
                )
            ]
            p = sum(x * y for x, y in zip((e, e, v, u), probabilities))
            assert p == v + (u - v) * cb.bit_probability(Fr(c), Fr(b))
    # Any local projective outcome preserving upper count has integer
    # equal-sector population and integer rank on the unequal block.
    for eq, rank in product(range(3), repeat=2):
        v = Fr(3 * eq - rank, 4)
        u = rank - v
        if 0 <= v <= 1 and 0 <= u <= 1:
            assert u == v


def test_independent_reductions_and_hidden_control():
    directions = cb.launch_directions()
    assert np.linalg.norm(directions["W+N"] - directions["W"]) > 0.99
    # Expand in the full six-slot product basis, then trace four places.
    embedding = np.eye(64)[[int("".join(str(i // 4) for i in w), 2) for w in cb.WORDS]]
    r = np.eye(4)
    r[1:3, 1:3] = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    for label, x in directions.items():
        for u in (cb.ID, cb.B):
            z = embedding.T @ u @ x @ u.conj().T @ embedding
            for j in (1, 3):
                m = z.reshape(2**j, 4, -1, 2**j, 4, 2 ** (4 - j))
                panel = r @ np.einsum("abcadc->bd", m) @ r.T
                assert np.max(abs(panel - np.diag(panel.diagonal()))) < 1e-11
                a, s, o = panel[0, 0], panel[1, 1], panel[2, 2]
                assert abs(a - panel[3, 3]) < 1e-11
                assert abs(o + a / 3 - np.vdot(cb.Q, x) / 6) < 1e-11
                if label == "R":
                    assert abs(o - 0.5) < 1e-11 and abs(s - 0.5) < 1e-11


def test_count_control():
    info = json.loads(cb.OUT.read_text())
    assert len(info["samples"]) == 28
    tol = info["simultaneous_99_error_per_difference"]
    n = info["copies_per_panel"]
    assert tol < 2.42e-5
    fresh = cb.experiments()["samples"]
    for row, other in zip(info["samples"], fresh, strict=True):
        assert row["arm"] == other["arm"]
        assert isclose(row["price"], other["price"], abs_tol=1e-13)
        assert all(sum(z[:4]) == n and 0 <= z[4] <= sum(z[:2]) for z in row["panels"])
        delta = sum(k * (z[3] + z[4]) for k, z in zip((-1, 1), row["panels"])) / n
        assert delta == row["bit"]
        assert abs(3 * pi * delta / 4 - row["price"]) < 3 * pi * tol / 4
        if row["arm"] == "R":
            assert delta > 5 * tol and abs(row["half_equal"]) < tol
            assert row["modular"]["three_labels"] > 0 > row["modular"]["four_labels"]
        if row["arm"] == "N":
            assert abs(delta) < tol
