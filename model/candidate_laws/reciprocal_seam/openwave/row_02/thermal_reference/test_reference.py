"""Independent grounded cut solve, signed path and oscillator transition."""

from itertools import combinations
import json
from math import prod

import numpy as np
from scipy.linalg import expm
import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import (
    ElectricField,
    repair_terms,
    swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.thermal_reference import (
    measure as m,
)

R = json.loads(m.OUT.read_text())
FACES = R["faces"]
SITES = sorted(set(sum(FACES, [])))
RIMS = [list(zip(face, face[1:] + face[:1])) for face in FACES]
EDGES = sorted({tuple(sorted(e)) for loop in RIMS for e in loop})
CUT = [[int(a == x) - int(b == x) for a, b in EDGES] for x in SITES]
LOOPS = [[int(e in f) - int(e[::-1] in f) for e in EDGES] for f in RIMS]
SOLVE = sp.Matrix(CUT[:-1] + LOOPS).inv()


def cost(lower, colours):
    q = [-3 if x in lower else int(x in colours) for x in SITES]
    assert sum(q) == 0
    gradient = SOLVE * sp.Matrix(q[:-1] + [0] * 3)
    return gradient.dot(gradient) / 36


def test_four_words_and_copy_count():
    assert m.run() == R
    assert R["run"] == "level202-r7904" and R["lead"] == 79044661257994
    assert sp.Rational(R["per_resolved_word"]) == sp.Rational(1, 7**13)
    colours = {644, 666, 691, 996, 998, 1016}
    for name, expected in R["stationary_by_lower_pair"].items():
        assert str(cost(list(map(int, name.split(","))), colours)) == expected
    assert R["gibbs_log_ratio_per_beta"] == "1/7" and R["prior_cross_ratio"] == "1"
    sites = set(SITES) - {644}
    prices = {a: cost(a, sites - set(a)) for a in combinations(sorted(sites), 3)}
    for side in ("high", "low"):
        assert [str(prices[tuple(a)]) for a in R[side + "_lowers"]] == R[
            side + "_stationary"
        ]
    spread = max(prices.values()) - min(prices.values())
    assert len(prices) == 220 and spread == sp.Rational(95, 63) < 4 * sp.sqrt(2) / 3
    assert sp.Rational(R["joint_drop"]) == sp.Rational(16, 7) > 4 * sp.sqrt(2) / 3


def test_native_swaps_and_number_counter():
    # Distinguish all three colours. Replay both orientations from zero change.
    loops = np.array(LOOPS)
    k, v = np.linalg.eigh(loops @ loops.T)
    np.testing.assert_allclose(k, [4, 7, 7])
    np.testing.assert_allclose(np.linalg.eigvalsh(loops.T @ loops)[:12], 0, atol=1e-13)
    omega = np.sqrt(k * (1 - k / 36))
    assert omega[0] < 3 * np.arccos(1 - k[0] / 18) < 16 / 7
    a = np.diag(np.sqrt(np.arange(1, 18)), 1)
    path = [
        (998, 665),
        (665, 667),
        (667, 666),
        (666, 689),
        (666, 667),
        (667, 665),
        (665, 998),
    ]
    chances = []
    for i, high in enumerate(R["high_lowers"]):
        word = {
            x: 0 if x == 644 else 5 if x in high else 1 + j % 3
            for j, x in enumerate(SITES)
        }
        field = ElectricField(EDGES)
        before = word.copy()
        for start, end in path:
            term = swap_term(word[start], word[end], field.read(start, end))
            word[start], word[end] = term.left, term.right
            field.apply_term(start, end, term)
        assert word == {**before, 689: before[998], 998: before[689]}
        assert [x for x in SITES if word[x] == 5] == R["low_lowers"][i]
        for x, y in EDGES:
            assert len(repair_terms(word[x], word[y])) == 1
        w = [float(field.read(*e)) for e in EDGES]
        weights = ((v.T @ loops @ w) ** 2 / k) / (36 * omega)
        for j, q in enumerate(weights):
            rotation = expm(np.sqrt(q) * (a.T - a))
            target = int(i == j == 0)
            assert abs(rotation[0, target] ** 2 - rotation[target, 0] ** 2) < 1e-14
            chances.append(rotation[target, 0] ** 2)
        assert abs(np.dot(omega, weights) - 16 / 21) < 1e-13
    assert abs(prod(chances) - R["one_slow_on_first_only_given_high_ground"]) < 1e-12
