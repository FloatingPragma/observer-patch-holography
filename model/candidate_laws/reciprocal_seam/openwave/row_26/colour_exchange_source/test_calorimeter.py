from collections import Counter
from fractions import Fraction
import json

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_26.colour_exchange_source import calorimeter as cal


def independent_words():
    words = []
    for green in range(10):
        for blue in range(10):
            if green != blue:
                word = [1] * 10
                word[green], word[blue] = 2, 3
                words.append(tuple(word))
    return words


def test_all_time_effects_against_sparse_word_evolution():
    words = independent_words()
    h = np.zeros((90, 90))
    launch = []
    exterior = []
    for j, word in enumerate(words):
        if word.index(3) == 5 and word.index(2) <= 2:
            launch.append(j)
        if word.index(3) == 4:
            exterior.append(j)
        for i in range(10):
            q = (i + 1) % 10
            changed = list(word)
            changed[i], changed[q] = changed[q], changed[i]
            h[j, j] += 0.5
            h[words.index(tuple(changed)), j] -= 0.5
    banks = json.loads((cal.HERE / "calorimeter.json").read_bytes())
    tomography = banks["receiver_tomography"]
    exact = [*tomography["effect_rows"], banks["held_source"]["held_effect"]]
    for t, row in zip([*tomography["dwells"], 5], exact, strict=True):
        u = expm_multiply(-1j * t * csr_matrix(h), np.eye(90)[:, launch])[exterior]
        e = u.conj().T @ u
        comps = [*e.diagonal().real, *e[np.triu_indices(3, 1)].real, *e[np.triu_indices(3, 1)].imag]
        np.testing.assert_allclose(comps, np.asarray(row) / cal.GRID, atol=1e-12, rtol=0)


def test_separated_arms_agree_on_arbitrary_adjacent_bond_meters():
    words = [w for w in independent_words() if w[5] == 3 and w.index(2) in (0, 2)]

    def reduced(sites, sign):
        matrix = Counter()
        for i, u in enumerate(words):
            for j, v in enumerate(words):
                if all(u[k] == v[k] for k in range(10) if k not in sites):
                    x = tuple(u[k] for k in sites)
                    y = tuple(v[k] for k in sites)
                    matrix[x, y] += sign**(i+j)
        return matrix

    for a in range(10):
        bond = (a, (a + 1) % 10)
        assert reduced(bond, 1) == reduced(bond, -1)
    assert reduced((0, 2), 1) != reduced((0, 2), -1)


def test_certified_receipt_and_finite_copy_forecast():
    result = cal.run()
    assert result == json.loads((cal.HERE / "calorimeter.json").read_bytes())
    local = result["local_work"]
    for row in local.values():
        reference = float(Fraction(row["exact_exchange"]))
        assert row["interval"][0] <= reference <= row["interval"][1]
    receiver = result["held_source"]
    for row in receiver["reconstructions"].values():
        assert row["interval"][0] < row["ideal_value"] < row["interval"][1]
    for (lo, hi), value in zip(receiver["feature_intervals"],
                                [1, 1, 1, 2, 0, 0, 0, -2, -2], strict=True):
        assert lo < value / 3 < hi
    true_held = receiver["reconstructions"]["held_blue_probability_at_5"]["ideal_value"]
    assert receiver["held_interval"][0] < true_held < receiver["held_interval"][1]


def test_positive_middle_site_attains_both_schur_endpoints():
    row = json.loads((cal.HERE / "calorimeter.json").read_bytes())["receiver_tomography"]["effect_rows"][1]
    populations = [sp.Rational(1, 3)] * 3
    a, b = sp.I / 6, 1 / sp.Integer(6)
    low, high = cal.compatible_blue_range(row, populations, a, b)
    e = row[4] + sp.I * row[7]
    for sign, target in [(-1, low), (1, high)]:
        z = sp.I / 12 + sign * e / (4 * abs(e))
        rho = sp.Matrix([[populations[0], a, z], [a.conjugate(), populations[1], b],
                         [z.conjugate(), b, populations[2]]])
        assert sp.simplify(rho.det()) == 0
        assert np.min(np.linalg.eigvalsh(np.array(rho, complex))) > -1e-14
        features = [*populations, *(2*sp.re(v) for v in (a, z, b)), *(2*sp.im(v) for v in (a, z, b))]
        assert sp.simplify(sp.Matrix(row).dot(sp.Matrix(features)) / cal.GRID - target) == 0
