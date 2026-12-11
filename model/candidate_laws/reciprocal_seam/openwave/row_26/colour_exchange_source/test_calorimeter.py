from collections import Counter
from fractions import Fraction
import json
from math import ceil, log, sqrt

import numpy as np
from scipy.linalg import expm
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


def test_seeded_sampling_reproduces_the_deposit():
    result = cal.run()
    assert result == json.loads((cal.HERE / "calorimeter.json").read_bytes())


def test_exact_source_meter_and_rounded_receiver_predictions():
    data = json.loads((cal.HERE / "calorimeter.json").read_bytes())
    fixed = dict(sites_0_1_even="3/2", sites_0_1_odd="5/2", sites_0_2_even="2",
                 sites_0_2_odd="2", held_three_site_source="5/3")
    for label, amount in fixed.items():
        work = data["local_work"][label]
        assert sum(map(Fraction, work["odd_probability_by_bond"])) == Fraction(amount)
        assert Fraction(work["exact_exchange"]) == Fraction(amount)
    B = sp.Matrix(data["receiver_tomography"]["effect_rows"]) / 10**12
    inverse = B.inv()
    bound = max(sum(map(abs, inverse.row(i))) for i in range(9))
    assert ceil(bound) == data["receiver_tomography"]["inverse_infinity_norm_upper"]
    assert 9*bound/10**12 < 1
    psi = sp.Matrix([1, 1, sp.I])
    rho = psi * psi.conjugate().T / 3
    upper = [rho[a, b] for a, b in ((0, 1), (0, 2), (1, 2))]
    f = sp.Matrix([*rho.diagonal(), *(2*sp.re(z) for z in upper), *(2*sp.im(z) for z in upper)])
    held = data["held_source"]
    assert [round(float(p), 10) for p in B*f] == held["computed_bank_probabilities_rounded_to_10_places"]
    t5 = sp.Matrix(held["held_effect"])/10**12
    assert round(float(t5.dot(f)), 10) == held["reconstructions"]["held_blue_probability_at_5"]["ideal_value"]
    assert abs(float(t5.dot(f))-.1092063352) < 1e-10
    even, odd = data["separated_parity_control"]["even_odd_blue_probabilities"]
    assert odd-even > .0326 + 4/10**12


def test_source_pulses_and_work_transducer_on_every_colour_pair():
    v = np.eye(3)[:, 0]
    for (a, b), t in (((0, 1), 2*np.arccos(1/np.sqrt(3))), ((1, 2), np.pi/2)):
        odd = (np.eye(3)[:, a]-np.eye(3)[:, b])/np.sqrt(2)
        v = expm(-1j*t*np.outer(odd, odd)) @ v
    v[1:] *= np.exp(-1j*np.pi/4)
    np.testing.assert_allclose(v/v[0], [1, 1, 1j], rtol=0, atol=1e-14)

    # Isolate one nine-word bond and its two-level store. In every
    # unlike-colour sector exchange |odd,empty> with |even,raised>.
    matter, store = np.eye(9), np.eye(2)
    parity, interaction = np.zeros((9, 9)), np.eye(18)
    for a, b in ((0, 1), (0, 2), (1, 2)):
        forward, backward = matter[:, 3*a+b], matter[:, 3*b+a]
        odd, even = (forward-backward)/np.sqrt(2), (forward+backward)/np.sqrt(2)
        difference = np.kron(odd, store[:, 0])-np.kron(even, store[:, 1])
        interaction -= np.outer(difference, difference)
        parity += np.outer(odd, odd)
    total = np.kron(parity, store) + np.kron(matter, np.diag([0, 1]))
    np.testing.assert_allclose(interaction.T @ interaction, np.eye(18), rtol=0, atol=1e-14)
    np.testing.assert_allclose(interaction @ total, total @ interaction, rtol=0, atol=1e-14)
    raised_from_empty = interaction[1::2, ::2]
    np.testing.assert_allclose(raised_from_empty.T @ raised_from_empty, parity, rtol=0, atol=1e-14)


def test_sampling_intervals_propagate_systematic_and_weighted_errors():
    data = json.loads((cal.HERE / "calorimeter.json").read_bytes())
    held = data["held_source"]
    tomography = data["receiver_tomography"]
    n = data["shots_per_bank"]
    grid = tomography["denominator"]
    # Independent formula, with one failure budget 1/2000 per interval.
    # Compare the constructed endpoints regardless of whether a draw covered.
    def endpoints(center, variance, numerical, reported):
        half = sqrt(variance * log(4000)/(2*n)) + numerical
        low, high = reported
        assert 0 <= center-half-low < 1.01e-7
        assert 0 <= high-(center+half) < 1.01e-7

    for row in data["local_work"].values():
        endpoints(sum(row["raised_counts"])/n, 10, 0, row["interval"])
    parity = data["separated_parity_control"]
    even, odd = parity["counts"]
    endpoints((even-odd)/n, 2, 4/grid, parity["even_minus_odd_interval"])
    endpoints(held["held_count"]/n, 1, 9/grid, held["held_interval"])
    inverse = np.linalg.inv(np.array(tomography["effect_rows"])/grid)
    estimates = np.array(held["tomography_counts"])/n
    for w, reported in zip(inverse, held["feature_intervals"], strict=True):
        endpoints(w @ estimates, w @ w, 9/grid * sum(abs(w)), reported)
    targets = {"all_bond_exchange": (np.array([0, 0, 0, -1, 0, -1, 0, 0, 0])/2, 2),
               "held_blue_probability_at_5": (np.array(held["held_effect"])/grid, 0)}
    for label, (target, offset) in targets.items():
        w = target @ inverse
        record = held["reconstructions"][label]
        np.testing.assert_allclose(w, record["weights"], atol=5.1e-11, rtol=0)
        endpoints(offset + w @ estimates, w @ w, 9/grid*(1+sum(abs(w))), record["interval"])
    assert len(data["local_work"]) + 2 + len(held["feature_intervals"]) + len(targets) == 18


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
