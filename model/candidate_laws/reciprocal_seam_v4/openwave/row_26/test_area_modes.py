"""Independent packet geometry and a finite hidden-sign product check."""

import json
from itertools import combinations
from math import comb, log, pi, sqrt

import numpy as np
import pytest
from scipy.linalg import eigh

from . import area_modes as a
from . import signed_marks as sign


def test_direct_gram_central_differences_and_held_launch():
    k, rows = a.launch_menu()
    # The imaginary part vanishes by lag support and evenness, not by taking Re.
    gram = pi * rows @ sign.gram(k, k, sign.blank()) @ rows.T
    h = a.N * (np.roll(rows, -1, axis=1) - np.roll(rows, 1, axis=1)) / 2
    s = sign.ORIGIN + k / a.N
    forms = a.forms()
    np.testing.assert_allclose(gram, forms[0], atol=1e-12, rtol=0)
    assert np.linalg.eigvalsh(forms[0])[0] > 0.04
    for j in range(3):
        independent = pi / a.N * (h * s**j) @ h.T
        np.testing.assert_allclose(forms[j + 1], independent, atol=1e-9, rtol=0)
    # No training arm uses all four launch coefficients.
    mix = np.array([0.3, 1, -0.4, 0.7])
    np.testing.assert_allclose(
        a.measure(k, mix @ rows), mix @ forms @ mix, atol=1e-9, rtol=0
    )


def product(v, k):
    out = np.array([1.0])
    for _ in range(k):
        out = np.kron(out, v)
    return out


def lift(size, k):
    # Blank, then normalized symmetric one- and two-occupied-pair states.
    eye = np.eye(size + 1)
    basis = [product(eye[0], k)]
    for number in (1, 2):
        for local in eye[1:]:
            terms = []
            for marked in combinations(range(k), number):
                word = np.array([1.0])
                for j in range(k):
                    word = np.kron(word, local if j in marked else eye[0])
                terms.append(word)
            basis.append(np.sum(terms, axis=0) / sqrt(comb(k, number)))
    return np.column_stack(basis)


def test_sharpness_on_full_three_pair_product():
    k = 3
    obs = a.forms()
    r = 0.25
    levels, modes = eigh(a.entropy(obs, r), obs[0])
    p = r**2
    basis = lift(len(levels), k)
    np.testing.assert_allclose(basis.T @ basis, np.eye(9), atol=1e-14)
    eta0 = a.floor(levels, p, 1 / k)
    with pytest.raises(ValueError, match="exhausted"):
        a.effect(levels, p, eta0 - 0.001, k)
    for eta in (eta0, 150, 400):
        z = basis @ a.effect(levels, p, eta, k) @ basis.T
        assert np.linalg.eigvalsh(z)[0] > -1e-12
        assert np.linalg.eigvalsh(z)[-1] < 1 + 1e-12
        for x in (*np.eye(4), np.array([0.3, 1, -0.4, 0.7])):
            y = modes.T @ obs[0] @ x
            expected = -(x @ a.entropy(obs, r) @ x) / (4 * pi * eta)

            def slope(t):
                total = 0
                for sign_bit in (-1, 1):
                    single = np.r_[1, -1j * sign_bit * sqrt(t / k) * y]
                    psi = product(single / np.linalg.norm(single), k)
                    total += np.vdot(psi, z @ psi).real / 2
                return (total - p) / t

            dt = 1e-4
            assert abs(2 * slope(dt / 2) - slope(dt) - expected) < 1e-9


def test_scale_exclusion_and_receipt():
    saved = json.loads(a.OUT.read_text())
    replay = a.report()
    for key in ("packet_gram", "energy", "width_shift", "N"):
        np.testing.assert_allclose(saved[key], replay[key], atol=1e-10)
    for row, actual in zip(saved["rims"], replay["rims"], strict=True):
        for key in actual:
            np.testing.assert_allclose(row[key], actual[key], atol=1e-8, rtol=1e-9)
        assert row["eta_individual_arbitrary"] < 40
    inner = saved["rims"][0]
    levels = np.array(inner["entropy_per_unit_packet"])
    assert 42.135 < inner["eta_joint_infinite"] < 42.136
    p = 1 / 16 + 0.0001
    assert a.cost(levels - 1, p, 40) > 0.13 > 2 * p * (1 - p)
    assert inner["conditional_min_pairs_for_one_bit_each"] == 765
    p = 1 / 16
    for k in (764, 765):
        cost = a.cost(levels, p, k * log(2) / (4 * pi))
        assert (cost <= 2 * p * (1 - p) * (1 - 1 / k)) == (k == 765)
