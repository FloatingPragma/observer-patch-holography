"""Independent small rail-word check of both charge signs and the open clock."""

from itertools import product
import json

import numpy as np
import pytest
from scipy.linalg import expm, schur

from model.candidate_laws.contrast_memory_spherical_v1 import law

from ..apparatus import Guide, aperture
from . import measure


def native_contact(words, left, right):
    lookup = {word: i for i, word in enumerate(words)}
    local = law.seam_term(8)
    result = np.zeros((len(words), len(words)))
    for j, word in enumerate(words):
        a, b = word[left], word[right]
        column = law.SRC.index((a, b))
        result[j, j] = local[column, column]
        if a != b:
            out = list(word)
            out[left], out[right] = b, a
            result[lookup[tuple(out)], j] = local[law.SRC.index((b, a)), column]
    return result


def closed_cycle(words, dwell, source_duty):
    size = len(words[0])
    intra = sum(native_contact(words, i, i + 1) for i in range(0, size, 2))
    diag = law.seam_term(8).diagonal()
    links = np.array(
        [
            sum(
                (source_duty if j == 1 else 1) * diag[law.SRC.index(word[j : j + 2])]
                for j in range(1, size - 1, 2)
            )
            for word in words
        ]
    )
    # These scalar phases cancel in every detector transition.
    a = expm(-1j * measure.DELTA * (intra - intra[0, 0] * np.eye(len(words))))
    b = np.exp(-1j * dwell * (links - links.mean()))
    return b[:, None] * a


def full_clock(u, words, theta):
    tri, v = schur(u, output="complex")
    phase = -np.angle(tri.diagonal())
    argument = theta - (phase[None, :] - phase[:, None])
    phase_pulse = np.diag([word[-2] - 1 for word in words])
    return v @ ((v.conj().T @ phase_pulse @ v) * aperture(argument, 2048)) @ v.conj().T


def rail_word_comparison(kind, target, inspect_parent=True):
    n = 4
    native = Guide(n, "native", 0.5)
    dwell = native.period - measure.DELTA
    words = [
        tuple(x for bit in bits for x in (2 - 2 * bit, 2 * bit))
        for bits in product((0, 1), repeat=n)
    ]
    reference = closed_cycle(words, dwell, 0)
    tri, frame = schur(reference, output="complex")
    cold = frame[:, np.argmin(-np.angle(tri.diagonal()))]
    if kind == "parent":
        cold = cold * np.array([word[0] - 1 for word in words])
    elif kind == "packet":
        cold = cold * np.array([word[2] - 1 for word in words])
    incoming = np.linalg.matrix_power(closed_cycle(words, dwell, 0.5), 4 * n) @ cold
    left, right = 2 * n - 5, 2 * n - 4
    exposed = words.copy()
    for word in words:
        changed = list(word)
        changed[left], changed[right] = word[right], word[left]
        if tuple(changed) not in words:
            exposed.append(tuple(changed))
    outgoing = np.zeros(len(exposed), complex)
    outgoing[: len(words)] = incoming
    contact = native_contact(exposed, left, right)
    outgoing = np.exp(1j * dwell * contact.diagonal()) * (
        expm(-1j * dwell * contact) @ outgoing
    )
    lookup = {word: i for i, word in enumerate(exposed)}
    swap = [lookup[(word[1], word[0], *word[2:])] for word in exposed]
    result = []
    for sign in (1, -1) if inspect_parent else (None,):
        selected = outgoing if sign is None else (outgoing + sign * outgoing[swap]) / 2
        law = []
        for charge in measure.SIGNS:
            at = [i for i, word in enumerate(exposed) if sum(word[-4:]) - 4 == charge]
            branch = selected[at]
            bank = [exposed[i] for i in at]
            assert all(sum(word[:-4]) - 2 * (n - 2) == -charge for word in bank)
            tag = full_clock(
                closed_cycle(bank, dwell, 0.5), bank, target * native.period
            )
            pass_weight = float(np.linalg.norm(tag @ branch) ** 2)
            law.append([pass_weight, float(np.linalg.norm(branch) ** 2) - pass_weight])
        result.append(law)
    return np.asarray(result)


def test_real_rail_words_match_the_complete_outcome_law():
    g = Guide(4, "native", 0.5)
    charged_gap = measure.signed_clock(1, g.period - measure.DELTA, None)[1] / g.period
    for kind in ("parent", "sham", "packet"):
        for target in (g.phi[0] / g.period, charged_gap):
            direct = rail_word_comparison(kind, target)
            data = measure.one_arm(4, "native", 0.5, kind, target, 0.097)
            usual = np.asarray(
                [row["original_probabilities"] for row in data["parent_records"]]
            )
            np.testing.assert_allclose(direct, usual, atol=3e-12, rtol=0)
            without_level = rail_word_comparison(kind, target, inspect_parent=False)
            np.testing.assert_allclose(
                without_level[0, 1, 0],
                data["uninspected_parent_zero_charge_tag"]["light_port_probability"],
                atol=3e-12,
                rtol=0,
            )
            if target == charged_gap:
                assert min(direct.sum(axis=0)[[0, 2], 0]) > 1e-9


def test_inconsistent_charge_record_is_rejected():
    charge = measure.charge_support(23, measure.pointer_columns())
    minus, zero, plus = charge["pointer_charge_records"]
    assert measure.check_charge_balance(minus) == (-2, 2)
    assert measure.check_charge_balance(zero) == (0, 0)
    assert measure.check_charge_balance(plus) == (2, -2)
    corrupt = dict(minus, outside_neighbor=0)
    with pytest.raises(ValueError, match="signed records do not balance"):
        measure.check_charge_balance(corrupt)


def test_signed_records_use_the_light_clock_in_the_actual_long_guide():
    receipt = json.loads((measure.HERE / "results.json").read_text())
    panel = receipt["instrument"]["panels"]["45"]["arms"]["decay"]
    targets = measure.probability_bank(panel)[0, [0, 2]]
    assert np.all(targets > 0)
    counts = np.asarray(receipt["samples"]["draws"]["45"]["decay"])
    assert np.all(counts[0, [0, 2], 0] > 0)
