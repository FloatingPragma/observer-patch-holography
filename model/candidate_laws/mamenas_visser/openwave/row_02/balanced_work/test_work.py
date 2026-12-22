"""Cross-check the finite work instrument and controls with independent constructions."""

import gzip
import json
import math

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser.openwave.row_02.balanced_work import (
    headline,
    measure,
)


def test_nine_exact_standards_reconstruct_the_signed_material_work():
    rng = np.random.default_rng(50415)
    unitary, _ = np.linalg.qr(
        rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
    )
    probabilities = {
        name: abs(unitary @ ray) ** 2 for name, ray in measure.pilots().items()
    }
    candidate = np.array(headline.reconstruct(probabilities))
    expected = unitary.conj().T @ measure.LEVEL @ unitary - measure.LEVEL
    assert np.allclose(candidate, expected, rtol=0, atol=1e-12)


def test_retained_comparison_preserves_total_material_work_before_every_rotation_in_mean():
    rng = np.random.default_rng(50515)

    def random_mixed():
        a = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
        d = a @ a.conj().T
        return d / np.trace(d)

    donor, store = random_mixed(), random_mixed()
    pair = np.kron(donor, store)
    energy = np.kron(measure.LEVEL, np.eye(3)) + np.kron(np.eye(3), measure.LEVEL)
    start = np.trace(energy @ pair).real
    unpaid = 0.0
    after = 0.0
    for code in range(8):
        p = measure.previous.PROJECTIONS[code & 1]
        branch = measure.capacity.prior_signs(donor, store, code) * p @ pair @ p
        turn = measure.previous.turn((1, 0), 1, headline.active(code))
        pair_turn = np.kron(turn, turn)
        signed = turn.conj().T @ measure.LEVEL @ turn - measure.LEVEL
        unpaid += np.trace(
            (np.kron(signed, np.eye(3)) + np.kron(np.eye(3), signed)) @ branch
        ).real
        after += np.trace(energy @ pair_turn @ branch @ pair_turn.conj().T).real
    assert abs(unpaid - (after - start)) < 1e-12
    assert abs(unpaid) > 1e-5


def test_sufficiently_broad_store_preserves_compensated_return_up_to_inverse_width():
    unitary = measure.previous.turn((1, 0), 1, True)
    ray = np.array([1, -1j, 2]) / math.sqrt(6)
    target = unitary @ ray
    terms = {}
    for m in range(3):
        for n in range(3):
            delta = n - m
            terms[delta] = (
                terms.get(delta, 0) + np.conj(target[m]) * unitary[m, n] * ray[n]
            )

    def visibility(width):
        return sum(
            z * np.conj(t) * max(0.0, 1 - abs(k - j) / width)
            for k, z in terms.items()
            for j, t in terms.items()
        ).real

    assert 0.1 < visibility(1) < 1 - 1e-4
    assert abs(17 * (1 - visibility(17)) - 65 * (1 - visibility(65))) < 1e-12


def test_work_bank_mutation_keeps_every_booking_and_is_detected():
    records = json.loads(
        gzip.decompress((measure.HERE / "records.json.gz").read_bytes())
    )
    cuts = records["stations"][0]["4"]["orders"]["forward"]["LL"]
    for i, original in enumerate(cuts):
        changed = {}
        for label, count in original:
            code, measure_index = divmod(label, 10)
            wrong = code * 10 + (9 if measure_index == 9 else 0)
            changed[wrong] = changed.get(wrong, 0) + count
        cuts[i] = list(changed.items())
    with pytest.raises(ValueError, match="independent terminal measurement"):
        headline.analyse(records)
