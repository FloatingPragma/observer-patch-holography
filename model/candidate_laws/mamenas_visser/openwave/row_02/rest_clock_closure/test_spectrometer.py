"""Independent checks against phase-path amplitudes, including zero-visibility inputs."""

import math

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser import candidate as law
from .instrument import (
    BALANCED,
    SIGNS,
    SWAP,
    coherent,
    corrected_turns,
    native,
    terminal,
)


def unitary(rng):
    z = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    q, _ = np.linalg.qr(z)
    return q


@pytest.mark.parametrize("input_kind", ["complex", "cold", "axial", "upper", "mixture"])
def test_path_formula(input_kind):
    rng = np.random.default_rng(831)
    for _ in range(5):
        frame = unitary(rng)
        donor_phase, receiver_phase = rng.uniform(-math.pi, math.pi, size=(2, 3))
        left = (frame * np.exp(1j * donor_phase)) @ frame.conj().T
        right = (frame * np.exp(1j * receiver_phase)) @ frame.conj().T
        residents = {
            "cold": frame[:, 0],
            "axial": frame[:, 1],
            "upper": frame[:, 2],
            "complex": unitary(rng)[:, 0],
        }
        # An independently randomized mixed source is tested as a recorded classical mixture.
        population = np.zeros(3)
        source_ensemble = (
            [(0.36, residents["complex"]), (0.64, residents["upper"])]
            if input_kind == "mixture"
            else [(1, residents[input_kind])]
        )
        signed = np.zeros((2, 2, 3, 3))
        comparator = np.zeros((3, 3))
        for prob, original in source_ensemble:
            initial = np.kron(original, frame[:, 0])
            between = np.kron(left, right)
            full = native(initial, between, frame, {False: np.eye(9), True: np.eye(9)})
            signed[:, 0] += prob * full[:, ::2].sum(axis=1)
            signed[:, 1] += prob * full[:, 1::2].sum(axis=1)
            comparator += prob * coherent(initial, between, frame)
            population += prob * abs(frame.conj().T @ original) ** 2
        assert np.allclose(signed.sum(), 1, atol=1e-13)
        for k in (1, 2):
            delta = (
                donor_phase[k] - donor_phase[0] - receiver_phase[k] + receiver_phase[0]
            )
            c = math.cos(delta)
            for s in range(2):
                for t in range(2):
                    expected = population[k] * (1 + (1 if s == t else -1) * c) / 8
                    assert np.allclose(
                        [signed[s, t, 0, k], signed[s, t, k, 0]], expected, atol=5e-13
                    )
            assert np.isclose(comparator[0, k], population[k] * (1 + c) / 2, atol=5e-13)
        assert np.isclose(signed[:, :, 0, 0].sum(), population[0], atol=5e-13)


def test_compensator_independent_of_sector_and_orientation():
    for port in range(12):
        for sector in (0, 1):
            _, branches, mismatch = corrected_turns(port, sector)
            assert mismatch < 2e-14
            assert np.allclose(branches[True], np.eye(9), atol=3e-14)
            assert np.allclose(branches[False], np.eye(9), atol=1e-15)


def test_full_basis_single_contact_and_unread_instrument_identity():
    rng = np.random.default_rng(771)
    tensor = np.kron(unitary(rng)[:, 0], unitary(rng)[:, 0])
    density = np.outer(tensor, tensor.conj())
    recorded = sum(p @ density @ p.conj().T for p in SIGNS)
    assert np.allclose(recorded, (density + SWAP @ density @ SWAP) / 2)
    frame = unitary(rng)
    for k in range(3):
        joint = np.kron(frame[:, k], frame[:, 0])
        assert np.allclose(
            sum(terminal(p @ joint, frame) for p in SIGNS),
            terminal(BALANCED @ joint, frame),
        )


def test_offset_leaves_every_history_probability():
    rng = np.random.default_rng(421)
    frame = unitary(rng)
    original = unitary(rng)[:, 0]
    mid = np.kron(unitary(rng), unitary(rng))
    s = 1
    block = slice(3 * s, 3 * s + 3)
    v = law.seam_kraus((0, 1), math.sqrt(2))[s][block, block]
    turns = {False: np.eye(9), True: np.kron(v, v)}
    pair = np.kron(original, frame[:, 0])
    assert np.allclose(
        native(pair, mid, frame, turns),
        native(pair, np.exp(0.91j) * mid, frame, turns),
        atol=3e-13,
    )
