"""Two-time native signed exchange and independently clocked receiver."""

import math

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_04.independent_release.flight import (
    is_active,
)

SWAP = np.eye(9).reshape(3, 3, 3, 3).transpose(1, 0, 2, 3).reshape(9, 9)
IDENTITY = np.eye(9)
SIGNS = tuple((IDENTITY + sign * SWAP) / 2 for sign in (-1, 1))
BALANCED = (IDENTITY - 1j * SWAP) / math.sqrt(2)


def corrected_turns(port, sector):
    """Calculate the forward Kraus block and separately construct the inverse fixture."""
    neighbor = min(b if a == port else a for a, b in law.LABELLING if port in (a, b))
    seam = port, neighbor
    a, b = law.port_vectors()[sector][list(seam)]
    block = slice(3 * sector, 3 * sector + 3)
    branches, discrepancy = {}, 0.0
    for positive, s in ((False, 0.0), (True, math.sqrt(2))):
        forward = law.seam_kraus(seam, s)[sector][block, block]
        rotor = law.THETA * (s * (a + b) / 4 + s**2 * np.cross(a, b) / 8)
        inverse = Rotation.from_rotvec(rotor).as_matrix()
        discrepancy = max(
            discrepancy, float(np.max(np.abs(inverse @ forward - np.eye(3))))
        )
        branches[positive] = np.kron(inverse, inverse) @ np.kron(forward, forward)
    if discrepancy > 1e-12:
        raise ArithmeticError(
            "independently set inverse pulse disagrees with the registered service"
        )
    return seam, branches, discrepancy


def terminal(ket, frame):
    rotated = np.kron(frame.conj().T, frame.conj().T) @ ket
    return np.abs(rotated.reshape(3, 3)) ** 2


def clone_signs(ket):
    norm = np.vdot(ket, ket).real
    joint = ket.reshape(3, 3)
    left = joint @ joint.conj().T / norm
    right = joint.T @ joint.conj() / norm
    return [(1 + np.trace(x @ x).real) / 2 for x in (left, right)]


def native(launch, between, frame, pulses):
    """Joint probabilities in first AB, second AA/BB/AB code, donor, receiver order."""
    table = np.zeros((2, 8, 3, 3))
    for first, project in enumerate(SIGNS):
        # Both separately prepared first self-sign pairs are identical pure stocks.
        ket = pulses[is_active(6 + first)] @ (project @ launch)
        if np.vdot(ket, ket).real < 1e-14:
            continue
        evolved = between @ ket
        plus_a, plus_b = clone_signs(evolved)
        for code in range(8):
            aa, bb, ab = [(code >> j) & 1 for j in (2, 1, 0)]
            weight = (plus_a if aa else 1 - plus_a) * (plus_b if bb else 1 - plus_b)
            final = pulses[is_active(code)] @ (SIGNS[ab] @ evolved)
            table[first, code] = weight * terminal(final, frame)
    return table


def coherent(launch, between, frame):
    return terminal(BALANCED @ between @ BALANCED @ launch, frame)


def counts(probabilities, rng, shots):
    if probabilities.min() < -2e-12 or abs(probabilities.sum() - 1) > 2e-11:
        raise ArithmeticError("joint instrument lost probability")
    p = np.maximum(probabilities.round(13), 0).ravel()
    p /= p.sum()
    return rng.multinomial(shots, p).reshape(probabilities.shape).tolist()
