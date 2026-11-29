"""Two-endpoint operators for relocation and an independently calibrated eraser."""

import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law


def embed(v, sector):
    out = np.zeros(6, complex)
    out[3 * sector : 3 * sector + 3] = v
    return out


def compare(edge, a, b, arm):
    """Full sign/sector branches as coefficient arrays on the two six-level ports."""
    initial = np.outer(a, b)
    results = []
    for sign in (1, -1):
        tested = (initial + sign * initial.T) / 2
        branch = tested if arm == "retained" else np.linalg.norm(tested) * initial
        operators = law.seam_kraus(edge, 0.0 if sign == 1 else math.sqrt(2))
        undo = operators[1][3:, 3:].conj().T
        for i in range(2):
            for j in range(2):
                if arm == "exchange":
                    output = (operators[j] @ branch @ operators[i].T).T
                else:
                    output = operators[i] @ branch @ operators[j].T
                probability = float(np.vdot(output, output).real)
                # With coefficients T_ab the receiver's marginal is T^T conjugate(T).
                dst = (output.T @ output.conj())[3:, 3:]
                results.append((sign, i, j, probability, undo @ dst @ undo.conj().T))
    if abs(sum(r[3] for r in results) - 1) > 2e-12:
        raise ArithmeticError("Incomplete sign/sector bank")
    return results


def receiver(branches):
    hit = sum(r[3] for r in branches if r[1:3] == (0, 1))
    if hit == 0:
        return hit, np.zeros((3, 3), complex)
    rho = sum(r[4] for r in branches if r[1:3] == (0, 1)) / hit
    if not np.isclose(np.trace(rho), 1):
        raise ArithmeticError("Unnormalized arriving stock")
    return hit, rho


def hand_bins(rho, frame, admit):
    sub = frame.conj().T @ rho @ frame
    weight = (sub[0, 0] + sub[1, 1]).real
    z = 2 * sub[0, 1]
    return [
        [
            admit * (weight + val) / 2,
            admit * (weight - val) / 2,
            admit * (1 - weight),
            1 - admit,
        ]
        for val in (z.real, z.imag)
    ]


def eraser(weights, offsets, centre):
    """Exact permutation of six material levels times an independently read 4-level store."""
    addresses = np.arange(24).reshape(6, 4)
    permutation = addresses.copy()
    for j in range(3):
        occupied, emitted = (3 + j, 0), (0, 1 + j)
        permutation[occupied], permutation[emitted] = (
            addresses[emitted],
            addresses[occupied],
        )
    pointer = np.r_[0.0, centre + offsets]
    if min(pointer[1:]) <= 0:
        raise ValueError("A radiation bin must have positive calibrated energy")
    material = np.r_[np.zeros(3), centre + offsets]
    levels = (material[:, None] + pointer).ravel()
    before = np.zeros((6, 4), complex)
    before[3:, 0] = weights
    after = before.ravel()[permutation].reshape(6, 4)
    if not np.array_equal(np.sort(permutation.ravel()), np.arange(24)):
        raise ArithmeticError("Emission coupling is not unitary")
    if not np.allclose(after[0, 1:], weights) or np.linalg.norm(after[1:]) > 1e-13:
        raise ArithmeticError(
            "The optical capture lost its source or left occupied material"
        )
    if not np.array_equal(levels, levels[permutation.ravel()]):
        raise ArithmeticError("The eraser failed global energy balance")
    return pointer, np.abs(after[0]) ** 2
