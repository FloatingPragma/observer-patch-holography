"""Infer a six-label Bell probability from ordinary coherent two-port settings."""

from itertools import combinations
from math import sqrt

import numpy as np

LABELS = 6
PAIRS = tuple(combinations(range(LABELS), 2))


def ports(kraus, slots):
    """Simulate unconditional ports for a trace-decreasing success operation.

    Each Kraus matrix has six input columns. Its rows include every success
    slot, even a reported count different from the one being calibrated.
    """
    a = np.asarray(kraus, dtype=complex)
    slots = np.asarray(slots)
    if (
        a.ndim != 3
        or a.shape[2] != LABELS
        or slots.shape != (LABELS,)
        or len(np.unique(slots)) != LABELS
        or not np.all((0 <= slots) & (slots < a.shape[1]))
    ):
        raise ValueError("Need six input labels and six distinct target slots")
    if np.linalg.norm(a.reshape(-1, LABELS), 2) > 1 + 1e-12:
        raise ValueError("Success operation is not a contraction")
    passed = (abs(a) ** 2).sum((0, 1))
    b = a[:, slots, :]
    matched = (abs(b.diagonal(axis1=1, axis2=2)) ** 2).sum(0)
    joint = np.empty((len(PAIRS), 2, 2, 2))
    eye = np.eye(LABELS)
    for k, (i, j) in enumerate(PAIRS):
        for p, z in enumerate((1, 1j)):
            pair = (eye[i] + np.array([1, -1])[:, None] * z * eye[j]) / sqrt(2)
            amp = pair.conj() @ b @ pair.T
            # First index is the preparation sign, second the output sign.
            joint[k, p] = (abs(amp) ** 2).sum(0).T
    return passed, matched, joint


def decode(passed, matched, joint):
    """Return the mean success and the unconditional correct-slot Bell rate."""
    if (
        np.shape(passed) != (6,)
        or np.shape(matched) != (6,)
        or np.shape(joint) != (15, 2, 2, 2)
    ):
        raise ValueError("Incomplete calibration bank")
    signs = np.array([1, -1])
    cross = (signs @ np.asarray(joint) @ signs).sum()
    return float(np.mean(passed)), float((np.sum(matched) + cross / 2) / 36)


def lower(p, q, split, error, columns):
    """Unconditional monitored bound with the same absolute error per rate."""
    if error < 0 or columns <= 0:
        raise ValueError("Invalid error or challenge count")
    bell = max(0.0, q - 11 * error / 6)
    loss = p - q + 17 * error / 6
    challenge = split + error
    if min(loss, challenge) < 0:
        raise ValueError("Probabilities outside the error budget")
    amplitude = sqrt(bell) - sqrt(6 * loss) - sqrt(columns * challenge)
    return max(0.0, amplitude) ** 2
