"""Native pulse tests with every refusal and an independently ruled finite battery."""

import math
from itertools import permutations

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_02.acquisition import (
    histogram,
    projector,
)
from model.candidate_laws.mamenas_visser.openwave.row_05.instrument import (
    active_probability,
)
from model.executable_model import cell

SHOTS = 2**28
LOG = math.log(2 * 32768 / 0.01)
LEVELS = np.array([0, 1, -1])  # Axial, positive, negative.
RUNG = 1 / 8  # Fixed external energy unit, independent of all four material gaps.
CENTER = 3
D = 7


def preparations(raw, frame):
    keep = abs(frame.conj().T @ raw) ** 2
    tilt = np.roll(np.eye(3), 1, axis=0)
    tracial = np.eye(3) / 3
    return {
        "unfiltered": (projector(raw), 1.0),
        "axial": (projector(frame[:, 0]), keep[0]),
        "lowest": (projector(frame[:, 2]), keep[2]),
        "upper": (projector(frame[:, 1]), keep[1]),
        "tracial": (tracial, 1.0),
        "tilted_real": (projector(tilt @ raw), 1.0),
        "tilted_circular": (projector(tilt @ frame[:, 2]), keep[2]),
        "heated_lowest": ((projector(frame[:, 2]) + tracial) / 2, keep[2]),
    }


def gates(port, frame, weak):
    data = {"idle": np.eye(3)}
    for q in sorted(cell().neighbours[port]):
        for tag, s, n in (("posted", weak, 1), ("five_strong", math.sqrt(2), 5)):
            u = law.seam_kraus((port, q), s)[1][3:, 3:]
            data[f"native/{q}/{tag}"] = np.linalg.matrix_power(u, n)
    for perm in permutations(range(3)):
        key = "external/" + "".join(str(v) for v in perm)
        data[key] = frame @ np.eye(3)[:, perm] @ frame.conj().T
    return data


def lift(u):
    """For each conserved total angular-label-plus-pointer value, act inside its block.

    Complete three-slot blocks use the actual tested pulse. Truncated boundary
    blocks hold. The center battery arm is complete for all three input labels.
    """
    total = np.add.outer(LEVELS, np.arange(D)).ravel()
    op = np.eye(3 * D, dtype=complex)
    for k in np.unique(total):
        ix = np.flatnonzero(total == k)
        if len(ix) == 3:
            op[np.ix_(ix, ix)] = u
    if np.max(abs(op.conj().T @ op - np.eye(3 * D))) > 1e-12:
        raise ArithmeticError("nonunitary calorimeter")
    if np.max(abs((total[:, None] - total[None, :]) * op)) > 1e-13:
        raise ArithmeticError("unbalanced calorimeter")
    return op


def tpm(rng, rho, frame, pulse, keep):
    """Joint initial/final mode counts and a simultaneous sharp battery read.

    Each pair of indices denotes exactly one battery outcome fixed by the
    balanced lifting. No initial source has been dropped from the denominator.
    """
    populations = np.diag(frame.conj().T @ rho @ frame).real
    # Columns initial, rows terminal; indices stored in initial/terminal order.
    op = lift(frame.conj().T @ pulse @ frame)
    transition = np.abs(op[:, np.arange(3) * D + CENTER]) ** 2
    if np.max(abs(transition.reshape(3, D, 3).sum(axis=1).sum(axis=1) - 1)) > 1e-12:
        raise ArithmeticError("lifting did not give a bistochastic population map")
    probs = np.empty((3, 3))
    for j in range(3):
        for k in range(3):
            b = CENTER + LEVELS[j] - LEVELS[k]
            probs[j, k] = populations[j] * transition[k * D + b, j]
    return histogram(rng, [*(keep * probs.ravel()), 1 - keep], SHOTS)["draws"]


def extracted(bins):
    n = sum(bins[:-1])
    delta = LEVELS[:, None] - LEVELS[None, :]
    mean = np.sum(np.array(bins[:-1]).reshape(3, 3) * delta) / n
    radius = 4 * math.sqrt(LOG / (2 * n))
    return [float(mean), float(mean - radius), float(mean + radius)]


def homogeneous(rng, rho, keep, first):
    """Use native one-shot self-booking at a uniform material, with no work pointer."""
    p = active_probability(rho, rho)
    # Independent official copies supply one triple of measured SWAP signs.
    # Conditional HS distance is zero for the tested homogeneous pure/tracial stocks.
    changed = first @ rho @ first.conj().T

    def hilbert(a, b):
        return float(np.vdot(a, b).real)

    overlap_idle = hilbert(rho, rho)
    overlap_fired = hilbert(rho, changed)
    probs = []
    for prob, overlap in ((1 - p, overlap_idle), (p, overlap_fired)):
        probs.extend((prob * (1 + overlap) / 2, prob * (1 - overlap) / 2))
    return histogram(rng, [*(keep * np.array(probs)), 1 - keep], SHOTS)["draws"]
