"""Complete same-sector reset and energy storage on an unmeasured input."""

import math

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_02.acquisition import (
    histogram,
    projector,
)
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)

from . import bench

SWAP = np.eye(9).reshape(3, 3, 3, 3).transpose(1, 0, 2, 3).reshape(9, 9)


def hand(rng, rho, frame, keep):
    axial, up, low = frame.T
    rows = []
    for phase in (1, 1j):
        probabilities = [
            np.vdot(v, rho @ v).real
            for v in (
                (axial + phase * up) / math.sqrt(2),
                (axial - phase * up) / math.sqrt(2),
                low,
            )
        ]
        rows.append(
            histogram(rng, [*(keep * np.array(probabilities)), 1 - keep], bench.SHOTS)[
                "draws"
            ]
        )
    return rows


def coherent_swap(rng, rho, frame, keep):
    """A calibrated three-level store initially at the bottom; no initial material read."""
    material = frame.conj().T @ rho @ frame
    bottom = projector(np.eye(3)[2])
    joint = SWAP @ np.kron(material, bottom) @ SWAP.conj().T
    expected = np.kron(bottom, material)
    if np.max(abs(joint - expected)) > 2e-13:
        raise ArithmeticError("failed to empty the measured material into the store")
    for rung in (bench.RUNG, 2 * bench.RUNG):
        h = np.diag(rung * (bench.LEVELS + 1))
        total = np.kron(h, np.eye(3)) + np.kron(np.eye(3), h)
        if np.max(abs(SWAP @ total - total @ SWAP)) > 1e-13:
            raise ArithmeticError("work storage failed exact two-sided balance")
    counts = histogram(rng, [*(keep * np.diag(joint).real), 1 - keep], bench.SHOTS)[
        "draws"
    ]
    store = np.trace(joint.reshape(3, 3, 3, 3), axis1=0, axis2=2)
    clock = hand(rng, frame @ store @ frame.conj().T, frame, keep)
    born = np.array(counts[:-1]).reshape(3, 3).sum(axis=0)
    mean = float(born @ (bench.LEVELS + 1) / sum(born))
    radius = 2 * math.sqrt(bench.LOG / (2 * sum(born)))
    return {
        "material_store_counts_then_refused": counts,
        "stored_angular_hand_XY": clock,
        "gain_interval_in_rungs": [mean - radius, mean + radius],
    }


def native_storage(rng, rho, frame, local, keep):
    """Original contact to a separate sharp calibrated receiver on the actual seam."""
    axial, circ, _ = rest.modes(local)
    receiver = np.column_stack((axial, circ))
    bottom = projector(receiver[:, 2])
    p = bench.active_probability(rho, bottom)
    joint = []
    for weight, u in ((1 - p, np.eye(3)), (p, local)):
        lhs = frame.conj().T @ u @ rho @ u.conj().T @ frame
        rhs = receiver.conj().T @ u @ bottom @ u.conj().T @ receiver
        joint.extend(
            weight * np.outer(lhs.diagonal().real, rhs.diagonal().real).ravel()
        )
    return histogram(rng, [*(keep * np.array(joint)), 1 - keep], bench.SHOTS)["draws"]
