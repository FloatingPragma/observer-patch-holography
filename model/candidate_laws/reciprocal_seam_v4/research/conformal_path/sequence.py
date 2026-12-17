"""Extract a displacement from actual ordered pointer probabilities on one pair.

The booked reader is repeated once per visit. Both outcomes leave the same
equatorial code up to a known quarter-turn multiple. Use this phase to set
the next analysis axis. No second pair, variable gain or weak limit enters.
"""

import json
from itertools import product
from pathlib import Path

import numpy as np

from .history import KAPPA, LINK, H

HERE = Path(__file__).resolve().parent
ALPHA = H * LINK**2 / (2 * KAPPA)


def comm(x, y):
    """For W(x) = exp(i x.R), W(x)W(y) = exp(-i comm(x,y)/2) W(x+y)."""
    q, p = np.split(x, 2)
    u, v = np.split(y, 2)
    return KAPPA * (q @ v - p @ u)


def receiver(report, index, count):
    corners = np.array(report["corners"])
    left, right = np.array(report["faces"]).T
    incidence = np.eye(len(corners))[left] - np.eye(len(corners))[right]
    k = incidence / np.sqrt(corners / 6)
    m = k.T @ k
    # Initial canonical variables x and the uncentred momentum pi.
    eye = np.eye(len(corners))
    step = np.block([[eye - H**2 * m, H * eye], [-H * m, eye]])
    row = -H * LINK / KAPPA * np.r_[k[index], np.zeros(len(corners))]
    pulses = []
    for _ in range(count):
        pulses.append(row)
        row = row @ step
    w, u = np.linalg.eigh(m)
    om = np.sqrt(w[1:] * (1 - H**2 * w[1:] / 4))
    transform = u[:, 1:]

    def standardized(z):
        q, p = np.split(z, 2)
        return (
            np.sqrt(KAPPA / 2)
            * np.r_[
                (q + p @ half) @ transform / np.sqrt(om), (p @ transform) * np.sqrt(om)
            ]
        )

    half = H * m / 2
    axis = standardized(pulses[0])
    axis /= np.linalg.norm(axis)

    def characteristic(z, preparation):
        a = standardized(z)
        base = np.exp(-a @ a / 2)
        # Two preparations have identical first and second moments. In one
        # canonical direction add a classical Gaussian shift or an equal
        # mixture of opposite unit shifts. All other modes stay in the vacuum.
        projection = axis @ a
        if preparation == "opposite":
            return base * np.cos(projection)
        if preparation == "broadened":
            return base * np.exp(-(projection**2) / 2)
        if preparation == "vacuum":
            return base
        raise ValueError("Unknown preparation")

    return pulses, characteristic


def branch_gram(pulses, characteristic, preparation):
    """Enumerate every word path and its conjugate before applying the pointers."""
    paths = [(np.zeros_like(pulses[0]), 1 + 0j)]
    for pulse in pulses:
        paths = [
            entry
            for x, c in paths
            for entry in (
                (x, c),
                (pulse + x, c * np.exp(-1j * (ALPHA + comm(pulse, x) / 2))),
            )
        ]
    return np.array(
        [
            [
                left.conjugate()
                * right
                * np.exp(0.5j * comm(x, y))
                * characteristic(y - x, preparation)
                for y, right in paths
            ]
            for x, left in paths
        ]
    )


def joint(panel, axes):
    """All 2**m outcome probabilities. 0 uses phase and 1 uses quadrature."""
    coeff = np.ones((1, 1), complex)
    for axis in axes:
        coeff = np.kron(coeff, np.array([[1, 1j**axis], [1, -(1j**axis)]]) / 2)
    probabilities = np.einsum("ij,ij->i", coeff.conj(), coeff @ panel.T)
    assert max(abs(probabilities.imag)) < 1e-12 and min(probabilities.real) > -1e-12
    assert abs(probabilities.sum() - 1) < 1e-12
    return probabilities.real


def extract(pulses, panel, signs):
    """Apply the signed combinations of the complete probability tables."""
    assert len(signs) == len(pulses)
    source = np.zeros_like(pulses[0])
    factor = 1
    for pulse, sign in reversed(list(zip(pulses, signs, strict=True))):
        theta = comm(pulse, source)
        if sign == 0:
            factor *= (1 + np.exp(1j * theta)) / 2
        else:
            factor *= np.exp(1j * (theta / 2 - sign * ALPHA))
            source += sign * pulse
    recorded = 0j
    tables = []
    for axes in product(*[(0, 1) if s else (0,) for s in signs]):
        probs = joint(panel, axes)
        signs_of_clicks = np.array([1 + 0j])
        for s, axis in zip(signs, axes, strict=True):
            coeff = (-1j * s) ** axis
            signs_of_clicks = np.kron(signs_of_clicks, [coeff, -coeff if s else coeff])
        recorded += signs_of_clicks @ probs
        tables.append({"axis": list(axes), "probabilities": probs.tolist()})
    return recorded / factor, source, tables


def trial():
    report = json.loads((HERE / "history.json").read_bytes())["experiment"]
    pulses, characteristic = receiver(report, report["seams"][0], 4)
    signs = [1, 1, 0, -1]
    result = {"signs": signs}
    for prep in ("vacuum", "broadened", "opposite"):
        gram = branch_gram(pulses, characteristic, prep)
        measured, source, tables = extract(pulses, gram, signs)
        expected = characteristic(source, prep)
        result[prep] = {
            "recovered": float(measured.real),
            "error": float(abs(measured - expected)),
            "tables": tables,
        }
    return result


if __name__ == "__main__":
    print(json.dumps(trial(), indent=2))
