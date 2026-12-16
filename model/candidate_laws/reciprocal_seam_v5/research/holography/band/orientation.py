"""Invert admitted detector probabilities. No opening chart, port vector or chart permutation in decode()."""

from hashlib import sha256
from itertools import permutations

import numpy as np

from model.candidate_laws.reciprocal_seam.coupled.native import HERE as SERVICE
from model.candidate_laws.reciprocal_seam_v5 import detector
from model.candidate_laws.reciprocal_seam_v5.candidate import BOOKED_CELL
from model.candidate_laws.reciprocal_seam_v5.cloud import archive
from model.executable_model.carrier import cell

from .acquire import IMAG, REAL

GAIN = (3 + np.sqrt(3)) / 25
SIGN = np.array([1, -1, 1])
ORDERS = list(permutations(range(12), 2))
REVERSE = [ORDERS.index((b, a)) for a, b in ORDERS]


def calibration():
    """Check the registered instrument. The final two blades lose their interference."""
    pin = archive.read_verified("inputs.json", archive.INPUTS)["sources"][
        "tables.bin.gz"
    ]
    assert sha256((SERVICE / "tables.bin.gz").read_bytes()).hexdigest() == pin
    table = detector.table()
    code = table["code"].copy()
    code[:, :, 22:, :] = 0.5
    return code, table["permutation"].astype(int), pin


def signed(p):
    return (p[1:25:2] - p[2:25:2])[:, IMAG] * SIGN


def real_probabilities(x):
    u, v, w = x.T
    terms = np.column_stack(
        [(v * v - u * u) / 2, (w * w - v * v) / 2, -u * v, -u * w, -v * w]
    )
    return 0.5 + (GAIN / 2 * np.stack((terms, -terms), axis=1)).reshape(-1, len(REAL))


def ordered_probabilities(x):
    """Corrected, first a then b. The assumed conjugate weak block enters via its trace."""
    a, b = x[np.array(ORDERS)].transpose(1, 0, 2)
    g = np.sum(a * b, axis=1)
    other = np.where(g < -0.99, -1, -g)
    z = np.expm1(1j * np.pi / 6)
    tr = (
        5
        + 2 * (z + z.conjugate())
        + z * z * (1 + g) ** 2 / 4
        + z.conjugate() ** 2 * (1 + other) / 2
    )
    m = z * (a + b) + z * z * (1 + g[:, None]) / 4 * (a + b + 1j * np.cross(a, b))
    return 0.5 + (tr.conj()[:, None] * m).imag * SIGN / 25


def decode(p):
    """p is the two-arm probability table for an unknown half turn."""
    x = signed(p[:, :, 1]) / GAIN
    gram = x @ x.T
    # Six unoriented lines. Choose one signed row in each by pulse order.
    basis = []
    for i in range(12):
        if all(abs(gram[i, j]) < 0.99 for j in basis):
            basis.append(i)
    if len(basis) != 6:
        raise ValueError("not the unit six-line design")
    outer = x[basis, :, None] * x[basis, None, :]
    assert (
        np.max(abs(np.einsum("iab,jab->ij", outer, outer) - (0.2 + 0.8 * np.eye(6))))
        < 1e-10
    )
    raw = 25 * signed(p[:, :, 0])
    # Only five raw dots are consumed. Predict the sixth from the unit trace.
    dots = np.sum(raw * x, axis=1)
    measurements = dots[basis[:5]]
    m = np.r_[measurements, 2 - measurements.sum()]
    axis = 1.25 * np.einsum("i,ijk->jk", m, outer) - 0.5 * np.eye(3)
    if np.max(abs(axis @ axis - axis)) > 1e-10:
        raise ValueError("no axis projector")
    turn = 2 * axis - np.eye(3)
    predicted = np.sum((x @ axis) * x, axis=1)
    local = x @ turn.T
    mapping = ((local @ turn.T) @ local.T).argmax(axis=1)
    return x, turn, mapping, basis[:5], predicted, dots


def report(p, permutation):
    x, turn, mapping, fit, predicted, dots = decode(p)
    assert np.array_equal(mapping, permutation)
    assert np.allclose(turn @ turn, np.eye(3)) and np.linalg.det(turn) > 0.999999
    gram = x @ x.T
    projector = gram / 4
    hand = BOOKED_CELL.generator(cell())
    vals, vectors = np.linalg.eigh(hand)
    slow = vectors[:, 1:4] @ vectors[:, 1:4].T
    low = (5 - np.sqrt(5)) / 2
    real = real_probabilities(x)
    ordered = ordered_probabilities(x)
    errors = {
        "orthogonality": np.max(abs(x.T @ x - 4 * np.eye(3))),
        "projector": np.max(abs(projector - slow)),
        "eigenvector": np.max(abs(hand @ x - low * x)),
        "seven_reserved_raw": np.max(abs(np.delete(dots - predicted, fit))),
        "real": np.max(abs(p[1:25, :, 1][:, REAL] - real)),
        "ordered": np.max(abs(p[25:, :, 1][:, IMAG] - ordered)),
    }
    assert max(errors.values()) < 1e-10
    return {
        "directions": x.round(10).tolist(),
        "half_turn": turn.round(10).tolist(),
        "map": mapping.tolist(),
        "raw_fit": fit,
        "held_raw_dots": np.delete(predicted, fit).round(10).tolist(),
        "gap": round(float(vals[1]), 10),
        "continuous_errors_below": 1e-10,
        "oriented_volume_squared": round(
            float(np.linalg.det(gram[np.ix_([0, 1, 4], [0, 1, 4])])), 10
        ),
    }
