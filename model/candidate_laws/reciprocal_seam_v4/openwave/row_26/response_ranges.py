"""Compare two distance formulas and the measured transmission on the same v4 triple."""

from itertools import combinations
import json
from math import acosh, sqrt
from pathlib import Path
import numpy as np

from . import member_duration as md, tree_volume as v
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")
EYE = np.eye(3)
S = np.ones(3) / np.sqrt(3)
Q = np.column_stack(([1, -1, 0], [1, 1, -2])) / np.sqrt([2, 6])
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1.0, -1.0])
PAULI = np.array([np.eye(2), X, Y, Z])
READERS = ((0, 2, 3), (1, 4, 5))


def pure(x):
    return np.outer(x, np.conjugate(x))


PILOTS = np.array([*map(pure, EYE), pure((EYE[0] + 1j * EYE[1]) / np.sqrt(2))])
ARMS = {
    "minus": np.diag([2, 5, 5]) / 12,
    "centre": EYE / 3,
    "plus": np.diag([6, 3, 3]) / 12,
    "diluted": EYE / 6 + pure(S) / 2,
    "phase": EYE / 6 + PILOTS[3] / 2,
}

ALT = (X + Y) / sqrt(2)
ARMS["twinA"] = Q @ (np.eye(2) + 0.6 * ALT) @ Q.T / 2
ARMS["twinB"] = Q @ (np.eye(2) - 0.6 * ALT) @ Q.T / 2


def coordinates(k):
    return np.einsum("kij,...ji->...k", PAULI, k).real


def infer(pilots, blank, reading):
    """No fitted distance or action here. Infer four coordinates from eight counts."""
    probe = coordinates(Q.T @ PILOTS @ Q)
    calib = np.linalg.solve(probe, pilots - blank)
    convert = np.linalg.pinv(calib, rcond=1e-10)
    require(np.max(abs(calib @ convert - np.eye(4))) < 1e-9, "response rank")
    x = (reading - blank) @ convert
    require(abs(x @ calib + blank - reading) < 1e-10, "closure")
    gain = np.linalg.norm(convert, ord=1)
    return np.einsum("k,kij->ij", x, PAULI) / 2, float(gain)


def halfspace(k):
    det = np.linalg.det(k).real
    require(det > 1.0e-9 and k[1, 1].real > 0, "interior")
    return np.array([k[0, 1].real, k[0, 1].imag, sqrt(det)]) / k[1, 1].real


def distances(a, b):
    x, y = halfspace(a), halfspace(b)
    d2 = float((x - y) @ (x - y))
    u, w = coordinates(a), coordinates(b)
    c = (u[0] * w[0] - u[1:] @ w[1:]) / 16
    overlap = 4 * c / sqrt(np.linalg.det(a).real * np.linalg.det(b).real)
    require(abs(d2 - 2 * x[2] * y[2] * (overlap - 1)) < 1.0e-10, "two ranges")
    if d2 < 1e-24:
        return 0.0, 0.0
    return d2, acosh(max(1.0, float(overlap)))


def probabilities(rho, amp, outcomes):
    p = np.einsum("wi,ij,wj->w", amp, rho, amp.conj()).real
    return p @ outcomes


def read(key, f):
    _, sector, gates, lower, states = md.second.apparatus(key, f)
    step, _ = md.sweep(sector, gates)
    amp = step @ step @ states[:, 1:]
    banks = [
        np.eye(8)[(lower[:, sites] @ np.array([1, 2, 4])).astype(int)]
        for sites in READERS
    ]
    cal = [np.array([probabilities(x, amp, o) for x in PILOTS]) for o in banks]
    blank = [probabilities(pure(S), amp, o) for o in banks]
    price = md.meter(key, f)
    peaks = price.diagonal().real
    # All entries are predicted by calibrated sharp prices and the phase symmetry.
    z = (peaks[0] - peaks[1]) / 2
    held = np.diag(peaks.astype(complex))
    for a, b, c in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        held[a, b] = (peaks[c] - peaks[a] - peaks[b]) / 2 + 1j * z
        held[b, a] = held[a, b].conjugate()
    require(abs(held - price) < 1e-10, "duration symmetry")
    metrics = {}
    results = {}
    for label, rho in ARMS.items():
        freq = [probabilities(rho, amp, o) for o in banks]
        fits = [infer(p, b, r) for p, b, r in zip(cal, blank, freq, strict=True)]
        k = fits[0][0]
        require(abs(k - fits[1][0]) < 1e-10, "opposite triple")
        # Home 4 never contributes to the first estimate. Predict its complete lower rate.
        prediction = probabilities(
            Q @ k @ Q.T + (1 - np.trace(k).real) * pure(S), amp, lower[:, 4]
        )
        actual = probabilities(rho, amp, lower[:, 4])
        duration = np.trace((Q.T @ held @ Q) @ k).real
        require(
            abs(actual - prediction) < 1e-10
            and abs(duration - np.trace(price @ rho).real) < 1e-10,
            "held readings",
        )
        metrics[label] = k
        results[label] = dict(
            readers=np.round(freq, 10).tolist(),
            coordinates=np.round(coordinates(k), 10).tolist(),
            duration=round(float(duration), 10),
            held_lower_4=round(float(actual), 10),
        )
    return dict(arms=results, worst_gain=round(max(x[1] for x in fits), 8)), metrics


def report():
    key, homes = v.find(md.GROUP)
    fields = {}
    sets = []
    for f in v.FIELDS:
        fields[str(f)], metrics = read(key, f)
        sets.append(metrics)
    pairs = {}
    for a, b in combinations(ARMS, 2):
        x, y = np.array([distances(k[a], k[b]) for k in sets])
        u, w = distances(X @ metrics[a] @ X, X @ metrics[b] @ X)
        require(np.max(abs(x - y)) < 1e-9 and abs(w - x[1]) < 1e-9, "filter or panel")
        pairs[a + "_" + b] = np.round([*x, u], 10).tolist()
    return dict(
        manifest_sha256=v.o.ci.g.PIN,
        orders_sha256=v.o.PIN,
        group=md.GROUP,
        homes=homes.tolist(),
        fields=fields,
        distances=pairs,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
