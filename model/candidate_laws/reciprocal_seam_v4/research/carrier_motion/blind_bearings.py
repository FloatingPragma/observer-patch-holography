"""Recover a bearing Gram matrix from the paired scalar contrasts alone.

The seven directions come from an existing survey. A second, synthetic test
uses front marks in place of scalar contrasts, including two central references.
"""

import json
from itertools import permutations

import numpy as np

from ...openwave.row_26 import screen_area, screen_inputs
from . import observer_ball as ball
from .slice import MANIFEST, RELEASE, RUN

PLUS = [2631, 1642, 7474, 972, 7476, 3749, 2388]
MINUS = [12, 74, 103, 6, 883, 42, 30]
FIT = [0, 1, 2, 3, 4, 6]
I, J = np.triu_indices(3)


def products(v):
    return v[:, I] * v[:, J]


def det(a):
    # Exact integer determinant, no numerical rank cutoff.
    if a.shape != (6, 6):
        raise ValueError("Need six quadratic constraints")
    total = 0
    for p in permutations(range(6)):
        v = 1
        for i, j in enumerate(p):
            v *= int(a[i, j]) * (-1) ** sum(x > j for x in p[:i])
        total += v
    return total


def recover(v):
    """The supplied information is three projections per unoriented pair with signs."""
    if v.shape[1] != 3:
        raise ValueError("Need three independent comparisons")
    # Change the probe basis before squaring. Correlated probes can otherwise
    # square the condition number of an easily resolved linear comparison.
    if np.linalg.matrix_rank(v) != 3:
        raise ValueError("Unresolved probe basis")
    orthogonal, triangular = np.linalg.qr(v, mode="reduced")
    a = products(orthogonal)
    if np.linalg.matrix_rank(a, tol=np.linalg.norm(a) * 1e-8) != 6:
        raise ValueError("Unresolved angular metric")
    q = np.linalg.lstsq(a, np.ones(len(a)), rcond=None)[0]
    mat = np.zeros((3, 3))
    mat[I, J] = q
    mat = (mat + mat.T) / 2
    return np.linalg.solve(triangular, np.linalg.cholesky(mat))


def optical(data):
    # Compute contrasts before inferring the metric. The inversion only
    # receives projections. No absolute position or orientation enters.
    z = np.array(data["ratios"]) @ np.array([1, 1j, 0, 0]) / data["digits"]
    s = 1 / z[0] - 1
    w = (z**-2 - 1) / s
    value = w.real * s.imag / (2 * w.imag) - 0.5
    cols = np.array(data["columns"])
    a, b = [
        value[cols[[data["ids"].index(j) for j in group]]] for group in (PLUS, MINUS)
    ]
    contrast = (b[:, 1:] - b[:, [0]] - a[:, 1:] + a[:, [0]]) / (
        2 * (np.sqrt(a[:, [0]]) + np.sqrt(b[:, [0]]))
    )
    return contrast


def sorted_fronts(readings):
    # Reference marks for all channels, then unknown noncentral events.
    z0, z1, *raw = readings
    d = (np.array(raw) - z0) / (z1 - z0)
    indices = np.argsort(d[0])
    if np.min(np.diff(d[0, indices])) < 1e-12:
        raise ValueError("Unresolved opposite directions")
    lo, hi = indices[: len(indices) // 2], indices[::-1][: len(indices) // 2]
    x = ball.common_origin(d[0, np.column_stack([lo[:2], hi[:2]])])
    a, b = 1 / (d[:, lo] + x), 1 / (d[:, hi] + x)
    v = (b - a).T / 2
    axes = v[:, :3] @ recover(v[:, :3])
    offsets = (a + b).mean(axis=1) / 2
    coefs = np.linalg.lstsq(axes, v, rcond=None)[0].T
    den = offsets**2 - (coefs**2).sum(axis=1)
    if (den <= 0).any() or (offsets <= 0).any():
        raise ValueError("Outside the future cone")
    events = 2 * np.column_stack((offsets, coefs)) / den[:, None]
    return lo, hi, axes @ axes.T, events, float(abs(a + b - 2 * offsets[:, None]).max())


def front_check(n):
    # Only this control uses invented light fronts. No clock conversion
    # or optical arrival on the registration is inferred from it.
    both = np.vstack((n, -n))
    order = np.random.default_rng(314).permutation(len(both))
    bearings = both[order]
    stops = np.array(ball.diamond()["events"])
    cone = np.stack([ball.lightcut(t, x, bearings, 1)[0] for t, *x in stops])
    u = np.vstack((np.full(len(order), 0.2), np.full(len(order), 0.65), cone))
    raw = np.linspace(0.05, 2, len(order)) + u * np.linspace(2, 0.3, len(order))
    lo, hi, gram, events, residual = sorted_fronts(raw)
    chosen = bearings[lo]
    assert np.all(chosen == -bearings[hi])
    return {
        "input": "Synthetic with hidden pairing, labels, gains and offsets.",
        "pairs": len(lo),
        "sum_residual": residual,
        "gram_error": float(abs(gram - chosen @ chosen.T).max()),
        "event_time_error": float(abs(0.45 * events[:, 0] - stops[:, 0]).max()),
        "event_spatial_gram_error": float(
            abs(
                0.45**2 * events[:, 1:] @ events[:, 1:].T
                - stops[:, 1:] @ stops[:, 1:].T
            ).max()
        ),
    }


def make():
    data = screen_inputs.read()
    if (data["release"], data["run"], data["manifest_sha256"]) != (
        RELEASE,
        RUN,
        MANIFEST,
    ):
        raise ValueError("Registration mismatch")
    panel = optical(data)
    v = panel[:, :3]
    try:
        recover(v[:6])
    except ValueError:
        pass
    else:
        raise AssertionError("First six should leave the metric unresolved")
    n = v @ recover(v[FIT])
    gram = n @ n.T
    last = panel[:, 3]
    predicted = n @ np.linalg.solve(n[:3], last[:3])
    # Convert only the error scale to the norm of the fourth signal.
    scale = np.linalg.norm(np.linalg.solve(n[:3], last[:3]))
    # Open the signed reference frame and the fourth comparisons last.
    coords, _ = screen_area.lattice(data)
    pos, neg = [
        coords[[data["ids"].index(k) for k in group]] for group in (PLUS, MINUS)
    ]
    assert np.array_equal(-neg * np.array([2] * 6 + [1])[:, None], pos)
    design = products(pos)
    kernel = np.array([-3, 6, -1, -3, -1, 2])
    assert not (design[:6] @ kernel).any()
    assert det(design[:6]) == 0 and det(design[FIT]) != 0
    expected = pos * np.sqrt(screen_area.AXES)
    expected /= np.linalg.norm(expected, axis=1)[:, None]
    target = expected @ expected.T
    flipped = gram.copy()
    flipped[6, :6] *= -1
    flipped[:6, 6] *= -1
    return {
        "scope": "Seven pairs of bookings from the registered paired survey. Calculated scalar optics and signed port calibration on the same addresses. Alternate bookings, no flight times.",
        "release": RELEASE,
        "run": RUN,
        "manifest_sha256": MANIFEST,
        "extract_sha256": screen_inputs.EXTRACT,
        "homes": data["observers"],
        "probes": data["refs"],
        "positive": PLUS,
        "opposite": MINUS,
        "fit": FIT,
        "signed_doubled_offsets": pos.tolist(),
        "quadratic_null": kernel.tolist(),
        "old_determinant": det(design[:6]),
        "new_determinant": det(design[FIT]),
        "measured_projection_matrix": panel.tolist(),
        "angular_gram": gram.tolist(),
        "reserved_norm_error": float(abs(gram[5, 5] - 1)),
        "angular_gram_error": float(abs(gram - target).max()),
        "swapped_seventh_error": float(abs(flipped - target).max()),
        "held_last_signal_error_in_its_units": float(
            abs(predicted[3:] - last[3:]).max() / scale
        ),
        "synthetic_fronts": front_check(expected),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
