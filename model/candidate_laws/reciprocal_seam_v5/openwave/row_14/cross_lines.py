"""Read all four-line coherences through one guarded opening on delayed copies."""

import json
from pathlib import Path

import numpy as np

from . import blind_lines as local

OUT = Path(__file__).with_suffix(".json")
STOPS = tuple(range(0, 64, 8))
HOLD = 3
EPS = 1e-5


def row(h):
    """Real coefficients for trace(effect times density), using upper entries."""
    i, j = [0, 2], [1, 3]
    c = h[:2, 2:].ravel()
    return np.r_[
        h.diagonal().real, 2 * h[i, j].real, 2 * h[i, j].imag, 2 * c.real, 2 * c.imag
    ]


def setup():
    reg, g, v, _, q = local.apparatus()
    # Fix only a convention for generating the two coherent test inputs.
    for start in (0, 2):
        col = v[:, start]
        k = np.flatnonzero(abs(col) > 0.01)[0]
        v[:, start : start + 2] *= np.exp(-1j * np.angle(col[k]))
    x = local.records(g, v, q)
    turns = [g.layer(layer) for layer in local.LAYERS]
    a, b, c, d = turns
    open_c = g.layer(reg["layers"][2])
    guard = np.repeat(g.data[3][:, 7] == 3, 5)
    last = np.repeat(g.data[3][:, 8] == 3, 5)

    def visit(y, gate):
        z = b @ (a @ y)
        z[~guard] = 0
        return gate @ z

    rows = []
    y = v.copy()
    for n in range(STOPS[-1] + 1):
        if n in STOPS:
            m = visit(y, open_c)[last]
            rows.append(row(m.conj().T @ m))
        if n == HOLD:
            marked = visit(y, open_c)
            parked = visit(y, c)[last]
        if n == 0:
            multiplier = (v.conj() * (d @ (c @ (b @ (a @ v))))).sum(0)
        y = d @ (c @ (b @ (a @ y)))
    z = d @ marked
    price = np.zeros((4, 4), complex)
    for k, gate in zip(local.LAYERS, turns, strict=True):
        price += z.conj().T @ (g.generator(k) @ z)
        z = gate @ z
    targets = np.array([row(m.conj().T @ m) for m in (marked, marked[last], parked)])
    full = np.vstack([np.pad(x, ((0, 0), (0, 8))), rows])
    return reg, full, np.vstack([targets, row(price)]), multiplier, v, g


def report(data=None):
    reg, mat, target, phase, _, _ = setup() if data is None else data
    inverse = np.linalg.pinv(mat)
    weights = target @ inverse
    # Physical error bound for a nine-bin simplex and eight single joint rates.
    ranges = np.ptp(weights[:, :9], axis=1) + abs(weights[:, 9:]).sum(1)
    beat = np.angle(phase[:2, None].conj() * phase[None, 2:]).ravel()
    spiral = np.exp(1j * np.outer(STOPS, beat))

    def least(x):
        return float(np.linalg.svd(x, compute_uv=False)[-1])

    def bank(sign):
        vec = np.array([1, 1j, sign, -1j * sign]) / 2
        rho = np.outer(vec, vec.conj())
        state = row(rho)
        state[4:] /= 2
        raw = mat @ state
        return {
            "training": raw.tolist(),
            "forecast": (weights @ raw).tolist(),
            "held": (target @ state).tolist(),
        }

    return {
        "manifest": reg["manifest"],
        "homes": reg["holders"][-3:],
        "sweeps": list(STOPS),
        "held_sweep": HOLD,
        "epsilon": EPS,
        "output": [
            "guard",
            "guard_and_E8_3",
            "parked_guard_and_E8_3",
            "guard_times_price",
        ],
        "abs_cross": (np.hypot(mat[9, 8:12], mat[9, 12:]) / 2).tolist(),
        "beats": beat.tolist(),
        "sin_cos_min": least(np.hstack([spiral.real, spiral.imag])),
        "cross_min": least(mat[9:, 8:]),
        "min": least(mat),
        "score_bound": (EPS * ranges).tolist(),
        "plus": bank(1),
        "minus": bank(-1),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
