"""Local dwell and incoming flux, same sharp sectors as the natural E pilot."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm, solve_discrete_lyapunov

from ..pilot import transmission as t

HERE = Path(__file__).resolve().parent


def setup(label):
    region = t.law.Sector(t.EDGES, dict(enumerate([4, 0, 0, 0, label])), [0] * 4)
    positions = np.array([w.index(label) for w in region.words])
    neutral = np.array([w.index(4) for w in region.words])
    ix = np.isin(positions, [t.B, t.D])
    at = (positions == t.E)[:, None]
    launch = ((neutral[:, None] == np.arange(4)) & at).astype(complex)
    assert ix.sum() == 8 and np.all(launch.sum(axis=0) == 1)
    assert np.array_equal(np.array(region.fluxes)[:, 1], -t.law.Q[label] * ix)
    first, gate, side = [expm(-1j * region._generator(v)) for v in region.layers]

    def mark(w, filter):
        return np.hstack((w * filter, w * ~filter))

    initial = mark(first @ launch, at)
    step = gate @ first @ side
    incoming = first @ side @ gate @ initial
    return ix, gate, step, incoming


def solve(label):
    ix, gate, step, incoming = setup(label)
    block = step[ix][:, ix]
    cost = solve_discrete_lyapunov(block.conj().T, np.eye(len(block)), method="direct")
    k2 = np.linalg.norm(block @ block, 2) ** 2
    residual = np.linalg.norm(
        cost - np.eye(len(block)) - block.conj().T @ cost @ block, 2
    )
    out = {}
    for setting, signal in (
        ("after", incoming),
        ("entry", incoming * ~ix[:, None]),
        ("present", incoming * ix[:, None]),
    ):
        w = (gate @ signal)[ix]

        def per(obj):
            return np.diag(obj).real.reshape(-1, 4).sum(axis=0)

        J = per(w.conj().T @ w)
        V = per(w.conj().T @ cost @ w)
        out[setting] = {
            "hit": J.tolist(),
            "time_per_attempt": V.tolist(),
            "time_per_hit": (V / J).tolist(),
        }
    return {
        "label": label,
        "two_step_bound": float(k2),
        "residual": float(residual),
        "measurements": out,
    }


if __name__ == "__main__":
    print(json.dumps([solve(label) for label in (5, 1)], indent=2))
