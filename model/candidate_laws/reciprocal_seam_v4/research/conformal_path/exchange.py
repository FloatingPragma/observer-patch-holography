"""Open two-colour v4 path. The Collider columns fix the involution, v4 its angle."""

import json
from pathlib import Path

import numpy as np

from ...dynamics import RATE

HERE = Path(__file__).parent
COLUMNS = json.loads((HERE / "columns.json").read_text())["columns"]
SWAP = {tuple(c["input"]): tuple(c["output"][:2]) for c in COLUMNS}
if any(SWAP[a, b] != (b, a) for a in (1, 2) for b in (1, 2)):
    raise ValueError("Different electric exchange")
PHASE = np.exp(-2j * RATE)
A, B = (1 + PHASE) / 2, (1 - PHASE) / 2
SPEED = 1 / np.sqrt(2)
T_PLUS, T_MINUS = 0.5 + SPEED, 0.5 - SPEED


def mode(t):
    h = 0.5 + 1j * t
    w = (h - 1 - 1j) / h
    z = (h - 1) * (h - 1 - 1j) / (h * (h - 1j))
    mu = (h - 1) / h
    return w, z, mu


def scattering(t, u):
    return (1 + 1j * (t - u)) / (-1 + 1j * (t - u))


def visit(pair, parity, double=1):
    """Symmetric matrix of unordered amplitudes. In-place update on one matching."""
    n = len(pair)
    left = slice(parity, n - 1, 2)
    right = slice(parity + 1, n, 2)
    i = np.arange(parity, n - 1, 2)
    old = pair[i, i + 1].copy()
    diff = B * (pair[left] - pair[right])
    pair[left] -= diff
    pair[right] += diff
    diff = B * (pair[:, left] - pair[:, right])
    pair[:, left] -= diff
    pair[:, right] += diff
    pair[i, i + 1] = pair[i + 1, i] = double * old
    np.fill_diagonal(pair, 0)


def packet(x, centre, t):
    # Compact smooth profile, phased on cells and analysed in the crossing frame.
    r = (x - centre) / 0.65
    envelope = np.zeros_like(x)
    mask = abs(r) < 1
    envelope[mask] = np.exp(-2 / (1 - r[mask] ** 2))
    v = np.kron((-1.0) ** np.arange(len(x)) * envelope, [1, mode(t)[0]])
    return v / np.linalg.norm(v)


def collision(scale, control=False):
    """Two non-overlapping launches and a terminal two-mode interference comparison."""
    x = (np.arange(4 * scale) + 0.5) / scale - 2
    steps = round(2 * scale / SPEED)
    f = packet(x, -1, T_PLUS)
    g = packet(x, 1, T_MINUS)
    pair = np.outer(f, g) + np.outer(g, f)
    for _ in range(steps):
        for parity in (0, 1):
            visit(pair, parity, PHASE if control else 1)
    centre = steps * SPEED / scale - 1
    # The left detector receives minus and the right detector plus.
    expect = np.outer(packet(x, -centre, T_MINUS), packet(x, centre, T_PLUS))
    amplitude = np.vdot(expect, pair) / (-1) ** steps
    # Coherent reference branch carries the normalized expected packet without a phase shift.
    assert abs(np.vdot(pair, pair).real - 2) < 1e-10
    return {
        "holders": 2 * len(x),
        "records": 2 * steps,
        "in_phase": (1 + amplitude.real) / 2,
        "in_quadrature": (1 + amplitude.imag) / 2,
        "pair_hit": abs(amplitude) ** 2,
        "error_to_v4": abs(amplitude - scattering(T_PLUS, T_MINUS)),
    }


if __name__ == "__main__":
    print(
        json.dumps(
            {
                name: [collision(n, control) for n in (8, 16, 32, 64)]
                for name, control in [("registered", False), ("determinant", True)]
            },
            indent=2,
        )
    )
