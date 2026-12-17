"""Recover the entropy operator from the two measured words, including a coherence control."""

import json
from math import log, pi

import numpy as np

from .signal import INSIDE, OUTSIDE, dynamics, stream


def compress(weights=(0.25, 0.25, 0.25, 0.25)):
    words = dynamics.primary((4, 0, 0, 0), ((0, 1), OUTSIDE, INSIDE), (0, 0, 0))
    assert len(words) == 4 and min(weights) >= 0 and sum(weights) == 1
    region = [(0, 0), (4, 0), (0, 4)]
    outside = {}
    rows = {}
    for (stock, field, tape), amp in words.items():
        assert field == (0, 0, 0) and abs(abs(amp) ** 2 - 0.25) < 1e-14
        pos = stock.index(4)
        pair = region.index((stock[1], stock[3]))
        # Full public changing report at D, including D's terminal reading.
        local = (tape[-1][2], tape[-1][3], int(pos == 3))
        assert rows.setdefault(local, pair) == pair
        # Retain the actual private seams in the environment. The exterior
        # stocks and the rest of the tape are never read as a source detector.
        key = (stock[0], stock[2], field, tape)
        column = outside.setdefault(key, np.zeros(3, complex))
        column[pair] += 2 * np.sqrt(weights[pos]) * amp
    assert len(rows) == 3
    M = np.column_stack(list(outside.values()))
    return M @ M.conj().T


def operators():
    local = compress()
    assert np.allclose(local, np.diag([0.5, 0.25, 0.25]), atol=2e-15, rtol=0)
    # Use the pulse generator supplied by the law in the one-stock sector.
    pulse = dynamics.Sector([INSIDE], {1: 4, 3: 0}, [0])
    assert tuple(pulse.words) == ((4, 0), (0, 4))
    H = np.zeros((3, 3))
    H[1:, 1:] = pulse.hamiltonian
    K = np.diag(-np.log(np.diag(local).real))
    beta = 4 * log(2) / pi
    assert np.max(abs(K - log(2) * np.eye(3) - beta * np.diag(np.diag(H)))) < 1e-14
    return local, K, H


def control():
    base, K, H = operators()
    operator = np.zeros((3, 3))
    operator[1, 2] = operator[2, 1] = 1
    assert min(np.linalg.eigvalsh(base + operator / 8)) > 0
    assert min(np.linalg.eigvalsh(base - operator / 8)) > 0
    return {
        "manifest": stream.PIN,
        "BD_probabilities": list(np.diag(base).real.round(13)),
        "surprisal": np.diag(K).tolist(),
        "generator": H.tolist(),
        "coherent_entropy_slope": float(np.trace(operator @ K)),
        "coherent_energy_slope": float(np.trace(operator @ H)),
    }


if __name__ == "__main__":
    print(json.dumps(control(), indent=2))
