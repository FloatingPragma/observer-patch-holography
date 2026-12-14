"""Two local colour spectra and a shared-response check on the Level 4 path."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import schur

from . import phase_capacity as pc

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**10
EPS = 0.05
M = 4096
HALF_WIDTH = 0.001125
CENTRES = (1.658604385, 2.011366875)
CHECKS = (0, 1, 2, 13, 87, 2031, 8190)


def signs():
    """Minus on the named colour, plus on the undivided other two."""
    labels = np.indices((3,) * 5).reshape(5, -1)
    return np.where(labels[:2] == 0, -1.0, 1.0)


def records(rho, u, nmax):
    # Accelerate the exact signed two-time measurement via spectral differences.
    t, basis = schur(u, output="complex")
    z = t.diagonal()
    assert np.linalg.norm(t - np.diag(z)) < 1e-11
    assert np.linalg.norm(u @ rho - rho @ u) < 1e-11
    delta = np.angle(z[:, None] * z.conj()[None, :])
    values, index = np.unique(delta.round(13), return_inverse=True)
    coeff = []
    for x in signs():
        y = (x[:, None] + x) * rho / 2
        q = basis.conj().T @ y @ basis
        for v in signs():
            p = basis.conj().T @ (v[:, None] * basis)
            totals = np.zeros(len(values), complex)
            np.add.at(totals, index.ravel(), (p.T * q).ravel())
            coeff.append(totals)
    # Use real, symmetrized cross-correlation. Only positive lags needed.
    weights = np.array([coeff[0], coeff[3], (coeff[1] + coeff[2]) / 2])
    result = np.empty((nmax + 1, 3))
    for i in range(0, nmax + 1, 256):
        raw = (
            np.exp(1j * np.outer(np.arange(i, min(nmax + 1, i + 256)), values))
            @ weights.T
        )
        assert np.abs(raw.imag).max() < 1e-8
        result[i : i + len(raw)] = raw.real
    return result


def filters(correlations):
    """Sample |a+b-c-d| for four uniform draws 0,...,M-1."""
    triangular = np.r_[np.arange(1, M + 1), np.arange(M - 1, 0, -1)]
    law = np.convolve(triangular, triangular)
    assert sum(law) == M**4
    weights = law[2 * M - 2 :].astype(float) / M**4
    weights[1:] *= 2
    n = np.arange(len(weights))
    return (np.cos(np.outer(CENTRES, n)) * weights) @ correlations[n]


def pack(x):
    return np.rint(SCALE * np.asarray(x)).astype(int).tolist()


def read():
    data, trials = pc.samples()
    _, (a, b) = pc.b.sr.inputs()
    horizon = 2 * M - 2
    drift = np.arange(horizon + 1) * 101 // 100
    runs = {}
    for k in ("A", "B"):
        c = records(trials[k], b @ a, drift[-1])
        base = filters(c)
        shifted = filters(c[drift])
        runs[k] = dict(
            equal_at_checks=pack((1 + EPS * c[list(CHECKS)]) / 2),
            filter=pack(base),
            slipped=pack(shifted),
        )
    return dict(
        **data,
        phase_capacity_sha256=sha256(pc.OUT.read_bytes()).hexdigest(),
        scale=SCALE,
        sites=[291, 290],
        epsilon=EPS,
        checks=list(CHECKS),
        max_sweep=horizon,
        window=M,
        centres=list(CENTRES),
        radius=HALF_WIDTH,
        columns=["291", "290", "cross_mean"],
        runs=runs,
        proper_clock_gain=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
