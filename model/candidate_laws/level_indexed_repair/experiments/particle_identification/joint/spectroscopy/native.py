"""Measure the optical phase standards and spatial upper-mode interference."""

import gzip
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh_tridiagonal

HERE = Path(__file__).resolve().parent
EXPERIMENTS = HERE.parents[2]
sys.path.insert(0, str(EXPERIMENTS / "energy_closure"))
from acquire import capture, original, original_radial  # noqa: E402

GAIN = 2**20
CUT = 256
DWELL = 2 * np.pi * 0.75


def modes(diagonal, links, lower, upper):
    energies, vectors = eigh_tridiagonal(
        diagonal, links, select="i", select_range=(lower, upper), lapack_driver="stebz"
    )
    applied = diagonal[:, None] * vectors
    applied[:-1] += links[:, None] * vectors[1:]
    applied[1:] += links[:, None] * vectors[:-1]
    assert np.max(np.linalg.norm(applied - vectors * energies, axis=0)) < 1e-11
    assert np.linalg.norm(vectors.T @ vectors - np.eye(len(energies))) < 1e-12
    return energies, vectors


def quadratures(low, high, time):
    # The two balanced analyzers compare the upper state to the same lower
    # reference. Their bright fractions are converted to signed quadratures.
    state = np.exp(-1j * time * np.array([low, high])) / np.sqrt(2)
    probes = np.array([[1, 1], [1, 1j]]) / np.sqrt(2)
    return 2 * abs(probes.conj() @ state) ** 2 - 1


def collect(quarter=False):
    r, p, hop = original_radial()
    links = np.full(len(p) - 1, hop)
    low, p_state = modes(p, links, 0, 0)
    energies, upper = modes(p - 1 / r**2, links, 2, 3)
    # Same real dipole from the lowest p mode, conditioned on this s pair.
    coefficients = upper.T @ (r * p_state[:, 0])
    coefficients /= np.linalg.norm(coefficients)
    assert np.all(abs(coefficients) > 0.3)

    if quarter:
        coefficients = coefficients * np.array([1, 1j])
    samples = []
    if not quarter:
        for energy in energies:
            samples.extend(quadratures(low[0], energy, 9 * DWELL))
    holds = (0, 9) if quarter else (0, 27, 54)
    for n in holds:
        evolved = upper * (coefficients * np.exp(-1j * n * DWELL * energies))
        phase_settings = (1, -1, 1j, -1j) if quarter and n == 0 else (1, -1)
        for sign in phase_settings:
            wave = evolved[:, 0] + sign * evolved[:, 1]
            assert abs(np.linalg.norm(wave) - 1) < 1e-12
            samples.append(np.linalg.norm(wave[:CUT]) ** 2)
        # Orthogonal mixture of the very same two modes and their weights.
        samples.append(np.sum(abs(evolved[:CUT]) ** 2))
    codes = np.rint(GAIN * np.array(samples)).astype(int)
    assert len(codes) == (8 if quarter else 13) and np.all(abs(codes) <= GAIN)
    return capture(202, codes.tolist(), original()["books"])


if __name__ == "__main__":
    options = set(sys.argv[1:])
    if not __debug__ or options - {"--record", "--quarter"}:
        raise SystemExit(
            "Enable assertions. --quarter selects the follow-up; --record creates its archive."
        )
    quarter = "--quarter" in options
    raw = json.dumps(collect(quarter), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / ("quarter.json.gz" if quarter else "books.json.gz")
    if "--record" in options:
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(f"Reproduced the Level 202 report book {target.name}.")
