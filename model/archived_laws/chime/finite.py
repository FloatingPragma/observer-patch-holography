"""Chime diagnostic on two finite oscillators. Calibration and scope in FINITE.md."""

from __future__ import annotations

from math import sqrt

import numpy as np
from scipy.special import ndtr


_H = 1 / 3
_STEPS = (("difference", 0.5), ("p1", 1.0), ("p2", 1.0), ("difference", 0.5))
_CUTS = (4, 8, 16, 32, 64)
_BITS = 12
_BINS = 1 << _BITS
_WIDTH = 64 / _BINS
_AXES = np.array([[1.0, -1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]])
_J = np.kron([[0.0, 1.0], [-1.0, 0.0]], np.eye(2))


def _schedule(level, rounds):
    for _ in range(rounds):
        for name, fraction in _STEPS:
            yield name, fraction * _H / (2**level), fraction * _H


def _gaussian(level, rounds, readings):
    """Exact Gaussian filter. No oscillator matrices or Fock cutoff."""
    mean, cov = np.zeros(4), np.eye(4) / 2
    for (name, s, h), y in zip(_schedule(level, rounds), readings, strict=True):
        a = _AXES[("difference", "p1", "p2").index(name)]
        c, kick = cov @ a, _J @ a
        variance = a @ c + 1 / (2 * s)
        mean += c * ((y - a @ mean) / variance)
        cov += (s / 2) * np.outer(kick, kick) - np.outer(c, c) / variance
        shear = np.eye(4) + h * np.outer(kick, a)
        mean, cov = shear @ mean, shear @ cov @ shear.T
    return mean, cov


def _centre(k):
    return (k + 0.5 - _BINS / 2) * _WIDTH


def _instrument(offset, s, k):
    """Square root of integrated effects including both overflow tails."""
    z = sqrt(2 * s)
    lo = (offset - _WIDTH / 2) * z if k else -np.inf
    hi = (offset + _WIDTH / 2) * z if k < _BINS - 1 else np.inf
    # Compute a difference of small tails when the bin is far to the right.
    return np.sqrt(np.where(offset > 0, ndtr(-lo) - ndtr(-hi), ndtr(hi) - ndtr(lo)))


def _finite(d, level, rounds, *, bins=None, rng=None, continuous=False, phase=True):
    """Draw a finite record or condition on a specified one, retaining amplitudes."""
    annihilator = np.diag(np.sqrt(np.arange(1, d, dtype=float)), 1)
    x = (annihilator + annihilator.T) / sqrt(2)
    p = (annihilator - annihilator.T) / (1j * sqrt(2))
    eigenvalues, basis = np.linalg.eigh(x)
    pbasis = (1j ** np.arange(d))[:, None] * basis
    u, v = eigenvalues[:, None], eigenvalues[None, :]
    spectra = {"difference": u - v, "p1": u, "p2": v}
    psi = np.zeros((d, d), dtype=complex)
    psi[0, 0] = 1
    labels, peak_edge = [], 0.0
    for i, (name, s, h) in enumerate(_schedule(level, rounds)):
        rotate = basis if name == "difference" else pbasis
        wave = rotate.conj().T @ psi @ rotate.conj()
        values = spectra[name]
        if bins is None:
            # Sample the mixture. This auxiliary index is never read or projected.
            probs = np.abs(wave.ravel()) ** 2
            j = rng.choice(len(probs), p=probs / probs.sum())
            y = np.broadcast_to(values, wave.shape).flat[j] + rng.normal() / sqrt(2 * s)
            k = min(_BINS - 1, max(0, int(np.floor(y / _WIDTH + _BINS / 2))))
        else:
            k = bins[i]
        labels.append(k)
        offset = _centre(k) - values
        factor = np.exp(-s * offset**2 / 2) if continuous else _instrument(offset, s, k)
        wave *= factor * np.exp(-0.5j * h * values**2 * phase)
        wave /= np.linalg.norm(wave)
        psi = rotate @ wave @ rotate.T
        peak_edge = max(
            peak_edge,
            *(float(np.vdot(edge, edge).real) for edge in (psi[-1, :], psi[:, -1])),
        )
    acted = np.array([x @ psi, psi @ x.T, p @ psi, psi @ p.T]).reshape(4, -1)
    mean = (acted @ psi.ravel().conj()).real
    cov = (acted.conj() @ acted.T).real - np.outer(mean, mean)
    return labels, mean, cov, d * peak_edge


def _comparison(result, exact):
    _, m, v, edge = result
    m0, v0 = exact
    return {
        "max_mean_error": float(np.max(np.abs(m - m0))),
        "max_covariance_error": float(np.max(np.abs(v - v0))),
        "next_difference_mean_error": float(_AXES[0] @ (m - m0)),
        "next_difference_variance_error": float(_AXES[0] @ (v - v0) @ _AXES[0]),
        "peak_commutator_deficit": edge,
    }


def _single(d):
    """One x write, then a fresh p detector. Average over all registered outcomes."""
    lower = np.diag(np.sqrt(np.arange(1, d, dtype=float)), 1)
    x = (lower + lower.T) / sqrt(2)
    p = (lower - lower.T) / (1j * sqrt(2))
    z, basis = np.linalg.eigh(x)
    boundaries = np.linspace(-32.0, 32.0, _BINS + 1)
    boundaries[0], boundaries[-1] = -np.inf, np.inf
    cdf = ndtr(sqrt(2 * _H) * (boundaries[:, None] - z))
    effects = np.diff(cdf, axis=0)
    # A column for each unnormalised branch. Their squared norms are its weights.
    branches = np.sqrt(effects.T) * basis[0, :, None]
    registers = basis @ branches
    propagated = basis @ (np.exp(-0.5j * _H * z**2)[:, None] * branches)
    return {
        "levels": d,
        "completeness_error": float(np.max(np.abs(effects.sum(axis=0) - 1))),
        "p_second_moment_after_write": float(np.sum(np.abs(p @ propagated) ** 2)),
        "p_second_moment_phase_disabled": float(np.sum(np.abs(p @ registers) ** 2)),
    }


def _trial(level, rounds):
    seed = 314159 + level
    sampled = _finite(_CUTS[-1], level, rounds, rng=np.random.default_rng(seed))
    labels = sampled[0]
    if min(labels) == 0 or max(labels) == _BINS - 1:
        raise ValueError("overflow bin has no calibrated centre for this comparison")
    exact = _gaussian(level, rounds, list(map(_centre, labels)))
    m, v = exact
    a = _AXES[0]
    results = []
    for d in _CUTS:
        binned = _finite(d, level, rounds, bins=labels)
        smooth = _finite(d, level, rounds, bins=labels, continuous=True)
        results.append(
            {
                "levels_per_oscillator": d,
                "continuous": _comparison(smooth, exact),
                "binned": _comparison(binned, exact),
            }
        )
    return {
        "strength_level": level,
        "rounds": rounds,
        "seed": seed,
        "bins": labels,
        "record_bits": _BITS * len(labels),
        "gaussian_mean": m.tolist(),
        "gaussian_covariance": v.tolist(),
        "gaussian_next_difference_mean": float(a @ m),
        "gaussian_next_difference_variance": float(a @ v @ a + 2**level / _H),
        "finite_next_difference_mean": float(a @ sampled[1]),
        "finite_next_difference_variance": float(a @ sampled[2] @ a + 2**level / _H),
        "cutoffs": results,
        "phase_disabled": _comparison(
            _finite(_CUTS[-1], level, rounds, bins=labels, phase=False), exact
        ),
    }


def audit():
    """Reproducible local diagnostic. No output directories or simulator data needed."""
    return {
        "scope": "Two independent oscillators on a single monitored edge. No sphere.",
        "coordinates": ["x1", "x2", "p1", "p2"],
        "initial_variance": 0.5,
        "h": _H,
        "strength": "h / 2**strength_level",
        "ordered_observables_and_fractions": [list(row) for row in _STEPS],
        "source_levels_per_oscillator": _CUTS[-1],
        "bits_per_pointer": _BITS,
        "width": _WIDTH,
        "first_centre": _centre(0),
        "outer_bins_include_tails": True,
        "next_probe": "continuous x1 minus x2 pointer at half strength",
        "single_oscillator": {
            "strength_and_phase": _H,
            "initial_p_second_moment": 0.5,
            "gaussian_after_write": (1 + _H + _H**2) / 2,
            "gaussian_phase_disabled": (1 + _H) / 2,
            "cutoffs": [_single(d) for d in _CUTS],
        },
        "trials": [_trial(level, rounds) for level in (0, 3) for rounds in (1, 8, 32)],
    }


if __name__ == "__main__":
    import json

    print(json.dumps(audit(), allow_nan=False))
