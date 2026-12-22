"""Separate feedback control for the finite monitor. See RESET.md."""

from math import sqrt

import numpy as np

from . import finite as f


def _run(level, rounds, *, feedback, relative_only):
    d = 64
    seed = 314159 + level
    rng = np.random.default_rng(seed)
    lower = np.diag(np.sqrt(np.arange(1, d, dtype=float)), 1)
    x = (lower + lower.T) / sqrt(2)
    p = (lower - lower.T) / (1j * sqrt(2))
    z, U = np.linalg.eigh(x)
    W = (1j ** np.arange(d))[:, None] * U
    if relative_only:
        axes = np.array([[sqrt(2), 0], [0, 1 / sqrt(2)], [0, -1 / sqrt(2)]])
        spectra = (sqrt(2) * z, z / sqrt(2), -z / sqrt(2))
        psi = np.zeros(d, dtype=complex)
    else:
        axes = f._AXES
        spectra = (z[:, None] - z[None, :], z[:, None], z[None, :])
        psi = np.zeros((d, d), dtype=complex)
    psi.flat[0] = 1
    n = psi.ndim
    J = np.kron([[0.0, 1.0], [-1.0, 0.0]], np.eye(n))
    m = np.zeros(2 * n)
    V = np.eye(2 * n) / 2
    labels, peak = [], 0.0

    def axis_change(wave, mat):
        return mat @ wave if n == 1 else mat @ wave @ mat.T

    def recenter(i):
        # Reduce x by m_x with exp(+i m_x P), then p by m_p with exp(-i m_p X).
        shift = (W * np.exp(1j * m[i] * z)) @ W.conj().T
        phase = (U * np.exp(-1j * m[n + i] * z)) @ U.T
        return phase @ shift

    def edge(wave):
        return d * max(
            float(np.linalg.norm(slab)) ** 2 for slab in (wave[-1], wave[..., -1])
        )

    for t, (name, s, h) in enumerate(f._schedule(level, rounds)):
        idx = ("difference", "p1", "p2").index(name)
        values = spectra[idx]
        mat = U if idx == 0 else W
        wave = axis_change(psi, mat.conj().T)
        probs = np.abs(wave.ravel()) ** 2
        j = rng.choice(len(probs), p=probs / probs.sum())
        y = np.broadcast_to(values, wave.shape).flat[j] + rng.normal() / sqrt(2 * s)
        k = int(np.floor(y / f._WIDTH + f._BINS / 2))
        if not 0 < k < f._BINS - 1:
            raise ValueError("no bin centre calibration for overflow")
        labels.append(k)
        y0 = f._centre(k)
        wave *= f._instrument(y0 - values, s, k) * np.exp(-0.5j * h * values**2)
        psi = axis_change(wave / np.linalg.norm(wave), mat)
        peak = max(peak, edge(psi))

        # Only the transmitted bin enters the feedback calculation.
        a = axes[idx]
        c, u = V @ a, J @ a
        w = a @ c + 1 / (2 * s)
        m += c * ((y0 - a @ m) / w)
        V += (s / 2) * np.outer(u, u) - np.outer(c, c) / w
        S = np.eye(2 * n) + h * np.outer(u, a)
        m, V = S @ m, S @ V @ S.T
        if feedback and t % 4 == 3:
            psi = recenter(0) @ psi
            if n == 2:
                psi = psi @ recenter(1).T
            peak = max(peak, edge(psi))
            m.fill(0.0)
    norm_error = abs(float(np.vdot(psi, psi).real) - 1)
    if norm_error > 1e-8:
        raise ArithmeticError("norm drift")
    acted = [x @ psi, p @ psi] if n == 1 else [x @ psi, psi @ x.T, p @ psi, psi @ p.T]
    acts = np.asarray(acted).reshape(2 * n, -1)
    mean = (acts @ psi.ravel().conj()).real
    cov = (acts.conj() @ acts.T).real - np.outer(mean, mean)
    a = axes[0]
    common = np.array([1.0, 1.0, 0.0, 0.0]) / sqrt(2)
    return dict(
        level=level,
        rounds=rounds,
        seed=seed,
        feedback=feedback,
        relative_only=relative_only,
        bins=labels,
        norm_error=norm_error,
        gaussian_common_x_variance=None if n == 1 else float(common @ V @ common),
        finite_common_x_variance=None if n == 1 else float(common @ cov @ common),
        max_covariance_error=float(np.max(np.abs(cov - V))),
        peak_commutator_deficit=peak,
        next_difference_mean_error=float(a @ (mean - m)),
        next_difference_variance_error=float(a @ (cov - V) @ a),
    )


def audit():
    results = [
        _run(level, 32, feedback=on, relative_only=relative)
        for level in (0, 3)
        for relative in (False, True)
        for on in (False, True)
    ]
    for on in (False, True):
        results.append(_run(3, 448, feedback=on, relative_only=True))
    a = 1 + 448 * f._H / 8
    return dict(
        levels_per_oscillator=64,
        bits=f._BITS,
        width=f._WIDTH,
        common_mode_448=dict(
            ideal_variance=(a * a + (448 * f._H) ** 2) / (2 * a),
            finite_pair_upper_bound=4 * (64 - 1),
        ),
        trials=results,
    )


if __name__ == "__main__":
    import json

    print(json.dumps(audit(), allow_nan=False))
