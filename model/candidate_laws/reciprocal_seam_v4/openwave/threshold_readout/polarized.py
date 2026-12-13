"""Independent cut drives, their time averages and the stationary phase Hessian."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm, schur

from . import dressing as d
from ...runner import check

PORTS = np.array([d.A, d.B]).T
EYE = np.eye(15)
LAUNCH = np.ones(15) / np.sqrt(15)


def single(chart, source, cal):
    """One illuminated profile. Read only the cuts of the other profile."""
    banks = []
    means = []
    limits = []
    errors = []
    for sign in (-1, 1):
        drive = sign * PORTS[:, source]
        bank, m, _, spec = d.trial(chart, drive, cal["g"], cal["chi"])
        other = PORTS[d.CUTS, 1 - source]
        banks.append([row for row, use in zip(bank, other, strict=True) if use])
        means.append(m @ other)
        limit, err = spec[2 - source]
        limits.append(limit)
        errors.append(err)
    return dict(
        minus_plus=banks,
        response=((means[1] - means[0]) / 2).tolist(),
        long_mean=(limits[1] - limits[0]) / 2,
        window_numerator=sum(errors) / 2,
    )


def derivatives(layers, dx, dy):
    # The triangular exponential inserts two linear terms in order.
    # Sum both orders. The direct scalar square is restored separately.
    def ordered(a, b):
        z = np.zeros_like(EYE)
        out = np.eye(45)
        for h in layers:
            block = np.block([[h, a, z], [z, h, b], [z, z, h]])
            out = expm(-1j * block) @ out
        return out[:15]

    a, b = ordered(dx, dy), ordered(dy, dx)
    return a[:, :15], a[:, 15:30], b[:, 15:30], a[:, 30:] + b[:, 30:]


def weak(chart, chi):
    s, fields = d.sector(chart, np.zeros(5, int))
    layers = [s._generator(layer) for layer in s.layers]
    u = np.eye(15)
    for h in layers:
        u = expm(-1j * h) @ u
    t, w = schur(u, output="complex")
    lam = np.diag(t)
    gaps = lam[None, :] - lam[:, None]
    assert np.linalg.norm(t - np.diag(lam)) < 1e-13
    spacing = abs(gaps + EYE).min()
    assert spacing > 0.01
    c = w.conj().T @ LAUNCH
    weights = abs(c) ** 2
    modes = np.empty((2, 2))
    launch = np.empty((2, 2))
    curvature = np.empty((2, 2))
    conjugate = np.empty((2, 2))
    obs = [np.diag(v) for v in (fields @ PORTS).T]

    def rotate(a):
        return w.conj().T @ a @ w

    for i, x in enumerate(obs):
        for j, y in enumerate(obs):
            base, a, b, h = derivatives(layers, 2 * chi * x, 2 * chi * y)
            np.testing.assert_allclose(base, u, rtol=0, atol=1e-13)
            a, b, h = map(rotate, (a, b, h))
            # Derivative of eigenvectors in a gauge with no diagonal drift.
            k = b / (gaps + EYE)
            np.fill_diagonal(k, 0)
            np.testing.assert_allclose(k + k.conj().T, 0, rtol=0, atol=1e-12)
            v = rotate(x)
            modes[i, j] = weights @ np.diag(v @ k - k @ v).real
            dp = -2 * np.real(c.conj() * (k @ c))
            launch[i, j] = dp @ np.diag(v).real
            # Mixed phase derivative for these same branches and weights.
            q = (a * b.T + b * a.T) / (gaps.T + EYE)
            np.fill_diagonal(q, 0)
            mixed = h.diagonal() + q.sum(1)
            dd = 1j * (mixed / lam - a.diagonal() * b.diagonal() / lam**2)
            assert np.max(abs(dd.imag)) < 1e-11
            curvature[i, j] = weights @ dd.real / (6 * chi)
            # For exp(-i theta), d theta = i d lambda / lambda.
            # Read the branch slope first, then vary the launch weights.
            slope = 1j * a.diagonal() / lam
            assert np.max(abs(slope.imag)) < 1e-11
            conjugate[i, j] = curvature[i, j] + dp @ slope.real / (6 * chi)
    np.testing.assert_allclose(curvature, curvature.T, atol=1e-12, rtol=0)
    gains = [1 + v @ curvature @ v / 4 for v in (np.array([1, 1]), np.array([1, -1]))]
    return dict(
        minimum_spacing=float(spacing),
        boundary=(modes + launch).tolist(),
        reweighting=launch.tolist(),
        fixed_weights=modes.tolist(),
        conjugate_same_launch=conjugate.tolist(),
        phase_hessian_induced=curvature.tolist(),
        mixed_price_derivative=float(2 * chi * curvature[0, 1]),
        stationary_gains=[float(x) for x in gains],
    )


def read(mounted=False):
    raw = Path(d.__file__).with_suffix(".json").read_bytes()
    src = json.loads(raw)
    chart = d.wiring(mounted)
    check(chart, src["chart"])
    cal = d.calibrate(chart)
    check(cal, src["calibration"])
    return dict(
        dressing_sha256=sha256(raw).hexdigest(),
        **{k: chart[k] for k in ("manifest_sha256", "release", "seed", "holders")},
        sweeps=list(d.STOPS),
        window=d.WINDOW,
        inner_to_outer=single(chart, 1, cal),
        outer_to_inner=single(chart, 0, cal),
        weak=weak(chart, cal["chi"]),
    )


if __name__ == "__main__":
    d.m.cli(read, __file__)
