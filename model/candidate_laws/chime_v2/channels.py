"""Decode Chime II two-channel trials from their recorded comparisons."""

import json
import numpy as np
from ..chime import memory, ticks
from .channels_measure import HERE, DATA, weight


def release_mean(log, y, w, k):
    """Project the conditional Gaussian update on the requested linear reading."""
    s, m = memory.settings(log["level"])
    h = memory.H
    means = np.zeros((*y.shape[:-1], 2))
    means[..., 1] = memory.impulse(log) @ w
    G = np.eye(2) * 1.5
    for i in range(3 * m):
        j = int(i % 3 == 1)
        slope = 1.0 if j else k
        var = 0.5 / s if j else k / s
        recoil = s / 2 if j else s * k / 4
        gain = G[:, j] * slope / (G[j, j] * slope**2 + var)
        means += (y[..., i] - slope * means[..., j])[..., None] * gain
        G -= slope * np.outer(gain, G[j])
        G[1 - j, 1 - j] += recoil
        shear = np.eye(2)
        shear[1 - j, j] = h if j else -h * k / 2
        means = means @ shear.T
        G = shear @ G @ shear.T
    return means


def _ordered(y, j, r, cosine, response):
    # Independent halves. Calibration Q/P moments solve release transport equations.
    half = y.shape[1] // 2
    z = r - response[:, None] * j
    fit = y[:, :half], z[:, :half]
    X, R = fit
    B = np.vstack(
        (
            np.tile([1, 0, 0], (len(cosine), 1)),
            np.stack([cosine, response, np.zeros_like(response)], axis=1),
            np.stack([cosine**2, 2 * cosine * response, response**2], axis=1),
        )
    )
    measured = np.concatenate(
        [(X * X).mean(1) - 0.5, (X * R).mean(1), (R * R).mean(1) - response**2 / 2]
    )
    a, c, b = np.linalg.lstsq(B, measured, rcond=None)[0]
    pred = cosine * a + response * c - 1j * response / 2
    # Held symmetric and causal responses use the signed data before kick subtraction.
    held = r[:, half:] * (y[:, half:] - 1j * j[:, half:] / 2)
    groups = held.reshape(len(held), 4, -1).mean(-1)
    alpha = 4 * (groups[:, 0] * groups[:, 1] + groups[:, 2] * groups[:, 3]) / 2
    beta = 128 * np.pi**2 * np.prod(groups, axis=1)

    # Direct Weyl-polynomial reading. Remove self-pairings including noise. Put back
    # the ordered contraction on each cross pair. No fitted cross covariance.
    def hermite(x, v):
        return [1, x, x**2 - v, x**3 - 3 * x * v, x**4 - 6 * x * x * v + 3 * v * v]

    width_f = X.var(1)[:, None]
    width_g = R.var(1)[:, None]
    f = hermite(y[:, half:], width_f)
    g = hermite(z[:, half:], width_g)
    h = -0.5j * response[:, None]

    def direct(n, m):
        from math import comb, factorial

        return sum(
            comb(n, k) * comb(m, k) * factorial(k) * h**k * f[n - k] * g[m - k]
            for k in range(min(n, m) + 1)
        ).mean(1)

    return np.array(
        [
            pred,
            held.mean(1),
            4 * pred**2,
            alpha,
            128 * np.pi**2 * pred**4,
            beta,
            2 * direct(2, 2),
            16 * np.pi**2 / 3 * direct(4, 4),
            4 * np.pi * np.sqrt(2 / 3) * direct(2, 4),
            4 * np.pi * np.sqrt(2 / 3) * direct(4, 2),
            np.full(len(y), a),
            np.full(len(y), c),
            np.full(len(y), b),
        ]
    )


def _lag_panel(row, se, lag, omitted):
    def pair(x):
        return [float(x.real), float(x.imag)]

    def report(i):
        return dict(held=pair(row[i]), difference_se=se[i].tolist())

    return dict(
        lag=int(lag),
        ordered_prediction=pair(row[0]),
        ordered=report(1),
        omit_preparation=pair(omitted),
        alpha_prediction=pair(row[2]),
        alpha=report(3),
        beta_prediction=pair(row[4]),
        beta=report(5),
        direct_alpha=report(6),
        direct_beta=report(7),
        mixed_24=report(8),
        mixed_42=report(9),
    )


def _finite_filter(a, b, c, w, theta):
    # A finite standing wave is periodic. Exact quadrature on the phase orbit
    # (harmonics -4..4). Compute the connected third moment at one filtered time.
    phase = 2 * np.pi * np.arange(9) / 9
    v = np.stack([np.cos(phase), np.sin(phase) / w], axis=1)
    C = v @ np.array([[a, c + 0.5j], [c - 0.5j, b]]) @ v.T

    def moments(n):
        pair = C**n
        product = C ** (n // 2)
        triple = product[:, :, None] * product[:, None, :] * product[None, :, :]

        def apply(L):
            filt = (
                np.fft.fft(
                    np.exp(1j * L * (theta * np.fft.fftfreq(9, 1 / 9)) ** 3)
                ).real
                / 9
            )
            return [
                float((filt @ pair @ filt).real / pair[0, 0].real),
                float(
                    np.einsum("i,j,k,ijk", filt, filt, filt, triple).real
                    / triple[0, 0, 0].real
                ),
            ]

        out = [apply(L) for L in (1.0, 10.0, 2 * np.pi / theta**3)]
        np.testing.assert_allclose(out[-1], [1, 1], atol=2e-11)
        return out

    return dict(
        return_filter_length=2 * np.pi / theta**3, alpha=moments(2), beta=moments(4)
    )


def decode(log, packet):
    w, k, _ = weight(log)
    if log["records_sha256"] != packet["opening"].item():
        raise ValueError("wrong load record")
    np.testing.assert_allclose(w, packet["weights"], atol=1e-10)
    m = memory.settings(log["level"])[1]
    lags = packet["lags"]
    clock = ticks.verify(packet, m, int(max(lags)), len(log["faces"]))
    means = packet["forecast"]
    np.testing.assert_allclose(
        release_mean(log, packet["preparation_sample"], w, k),
        means[:, :256],
        atol=1e-10,
    )
    h = memory.H
    omega = np.sqrt(k * (1 - h * h * k / 4))
    theta = 2 * np.arcsin(h * np.sqrt(k) / 2)
    A, H = np.cos(lags * theta), np.sin(lags * theta) / omega
    early, kick, late = packet["terminal"].transpose(2, 0, 1)
    y = early - means[..., 0]
    r = late - A[:, None] * means[..., 0] - H[:, None] * means[..., 1]
    omitted = np.mean(late * (early - 1j * kick / 2), axis=1)
    panel = _ordered(y, kick, r, A, H)
    # Delete a matched group within each of the eight split panels.
    blocks = np.arange(y.shape[1]) % 32
    estimates = np.stack(
        [
            _ordered(y[:, blocks != i], kick[:, blocks != i], r[:, blocks != i], A, H)
            for i in range(32)
        ]
    )
    differences = estimates - estimates[:, [0, 0, 2, 2, 4, 4, 2, 4, 8, 9, 10, 11, 12]]
    differences[:, 8:] = estimates[:, 8:]
    se = np.stack(
        (differences.real.std(0), differences.imag.std(0)), axis=-1
    ) * np.sqrt(31)
    a, c, b = panel[10:, 0].real
    return dict(
        trials_per_lag=len(blocks),
        counts=clock,
        frequency=float(theta),
        release_xx_xp_pp=[float(a), float(c), float(b)],
        release_se=se[10:, 0, 0].tolist(),
        readings=[
            _lag_panel(row, err, n, bare)
            for row, err, n, bare in zip(panel.T, se.transpose(1, 0, 2), lags, omitted)
        ],
        finite_filter=_finite_filter(a, b, c, omega, theta),
    )


def audit():
    from . import channels_limit

    out = {}
    for level in (0, 1):
        log = json.loads((HERE / "records" / str(level) / "home.json").read_text())
        with np.load(DATA / f"level_{level}.npz") as packet:
            out[str(level)] = decode(log, dict(packet))
    out["continuum_check"] = channels_limit.audit()
    return out


if __name__ == "__main__":
    print(json.dumps(audit(), allow_nan=False, indent=2))
