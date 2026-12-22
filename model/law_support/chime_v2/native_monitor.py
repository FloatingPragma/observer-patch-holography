"""Question 2a. Passive reader, restricted to the enrolled atlas and ongoing pointers."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def digest(array):
    return sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


def basis(faces):
    area = np.bincount(faces.ravel()) / 6
    ij, counts = np.unique(
        np.sort(
            np.stack((faces.ravel(), np.roll(faces, 1, axis=1).ravel()), axis=1), axis=1
        ),
        axis=0,
        return_counts=True,
    )
    assert (counts == 2).all() and np.isin(6 * area, [5, 6]).all()
    b = np.zeros((len(ij), len(area)))
    b[np.arange(len(ij)), ij[:, 0]] = 1
    b[np.arange(len(ij)), ij[:, 1]] = -1
    b /= np.sqrt(area)
    k, v = np.linalg.eigh(b.T @ b)
    assert abs(k[0]) < 1e-10 and k[1] > 1e-10
    return k[1:], v[:, 1:], b @ v[:, 1:] / np.sqrt(k[1:])


def estimate(k, x, z, p, mask, impulse=None):
    dp = -np.diff(p, axis=0)
    if impulse is not None:
        dp += impulse[1:]
    n = (dp * (x[1:] + z[:-1]) / 2 * np.sqrt(k)).sum(axis=0)[mask]
    d = (k * x[1:] * z[:-1]).sum(axis=0)[mask]
    h = n.sum() / d.sum()
    # Cluster all overlapping observations of one degenerate eigenspace.
    shells, labels = np.unique(k[mask].round(8), return_inverse=True)
    residual = np.bincount(labels, weights=n - h * d)
    size = len(shells)
    return dict(
        modes=int(mask.sum()),
        shells=size,
        h=float(h),
        shell_se=float(
            np.linalg.norm(residual) * np.sqrt(size / (size - 1)) / abs(d.sum())
        )
        if size > 1
        else None,
    )


def peaks(k, x, z, p, h):
    # No predicted frequency used in finding the observed peak.
    m = len(x)

    def spectrum(order):
        return sum(
            abs(np.fft.rfft(q[order], axis=0)) ** 2 for q in (x, z, np.sqrt(2) * p)
        )[1:]

    spectra = spectrum(slice(None)), spectrum(np.random.default_rng(818).permutation(m))
    results = []
    for key in np.unique(k.round(8)):
        members = k.round(8) == key
        obs, shuffled = [
            int(1 + np.argmax(spec[:, members].sum(axis=1))) for spec in spectra
        ]
        wave = float(np.mean(k[members]))
        results.append(
            dict(k=wave, count=int(members.sum()), peak=obs, shuffled=shuffled)
        )

    def score(limit):
        data = [r for r in results if r["k"] < limit]
        if not data:
            return None
        q, obs, control = [
            np.array([r[name] for r in data]) for name in ("k", "peak", "shuffled")
        ]
        pred = 2 * np.arcsin(h * np.sqrt(q) / 2) * m / (2 * np.pi)

        def errors(diff):
            return dict(
                mean_absolute_bins=float(np.mean(abs(diff))),
                rms_bins=float(np.linalg.norm(diff) / np.sqrt(len(diff))),
                within_one_bin=int((abs(diff) <= 1).sum()),
            )

        return dict(
            shells=len(q),
            wave=errors(obs - pred),
            shuffled=errors(control - pred),
            best_quadratic_in_sample=errors(obs - q * (q @ obs) / (q @ q)),
            first_expected=float(pred[0]),
        )

    return dict(
        bin_radians=float(2 * np.pi / m),
        held_below_six=score(6),
        long_below_one=score(1),
        shells=results,
    )


def passive_covariance(k, x, z, p, h, variance, lag):
    # The two X reports here see the same position on opposite sides of a count.
    x, z, p = x[1:], z[:-1], p[1:]
    d = h * np.sqrt(k)
    xm = (x + z) * 0.5
    energy = x * z + p * p - variance / 2 + d * xm * p
    cross = (
        xm[lag:] * xm[:-lag]
        + p[lag:] * p[:-lag]
        + 0.5 * d * (xm[lag:] * p[:-lag] + xm[:-lag] * p[lag:])
    )
    theta = 2 * np.arcsin(d / 2)
    mask = k < 6
    start = energy[:-lag, mask].sum(axis=0)
    target = start * np.cos(lag * theta[mask])
    measured = cross[:, mask].sum(axis=0)
    scale = np.sum(start)
    window = max(1, len(energy) // 4)
    mean_growth = np.mean(energy[-window:] - energy[:window])
    return dict(
        lag_counts=lag,
        measured_normalized_cross=float(np.sum(measured) / scale),
        wave_normalized_cross=float(np.sum(target) / scale),
        frozen_normalized_cross=1.0,
        all_mode_mean_energy_change=float(mean_growth),
        predicted_change=float((len(energy) - window) * k.mean() / variance),
    )


def read(directory):
    faces = np.asarray(json.loads((directory / "home.json").read_text())["faces"])
    with np.load(directory / "meter.npz", allow_pickle=False) as f:
        edge, rate = f["edge"], f["rate"]
    m = len(edge)
    with np.load(directory / "counts.npz", allow_pickle=False) as f:
        counts = f["home_writes"][:m]
    assert (
        counts.shape == (m, len(faces))
        and (counts == np.arange(1, m + 1)[:, None]).all()
    )
    k, V, E = basis(faces)
    x, z = (edge @ E).transpose(1, 0, 2)
    p = rate @ V
    variance = float(np.mean((edge[1:, 0] - edge[:-1, 1]) ** 2) * 0.5)
    train = estimate(k, x, z, p, k >= 6)
    test = estimate(k, x, z, p, k < 6)
    h = train["h"]
    return dict(
        homes=len(faces),
        counts=m,
        sha256={
            key: digest(array)
            for key, array in zip(
                ("faces", "edge", "rate", "count_prefix"), (faces, edge, rate, counts)
            )
        },
        edge_noise_variance=variance,
        train=train,
        test=test,
        spectra=peaks(k, x, z, p, h),
        covariances=[
            passive_covariance(k, x, z, p, h, variance, r)
            for r in (1, 4, 8, 16)
            if r < m - 1
        ],
    )


def audit():
    return {str(level): read(HERE / "records" / str(level)) for level in range(4)}


if __name__ == "__main__":
    (HERE / "native_monitor.json").write_text(
        json.dumps(audit(), allow_nan=False, indent=2) + "\n"
    )
