"""Time traces from local kicks on fresh preparations. The reader runs separately."""

import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from ..chime import memory, ticks

ROOT = Path(__file__).parent / "wave"
AMPLITUDE = 4096.0
REPEATS = 8


def acquire(log):
    """Fresh independent releases. Read every corner once per count with recoil."""
    level = log["level"]
    edges, area, _, _ = memory.chart(log)
    n = len(area)
    B = csr_matrix(
        (
            np.tile([1.0, -1.0], len(edges)) / np.sqrt(area[edges.ravel()]),
            (np.repeat(np.arange(len(edges)), 2), edges.ravel()),
        ),
        shape=(len(edges), n),
    )
    seed = 87276 + level
    rng = np.random.default_rng(seed)
    h = memory.H
    s, rounds = memory.settings(level)
    receipts = ticks.Receipts(log)
    # Batch 3 locations and one no-phase release, with both signs independently.
    sources = list(log["faces"][0]) + [log["faces"][0][0]]
    size = len(sources) * 2 * REPEATS
    shape = (n, size)

    def noise(dims=shape):
        return rng.standard_normal(dims)

    x, p = noise() * np.sqrt(1.5), noise() * np.sqrt(1.5)
    p += memory.impulse(log)[:, None]
    # Ignore preparation pointers. Marginalizing the Gaussian instrument retains recoil.
    for _ in range(rounds):
        for i in range(2):
            p += B.T @ (-h / 2 * (B @ x) + np.sqrt(s / 4) * noise((len(edges), size)))
            if i == 0:
                x += h * p + np.sqrt(s / 2) * noise()
        receipts.close()
    receipts.first()
    active = slice(0, 6 * REPEATS)
    readings = []
    for count in range(4 * 2**level + 1):
        if count:
            p[:, active] -= h / 2 * (B.T @ (B @ x[:, active]))
            x[:, active] += h * p[:, active]
            p[:, active] -= h / 2 * (B.T @ (B @ x[:, active]))
            receipts.close()
        readings.append((x + noise() / np.sqrt(2)).T.reshape(4, 2, REPEATS, n))
        p += noise() / np.sqrt(2)
        if count == 0:
            p[np.repeat(sources, 2 * REPEATS), np.arange(size)] += AMPLITUDE * np.tile(
                np.repeat([1.0, -1.0], REPEATS), 4
            )
    return dict(
        pointer=np.stack(readings, axis=-2).astype("<f4"),
        seed=seed,
        sources=sources,
        amplitude=AMPLITUDE,
        thermal_occupation=1,
        source_hash=log["records_sha256"],
        **receipts.packet(),
    )


def save():
    for level in range(4):
        path = ROOT.parents[1] / "chime" / "records" / str(level) / "home.json"
        raw = acquire(json.loads(path.read_text()))
        np.savez_compressed(ROOT / f"{level}.npz", **raw)
        print(level, raw["pointer"].shape, flush=True)


def _rms(x):
    return float(np.sqrt(np.mean(x * x)))


def _frequency(y, d):
    """Two counts fix a candidate frequency. Use paired trajectories for its error."""

    def angle(t):
        ratio = t[2 * d] / (2 * t[d])
        if abs(ratio) >= 1:
            raise ValueError("unresolved frequency")
        return np.arccos(ratio) / d

    estimate = angle(y.mean(axis=0))
    leave = np.array(
        [angle(np.delete(y, i, axis=0).mean(axis=0)) for i in range(len(y))]
    )
    return float(estimate), float(leave.std() * np.sqrt(len(y) - 1))


def decode(log, raw):
    """Fit onset and predict later returns. No state or preparation noise is input."""
    from ..chime.conditioning import modes

    level = log["level"]
    d = 2**level
    expected = list(log["faces"][0]) + [log["faces"][0][0]]
    if (
        str(raw["source_hash"]) != log["records_sha256"]
        or int(raw["thermal_occupation"]) != 1
        or list(raw["sources"]) != expected
        or float(raw["amplitude"]) != AMPLITUDE
    ):
        raise ValueError("mismatched preparation or source")
    m = memory.settings(level)[1]
    assert 4 * d <= m
    clock = ticks.verify(raw, m, 4 * d, len(log["faces"]))
    k, V, B = modes(log)
    pointer = np.asarray(raw["pointer"], dtype=float)
    if pointer.shape != (4, 2, REPEATS, 4 * d + 1, len(V)) or not np.all(
        np.isfinite(pointer)
    ):
        raise ValueError("incomplete detector records")
    signed = (pointer[:, 0] - pointer[:, 1]) / (2 * AMPLITUDE)
    times = np.arange(4 * d + 1)
    bands = []
    for group in [slice(0, 3), slice(3, 8)]:
        U = V[:, group]
        value = float(k[group][0])
        if np.ptp(k[group]) > 1e-8:
            raise ValueError("split detector band")
        # Normalization gives unit response to the local input before evolution.
        projection = U @ U[expected].T
        projection /= np.sum(U[expected] ** 2, axis=1)
        trials = np.einsum("irst,ti->irs", signed, projection)
        f = [_frequency(trace, d) for trace in trials[:3]]
        mean = trials.mean(axis=1)
        h = memory.H
        angle = float(2 * np.arcsin(h * np.sqrt(value) / 2))
        target = h * np.sin(times * angle) / np.sin(angle)
        acoustic = np.sin(times * h * np.sqrt(value)) / np.sqrt(value)
        # The first direction at counts d, 2d sets the two parameters.
        forecast = mean[0, d] * np.sin(times * f[0][0]) / np.sin(d * f[0][0])
        held = slice(2 * d + 1, None)
        observed = mean[1:3, held]
        bands.append(
            dict(
                rank=U.shape[1],
                k=value,
                angular_per_count=[v[0] for v in f],
                angular_se=[v[1] for v in f],
                predicted=angle,
                scaled_low_frequency_ratio=f[0][0] / (h * np.sqrt(value)),
                null_rms=_rms(mean[:, 0]),
                muted_rms=_rms(mean[3, held]),
                observed_rms=_rms(observed),
                empirical_prediction_rms_error=_rms(observed - forecast[held]),
                gate_rms_error=_rms(observed - target[held]),
                long_wave_rms_error=_rms(observed - acoustic[held]),
                held_noise_rms=_rms(trials[1:3, :, held].std(axis=1, ddof=1))
                / np.sqrt(REPEATS),
            )
        )
    return dict(
        clock=clock,
        level=level,
        paired_trials=REPEATS,
        fitted_counts=[d, 2 * d],
        held_counts=[2 * d + 1, 4 * d],
        bands=bands,
    )


def audit(log):
    """Read the completed wave experiment attached to this load receipt."""
    with np.load(ROOT / f"{log['level']}.npz") as raw:
        return decode(log, raw)


if __name__ == "__main__":
    save()
