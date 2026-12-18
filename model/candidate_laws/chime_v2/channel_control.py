"""Regenerate all channel reports and check what survives removing the signed kick."""

from hashlib import sha256
import json

import numpy as np

from ..chime import memory, sphere, ticks
from .channels import _ordered
from .channels_measure import DATA, HERE, _batch, weight


def _regression(log, w, k):
    """One joint linear solve for the release forecast using only earlier reports."""
    s, m = memory.settings(log["level"])
    h = memory.H
    # Column 0 is a constant. Every other column multiplies a distinct N(0,1).
    state = np.zeros((2, 3 + 6 * m))
    state[1, 0] = memory.impulse(log) @ w
    state[:, 1:3] = np.sqrt(1.5) * np.eye(2)
    reports = []
    for i in range(3 * m):
        if i % 3 == 1:
            axis, slope, variance, recoil, step = 1, 1, 1 / (2 * s), s / 2, h
        else:
            axis, slope, variance, recoil, step = 0, k, k / s, s * k / 4, -h * k / 2
        row = slope * state[axis]
        row[3 + 2 * i] = np.sqrt(variance)
        reports.append(row)
        state[1 - axis] += step * state[axis]
        state[1 - axis, 4 + 2 * i] = np.sqrt(recoil)
    reports = np.stack(reports)
    load = reports[:, 1:]
    gain = np.linalg.solve(load @ load.T, load @ state[:, 1:].T)
    return lambda y: (y - reports[:, 0]) @ gain + state[:, 0]


def _polynomials(y, z, H):
    """Independent recurrence for derivatives of the bivariate generating function."""
    half = y.shape[1] // 2
    a, b = (u[:, :half].var(1, keepdims=True) for u in (y, z))
    u, v = y[:, half:], z[:, half:]
    cross = -0.5j * H[:, None]
    d = {(0, 0): 1}
    for j in range(1, 5):
        d[0, j] = v * d[0, j - 1] - (j - 1) * b * d.get((0, j - 2), 0)
    for i in range(1, 5):
        for j in range(5):
            d[i, j] = (
                u * d[i - 1, j]
                - (i - 1) * a * d.get((i - 2, j), 0)
                + j * cross * d.get((i - 1, j - 1), 0)
            )
    scale = 4 * np.pi * np.sqrt(2 / 3)
    return np.stack(
        [2 * d[2, 2], 16 * np.pi**2 / 3 * d[4, 4], scale * d[2, 4], scale * d[4, 2]]
    ).mean(-1)


def _maximum(x):
    if not np.isfinite(x).all():
        raise ArithmeticError("nonfinite channel comparison")
    return float(np.max(np.abs(x)))


def _controls(packet, k, lags):
    # Propagate the two initial unit vectors directly, independently of the
    # dispersion formula used by channels.decode.
    h = memory.H
    half_step = np.array([[1, 0], [-h * k / 2, 1]])
    step = half_step @ np.array([[1, h], [0, 1]]) @ half_step
    A, H = np.stack([np.linalg.matrix_power(step, t)[0] for t in lags]).T
    x, p = packet["forecast"].transpose(2, 0, 1)
    early, kick, late = packet["terminal"].transpose(2, 0, 1)
    y = early - x
    r = late - A[:, None] * x - H[:, None] * p
    z = r - H[:, None] * kick
    panel = _ordered(y, kick, r, A, H)
    muted = _ordered(y, np.zeros_like(kick), z, A, H)
    half = y.shape[1] // 2
    causal = (kick * r)[:, half:]
    np.testing.assert_allclose(-2 * panel[1].imag, causal.mean(1), atol=1e-12)
    np.testing.assert_array_equal(muted[1].imag, 0)
    np.testing.assert_array_equal(muted[6:10], panel[6:10])
    direct = _polynomials(y, z, H)
    np.testing.assert_allclose(direct, panel[6:10], atol=1e-11, rtol=1e-11)
    # Omit matching blocks from both halves so uncertainty includes the
    # empirical widths. Keep the mixed comparison even when it looks poor.
    blocks = np.arange(2 * half) % 32
    replicas = np.stack(
        [_polynomials(y[:, blocks != i], z[:, blocks != i], H) for i in range(32)]
    )
    mixed_se = np.sqrt(31) * replicas.real.std(0)[2]
    return {
        "max_direct_recurrence_error": _maximum(direct - panel[6:10]),
        "max_direct_and_mixed_change_without_signed_kick": _maximum(
            muted[6:10] - panel[6:10]
        ),
        "lags": [
            dict(
                lag=t,
                response_from_transport=float(H[i]),
                held_signed_response=float(causal[i].mean()),
                held_signed_response_se=float(causal[i].std(ddof=1) / np.sqrt(half)),
                held_linear_imag=float(panel[1, i].imag),
                muted_linear_imag=float(muted[1, i].imag),
                mixed_24_real=float(direct[2, i].real),
                mixed_24_real_se=float(mixed_se[i]),
                mixed_24_real_in_se=float(direct[2, i].real / mixed_se[i]),
            )
            for i, t in enumerate(lags)
        ],
    }


def check(level):
    home = HERE / "records" / str(level) / "home.json"
    archive = DATA / f"level_{level}.npz"
    log = json.loads(home.read_text())
    sphere.verify(log)
    np.testing.assert_array_equal(sphere.last_pass_gain(log), log["last_pass_gain"])
    with np.load(archive, allow_pickle=False) as saved:
        packet = dict(saved)
    seed = 616181 + level
    lags = [1, 2, 3] if level == 0 else [1, 2, 4]
    count = 32768 if level == 0 else 8192
    w, k, B = weight(log)
    for key, expected in (
        ("level", level),
        ("seed", seed),
        ("lags", lags),
        ("opening", log["records_sha256"]),
    ):
        np.testing.assert_array_equal(packet[key], expected)
    np.testing.assert_allclose(packet["weights"], w, atol=1e-11)
    np.testing.assert_allclose(packet["k"], k, atol=1e-11)
    np.testing.assert_equal(packet["terminal"].shape, (len(lags), count, 3))
    np.testing.assert_equal(packet["forecast"].shape, (len(lags), count, 2))
    m = memory.settings(level)[1]
    np.testing.assert_equal(packet["preparation_sample"].shape, (len(lags), 256, 3 * m))
    clock = ticks.verify(packet, m, max(lags), len(log["faces"]))
    forecast = _regression(log, w, k)
    rng = np.random.default_rng(seed)
    terminal_error = sample_error = forecast_error = held_error = 0.0
    for start in range(0, count, 256):
        y, terminal = _batch(log, B, w, rng, 256, lags)
        fit = forecast(y)
        if start == 0:
            sample_error = _maximum(y - packet["preparation_sample"])
        ix = slice(start, start + 256)
        terminal_error = max(
            terminal_error, _maximum(terminal - packet["terminal"][:, ix])
        )
        error = _maximum(fit - packet["forecast"][:, ix])
        forecast_error = max(forecast_error, error)
        if start >= count // 2:
            held_error = max(held_error, error)
    if not max(sample_error, terminal_error, forecast_error) < 1e-10:
        raise ArithmeticError("seeded reports or independent forecast disagree")
    return {
        "level": level,
        "home_sha256": sha256(home.read_bytes()).hexdigest(),
        "archive_sha256": sha256(archive.read_bytes()).hexdigest(),
        "seed": seed,
        "clock_template": clock,
        "terminal_triples": count * len(lags),
        "held_per_lag": count // 2,
        "max_preparation_sample_replay_error": sample_error,
        "max_terminal_replay_error": terminal_error,
        "max_forecast_error": forecast_error,
        "max_held_forecast_error": held_error,
        "controls": _controls(packet, k, lags),
    }


def audit():
    return [check(level) for level in (0, 1)]


if __name__ == "__main__":
    print(json.dumps(audit(), allow_nan=False, indent=2))
