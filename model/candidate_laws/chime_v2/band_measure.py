"""Fresh projected public reports for the band test. No channel target in this sampler."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..chime import conditioning, memory, sphere, ticks
from . import meters

ROOT = Path(__file__).parent
INPUT = ROOT / "records" / "3"
DATA = ROOT / "band_data"
SEED = 180598
N = 384


def _forecast(k, initial, s, edge, rate):
    """Condition on observed preparation columns only. One projected record per mode."""
    x = np.zeros_like(rate[0])
    p = x + initial
    a, b, c = np.full_like(k, 1.5), np.full_like(k, 1.5), np.zeros_like(k)
    h = memory.H
    for i in range(len(rate)):
        for half in range(2):
            innovation = edge[i, half] - np.sqrt(k) * x
            d = k * a + 1 / s
            x += a * np.sqrt(k) / d * innovation
            p += c * np.sqrt(k) / d * innovation
            a, b, c = a - k * a**2 / d, b - k * c**2 / d + k * s / 4, c / (s * d)
            f = h * k / 2
            p -= f * x
            b, c = b - 2 * f * c + f**2 * a, c - f * a
            if half == 0:
                innovation = rate[i] - p
                d = b + 0.5 / s
                x += c / d * innovation
                p += b / d * innovation
                a, b, c = a - c**2 / d + s / 2, b - b**2 / d, c * 0.5 / (s * d)
                x += h * p
                a, c = a + 2 * h * c + h**2 * b, c + h * b
    return x, p


def _shot(log, k, V, rng, lag, n):
    # Orthogonal projection on the right modes and B V / sqrt(k) on the left.
    # The discarded independent modes never feed the selected outputs.
    s, m = memory.settings(log["level"])
    h = memory.H
    initial = memory.impulse(log) @ V

    def noise():
        return rng.standard_normal((n, len(k)))

    x, p = np.sqrt(1.5) * noise(), np.sqrt(1.5) * noise() + initial
    edge = np.empty((m, 2, n, len(k)))
    rate = np.empty((m, n, len(k)))
    for i in range(m):
        for half in range(2):
            edge[i, half] = np.sqrt(k) * x + noise() / np.sqrt(s)
            p += -h * k * x / 2 + np.sqrt(k * s / 4) * noise()
            if half == 0:
                rate[i] = p + noise() / np.sqrt(2 * s)
                x += h * p + np.sqrt(s / 2) * noise()
    early = x + noise() / np.sqrt(2)
    kick = rng.choice([-1.0, 1.0], (n, len(V))) @ V
    p += kick + noise() / np.sqrt(2)
    for _ in range(lag):
        p -= h * k * x / 2
        x += h * p
        p -= h * k * x / 2
    expected = _forecast(k, initial, s, edge, rate)
    return np.stack([early, kick, x, *expected], axis=-1)


def acquire():
    log = json.loads((INPUT / "home.json").read_text())
    sphere.verify(log)
    np.testing.assert_array_equal(sphere.last_pass_gain(log), log["last_pass_gain"])
    k, V, B = basis = conditioning.modes(log)
    s, m = memory.settings(log["level"])
    # Compare the compressed forecast against the full, locally stored receipt.
    with np.load(INPUT / "meter.npz") as f:
        tape = dict(f)
    fit = meters.read(log, tape, basis)
    check = _forecast(
        k,
        memory.impulse(log) @ V,
        s,
        (tape["edge"] @ (B @ V / np.sqrt(k)))[:, :, None],
        (tape["rate"] @ V)[:, None],
    )
    err = np.max(np.abs(np.stack(check, axis=-1)[0] - fit["means"][1:]))
    if err > 1e-10:
        raise ArithmeticError("the marginal filter disagrees with the local meter")
    packet = dict(
        seed=SEED,
        home_sha=log["records_sha256"],
        meter_sha=sha256((INPUT / "meter.npz").read_bytes()).hexdigest(),
        meter_forecast_error=err,
        k=k,
        h=memory.H,
        lag=np.where(2 * np.arcsin(memory.H * np.sqrt(k) / 2) < np.pi / 16, 8, 2),
    )
    rng = np.random.default_rng(SEED)
    values = np.empty((N, len(k), 5), dtype=np.float32)
    for lag in (2, 8):
        take = packet["lag"] == lag
        stamps = ticks.Receipts(log)
        for i in range(m):
            stamps.close()
        stamps.first()
        for i in range(lag):
            stamps.close()
        packet.update(
            {f"t{lag}_{key}": value for key, value in stamps.packet().items()}
        )
        for offset in range(0, N, 24):
            values[offset : offset + 24, take] = _shot(
                log, k[take], V[:, take], rng, lag, 24
            )
    if not np.isfinite(values).all():
        raise ArithmeticError("invalid reports")
    packet["observed"] = values
    return packet


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    reports = acquire()
    path = DATA / "probes.npz"
    if args.write:
        DATA.mkdir(exist_ok=True)
        np.savez_compressed(path, **reports)
    else:
        with np.load(path, allow_pickle=False) as saved:
            for key in reports:
                np.testing.assert_array_equal(saved[key], reports[key])
    print(reports["observed"].shape, reports["meter_forecast_error"])
