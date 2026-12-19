"""Predict the recorded modal samples by a finite sum of analytic responses."""

import json

import numpy as np
from scipy.stats import chi2

from ...unison_loom import relativity as kg
from .. import field_transfer as transfer
from ..dipole_clock import bulk
from . import power


def fraction(x, length, other=False):
    """Analytic step, evaluated here only between writes."""
    a = (np.sinc(x[..., None] - np.arange(1, length + 1)) ** 2).sum(axis=-1)
    return (3 - 2 * a) * a**2 + int(other) * a**2 * (1 - a) ** 2


def coefficients(model, x0, j, m):
    phase = model["speed"] * np.repeat(model["roots"][:2], [3, 5])
    k = np.sqrt(2 - 2 * np.cos(phase)) / kg.H
    B = k * np.sqrt(phase / np.sin(phase))
    force = j - kg.H * k * m
    # In write time each impulse changes the cosine and sine coefficients.
    return (
        phase,
        k,
        B,
        force / B,
        (B * kg.H**2 / 2 / phase) * force,
        -kg.H * B * x0 / phase,
    )


def response(args, times, other=False):
    """Time derivatives zero to three. The step is flat to third order at each integer."""
    phase, k, B, a, b, initial = args
    x = np.asarray(times, dtype=float)
    lag = x[:, None] - np.arange(len(a))[None, :]
    grid = x == np.rint(x)
    if np.any(x < 0) or np.any(x > len(a)):
        raise ValueError("outside the calibration interval")
    if not grid.all() and len(x) > 16:
        raise ValueError("evaluate short off-grid batches")
    step = (lag > 0).astype(float)
    step[~grid] = fraction(lag[~grid], len(a), other)

    out = []
    for j in range(8):
        w = phase[j]
        C = step * np.cos(w * lag)
        S = step * np.sin(w * lag)
        q = C @ a[:, j] + S @ b[:, j] + initial[j] * np.sin(w * x)
        if grid.all():
            q1 = w * (-S @ a[:, j] + C @ b[:, j] + initial[j] * np.cos(w * x))
            out.append(np.stack([q, q1, -w * w * q, -w * w * q1]))
        else:
            out.append(q)
    return np.stack(out, axis=-1)


def test_history(info, tape, model):
    inst, source, error = transfer.prepare(info, tape["lo"][0] - tape["hi"][0])
    arg = {k: v[..., :8] for k, v in source.items()}
    ref, B = bulk.evolve(model, **arg)
    args = coefficients(model, **arg)
    phase, k = args[:2]
    t = info["passes"]
    q, q1, q2, q3 = response(args, np.arange(t + 1))
    P = B * q
    X = kg.H * P / 2 - q1 / (kg.H * B)
    estimates = np.stack([P[:-1], k * X[:-1] + arg["m"], P[1:]], axis=1)
    target = transfer.projected(tape, inst)[:, :8].reshape(-1, 3, 8)
    weight = kg.S * np.array([np.ones(8), 1 / inst["alpha"][:8], np.ones(8)])
    residual = estimates - target
    loss = np.sum(weight * residual**2)
    post = ref[2::3]
    expected_rate = (
        kg.H * B * (kg.H * post / 2 - arg["x0"] - kg.H * np.cumsum(post, axis=0))
    )
    errors = [
        abs(estimates.reshape(-1, 8) - ref).max(),
        abs(q1[1:] - expected_rate).max(),
        abs(q2[1:] + phase**2 * post / B).max(),
        abs(q3[1:] + phase**2 * expected_rate).max(),
    ]
    if max(errors) > 1.0e-6:
        raise ArithmeticError("mismatched predictions")
    f, g = [response(args, np.array([0.5]), flag)[0] for flag in (False, True)]
    # The total measured-mode power at t=0 vanishes in this calibration.
    if np.max(abs(P[0])) > 1.0e-12:
        raise ArithmeticError("nonzero beginning")
    return dict(
        n=target.size,
        loss=loss,
        upper=chi2.sf(loss, target.size),
        numerical=error,
        errors=errors,
        half_write=float(np.linalg.norm(f - g)),
    )


def run():
    model = json.loads((power.HERE / "power.json").read_bytes())["calibration"]["model"]
    result = dict(pins=power.PINS, panels={})
    for group in power.PINS:
        histories = {}
        for key, info, tape, *_ in power.receipts(group):
            row = histories[key] = test_history(info, tape, model)
            print(key, max(row["errors"]), flush=True)
        n = sum(r["n"] for r in histories.values())
        loss = sum(r["loss"] for r in histories.values())
        result["panels"][group] = dict(
            cases=histories, n=n, loss=loss, upper=chi2.sf(loss, n)
        )
    return result


if __name__ == "__main__":
    report = run()
    (power.HERE / "smooth.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
