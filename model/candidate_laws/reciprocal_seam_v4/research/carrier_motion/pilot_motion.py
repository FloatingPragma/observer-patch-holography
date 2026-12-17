"""From one port's signed records to independent presence predictions.

The reader fits arbitrary coherent inputs. For the separate finite menu
it names one source and age and issues a forecast on unused copies.
"""

import json
from itertools import permutations
from math import exp, sqrt

import numpy as np

from . import pilot_reader as read
from . import pilot_space as space
from .registration import HERE, digest

NAMES = read.NAMES
START = 32
STOP = 45
GRID = 10**8
FORECAST = HERE / "pilot_forecast.json"
LATE = HERE / "pilot_followup.json"


def evolve(u, inputs, length):
    series = []
    for _ in range(length):
        series.append(inputs)
        inputs = u @ inputs
    return np.stack(series)


def solve(u, mark, i):
    """The rows for this observer alone fix all seven complex responses."""
    rows = read.rows(u, i, read.LIMIT)
    fitted = np.linalg.lstsq(rows, mark.T, rcond=None)[0]
    norm = np.linalg.norm(fitted, axis=0)
    assert np.all(abs(norm - 1) < 0.021)
    unrestricted = fitted / norm
    # No candidate labels, ages or pure-mark readings enter this inversion.
    inferred = abs(evolve(u, unrestricted, STOP)) ** 2
    # Additional inference in the class of a single launch and 0..7 repeats.
    bank = np.hstack(evolve(u, np.eye(7), 8))
    coherence = abs(bank.T.conj() @ bank - np.eye(56))
    assert coherence.max() < 0.88
    scores = abs(bank.conj().T @ unrestricted)
    labels = scores.argmax(axis=0)
    selected = bank[:, labels]
    sine = np.sqrt(np.maximum(0.0, 1 - scores.max(axis=0) ** 2))
    if sine.max() > 0.02:
        raise ValueError("No launch is compatible with the measurement")
    # Test the selected preparation against the actual four allowed phases.
    z = rows @ selected
    phase = np.round((z.conj() * mark.T).sum(axis=0) / (abs(z) ** 2).sum(axis=0))
    assert np.all(abs(phase) == 1) and read.worst(z * phase - mark.T) < read.EPS
    assert np.sqrt(1 - 0.88**2) > 2 * 0.02
    forecast = abs(evolve(u, selected, STOP)) ** 2
    return (
        {
            "inputs": [[NAMES[v % 7], int(v // 7)] for v in labels],
            "largest_sine": float(sine.max()),
            "max_overlap": float(coherence.max()),
        },
        inferred,
        forecast,
    )


def axes(p, i):
    # Pick a local orientation using three independent directions among
    # the shared end reports. No positions of the moving mark enter.
    choice = space.OUT[i % 4 :] + space.OUT[: i % 4]
    a = p[choice[1:]] - p[choice[0]]
    return np.linalg.qr(a.T, mode="reduced")[0]


def check_frames(points, weights):
    # Each receiver subtracts its own home. The orthogonal correspondence
    # and offset come only from four common pilot readings.
    charts = []
    for i, (p, prob) in enumerate(zip(points, weights, strict=True)):
        sites = (p - p[i]) @ axes(p, i)
        mean = prob.transpose(2, 0, 1) @ sites
        charts.append((sites, mean))
    largest = np.zeros(4)
    for i, j in permutations(range(7), 2):
        x, a = charts[i]
        y, b = charts[j]
        u, v = x[space.OUT], y[space.OUT]
        q = np.linalg.solve(u[1:] - u[0], v[1:] - v[0])
        t = v[0] - u[0] @ q
        dif = a @ q + t - b
        error = [
            np.max(abs(q.T @ q - np.eye(3))),
            np.max(abs(x @ q + t - y)),
            np.max(np.linalg.norm(dif, axis=2)),
            np.max(np.linalg.norm(np.diff(dif, axis=1) / 4, axis=2)),
        ]
        largest = np.maximum(largest, error)
    return dict(
        zip(
            ("orthogonal", "sites", "mean", "velocity_per_write"),
            largest.tolist(),
            strict=True,
        )
    )


def records():
    tape = read.read()
    obs = read.contrasts(tape["calibration"], tape["attempts"])
    trials = read.contrasts(tape["queries"], tape["attempts"])
    data = []
    coords = []
    fits = []
    for i in range(len(NAMES)):
        u, _, _ = read.recover(obs[:, i], i)
        r, inferred, forecast = solve(u, trials[:, :, i], i)
        data.append(r)
        coords.append(space.local(u)[0])
        fits.append(inferred)
        if i == 0:
            prediction = forecast
        assert np.allclose(prediction, forecast, atol=1e-13, rtol=0)
        assert r["inputs"] == data[0]["inputs"]
    return data, coords, fits, prediction


def freeze():
    data, _, _, pred = records()
    # Freeze only the launch and forecasts, with a portable decimal grid.
    return {
        "pilots_sha256": digest(read.FILE),
        "order": NAMES,
        "grid": GRID,
        "launch_age": data[0]["inputs"],
        "repeat_start": START,
        "repeat_stop_exclusive": STOP,
        "presence": np.rint(pred[START:].transpose(2, 0, 1) * GRID)
        .astype(int)
        .tolist(),
    }


def compare(fits, pred, coords, counts, n, interval):
    freq = np.array(counts) / n
    assert np.max(abs(freq.sum(axis=2) - 1)) < 1e-14
    y = freq @ coords[0]
    centered = y - y.mean(axis=1, keepdims=True)
    rank = np.linalg.svd(centered, compute_uv=False)[:, 2]
    exact = pred[interval].transpose(2, 0, 1)
    raw = abs(exact - freq).max()
    assert raw < 0.0006
    error = np.array([np.max(abs(f[interval].transpose(2, 0, 1) - freq)) for f in fits])
    uncertainty = sqrt(13 * 7) * 0.0006 * np.linalg.norm(coords[0], 2)
    assert rank.min() > uncertainty
    return {
        "presence_cells": int(freq.size),
        "max_frequency_error": float(raw),
        "max_unrestricted_error": float(error.max()),
        "least_third_singular_value": float(rank.min()),
        "centered_error_bound": float(uncertainty),
    }


def run():
    tape = read.read()
    data, coords, fits, prediction = records()
    frozen = json.loads(FORECAST.read_bytes())
    assert freeze() == frozen
    later = json.loads(LATE.read_bytes())
    assert later["forecast_sha256"] == digest(FORECAST)
    assert later["manifest_sha256"] == tape["manifest_sha256"]
    assert later["attempts"] == tape["attempts"]
    assert later["order"] == NAMES and later["repeats"] == list(range(START, STOP))
    assert later["launch_age"] == frozen["launch_age"]
    bound = (
        read.sampling(tape)["total_risk"]
        + 4e-20
        + 2
        * np.size(later["presence"])
        * exp(-2 * tape["attempts"] * (0.0006 - 1e-9) ** 2)
    )
    assert bound < 2e-17
    selected = [prediction] * 7
    p = coords[0]
    mean = prediction.transpose(2, 0, 1) @ p
    velocities = np.diff(mean, axis=1) / 4
    return {
        "manifest_sha256": tape["manifest_sha256"],
        "forecast_sha256": digest(FORECAST),
        "later_sha256": digest(LATE),
        "joint_risk_bound": bound,
        "reconstructions": dict(zip(NAMES, data, strict=True)),
        "unrestricted_frames": check_frames(coords, fits),
        "identified_frames": check_frames(coords, selected),
        "first_test": compare(
            fits, prediction, coords, tape["presence"], tape["attempts"], slice(13)
        ),
        "future_test": compare(
            fits,
            prediction,
            coords,
            later["presence"],
            tape["attempts"],
            slice(START, STOP),
        ),
        "first_example": {
            "points": mean[0, :5].tolist(),
            "velocities_per_write": velocities[0, :4].tolist(),
        },
    }


if __name__ == "__main__":
    import argparse

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--forecast", action="store_true")
    args = cli.parse_args()
    print(json.dumps(freeze() if args.forecast else run(), indent=1))
