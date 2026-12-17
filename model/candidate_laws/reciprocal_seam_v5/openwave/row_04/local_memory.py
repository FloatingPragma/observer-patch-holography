"""One local record predicts all later charge profiles on the resolved World paths."""

import json
from hashlib import sha256
from itertools import permutations
from math import log, sqrt
from pathlib import Path

import numpy as np

from . import field_forecast, field_release, field_sites

OUT = Path(__file__).with_suffix(".json")
SEED, N, HELD = 202612171551, 2**24, 8
# Two records per detector (free and copied), 2*(d-1) scalar coordinates,
# plus d*8 independent terminal rates in the free arm.
COMPARISONS = 11 * 3 * (4 * 2 + 3 * HELD) + 5 * (4 * 4 + 5 * HELD)
EPS = sqrt(log(2 * COMPARISONS / 1e-6) / (2 * N))


def calibration(case, receiver):
    """One row of the coherence matrix. No age or trial results enter the design."""
    (_, _, _), _, u = next(field_forecast.panel(case))
    d = len(u)
    length, b = (8, 0) if d == 3 else (25, 2)
    h = case["keys"].index(case["tag"])
    z, basis = np.linalg.eig(u)
    order = np.argsort(-abs(basis[h]))
    z, basis = z[order], basis[:, order]
    # Choose the unobservable phase of each basis vector positive at this detector.
    basis *= np.exp(-1j * np.angle(basis[receiver]))
    pairs = list(permutations(range(d), 2))
    modes = np.r_[1, [z[i] * z[j].conjugate() for i, j in pairs]]
    design = modes[None, :] ** np.arange(length)[:, None]
    rows = np.linalg.pinv(design)
    other = [i for i in range(d) if i != b]
    signal = rows[[1 + pairs.index((i, b)) for i in other]]
    gains = abs(basis[receiver, other]) * abs(basis[receiver, b])
    weights = signal / gains[:, None]
    return {
        "length": length,
        "b": b,
        "other": other,
        "weights": weights,
        "strength": float(abs(basis[h, b])),
        "destination": basis[None, :, :]
        * z[None, None, :] ** np.arange(length, length + HELD)[:, None, None],
    }


def decode(cal, counts):
    """Score any matched bank. Only interpret the forecast under the sharp free launch."""
    a = cal["weights"]
    answers = np.asarray(counts)
    if answers.shape != (cal["length"],) or np.any((answers < 0) | (answers > N)):
        raise ValueError("One local bank for every specified stop is required.")
    column = a @ (answers / N)
    error = float(np.linalg.norm(a)) * EPS + 1e-8
    w = cal["strength"]
    recovered = np.zeros(len(column) + 1, complex)
    recovered[cal["b"]] = w
    recovered[cal["other"]] = column / w
    recovered /= np.linalg.norm(recovered)
    future = abs(cal["destination"] @ recovered) ** 2
    return {
        "memory": float(2 * np.linalg.norm(column)),
        "memory_error": 2 * error,
        "forecast_error": error / w + 1e-8,
        "prediction": future,
    }


def histories(case, start, stops):
    """Independent simulation. The intervention copies the charged position only once."""
    h, _, layers = field_release.layout(case)
    gates = field_release.gates(case)
    which = next(
        i for i, layer in enumerate(layers) if any(h in pair for pair in layer)
    )
    initial = field_release.launch(case)
    for i, u in enumerate(gates):
        initial = u @ initial
        if i == which:
            alternative = np.diag(initial)
        elif i > which:
            alternative = u @ alternative
    step = np.linalg.multi_dot(list(reversed(gates)))
    late = np.linalg.matrix_power(step, start - 1)
    waves = late @ np.column_stack((initial, alternative))
    free, copied = [], []
    for _ in range(stops):
        probs = abs(waves) ** 2
        free.append(probs[:, 0])
        copied.append(probs[:, 1:].sum(axis=1))
        waves = step @ waves
    return np.array(free), np.array(copied)


def report():
    starts, training, control, validation = [
        np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(4)
    ]
    data = json.loads(field_sites.FILE.read_bytes())
    field_sites.verify(data)
    paths = []
    for case in data["cases"]:
        banks = []
        for x, name in enumerate(case["keys"]):
            cal = calibration(case, x)
            length = cal["length"]
            start = int(starts.integers(1, 4097))
            live, copied = histories(case, start, length + HELD)
            early = training.binomial(N, live[:length, x])
            late_copy = control.binomial(N, copied[:length, x])
            forecast = decode(cal, early)
            other = decode(cal, late_copy)
            held = validation.binomial(N, live[length:])
            predicted = forecast["prediction"]
            assert forecast["memory"] - forecast["memory_error"] > 0.501
            assert other["memory"] - other["memory_error"] <= 0.501
            assert np.max(abs(held / N - predicted)) <= forecast["forecast_error"] + EPS
            banks.append(
                {
                    "reader": name,
                    "unmasked_start": start,
                    "early": early.tolist(),
                    "copied": late_copy.tolist(),
                    "free_score": forecast["memory"],
                    "copy_score": other["memory"],
                    "score_error": forecast["memory_error"],
                    "held_error": forecast["forecast_error"] + EPS,
                    "predicted_billionths": np.rint(predicted * 1e9)
                    .astype(int)
                    .tolist(),
                    "held": held.tolist(),
                }
            )
        paths.append({"tag": case["tag"], "keys": case["keys"], "banks": banks})
    return {
        "manifest": data["manifest"],
        "registration": sha256(field_sites.FILE.read_bytes()).hexdigest(),
        "seed": SEED,
        "copies_per_setting": N,
        "comparisons": COMPARISONS,
        "paths": paths,
    }


def summary(data):
    scores = []
    for path in data["paths"]:
        for bank in path["banks"]:
            x = path["keys"].index(bank["reader"])
            p = np.array(bank["predicted_billionths"]) / 1e9
            actual = np.array(bank["held"]) / N
            e = bank["held_error"] + 1e-9
            delta = abs(p - actual)
            gap = np.diff(np.sort(p, axis=1)[:, -2:], axis=1).ravel()
            calls = gap > 2 * e
            assert np.all((p.argmax(1) == actual.argmax(1))[calls])
            scores.append(
                [
                    bank["free_score"] - bank["score_error"],
                    bank["copy_score"] + bank["score_error"],
                    bank["score_error"],
                    e,
                    np.delete(delta, x, axis=1).max(),
                    np.sum(calls),
                    np.sum(calls & (p.argmax(1) != x)),
                    np.max(p.max(axis=0) - p.min(axis=0)) - 2 * e,
                ]
            )
    return np.asarray(scores)


if __name__ == "__main__":
    report_data = report()
    OUT.write_text(json.dumps(report_data, indent=2, allow_nan=False) + "\n")
    table = summary(report_data)
    print(table.min(axis=0), table.max(axis=0), table[:, 5:7].sum(axis=0))
