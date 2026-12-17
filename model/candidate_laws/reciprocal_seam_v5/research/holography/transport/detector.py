"""One question per run, chosen randomly before release. Fit only to terminal counts."""

import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from . import replay

COPIES = 2**42
RADIUS = 0.003
BUDGET = 1600
ERROR = sqrt(log(2 * BUDGET / 0.001) / (2 * COPIES)) + 5e-10
COUNTS = Path(__file__).with_name("counts.json")


def matrix(panels):
    """The first setting does nothing. Drop one redundant final rate per preparation."""
    rows = np.vstack([np.asarray(p).T[:-1] for p in panels])
    return rows[:, 1:] - rows[:, :1]


def fit(panels):
    """Give each five-site distribution the same change, leaving the outlet rate fixed."""
    p = np.eye(5) - 0.2
    goal = np.vstack([p[:len(row[0]) - 1] for row in panels])
    weights = np.linalg.solve(matrix(panels), goal)
    weights = np.vstack([-weights.sum(axis=0), weights])
    floor = RADIUS * np.linalg.norm(weights, axis=1)
    if floor.sum() >= 1:
        raise ValueError("Insufficient room for the declared commands")
    return floor + (1 - floor.sum()) / len(floor), RADIUS * weights


def profiles(frame, directions):
    """One unit contrast per gradient. Translation of a receiver drops out."""
    points = np.asarray(frame[:5])
    x = (points - points.mean(axis=0)) @ np.asarray(directions).T
    return x / np.linalg.norm(x, axis=0)


def policies(fit_result, target):
    base, weights = fit_result
    return np.stack([base + sign * (weights @ target).T for sign in (-1, 1)], axis=1)


def sample(receipt):
    """Multinomial aggregation from the Collider probabilities, fresh draws for each test."""
    train, test = [np.random.default_rng(s) for s in np.random.SeedSequence(2026121701).spawn(2)]
    raw = [np.asarray(row["readings"]) for row in receipt["output"]]
    rates = [x / x.sum(axis=1, keepdims=True) for x in raw]
    training = [train.multinomial(COPIES, x) for x in rates]
    controller = fit([p / COPIES for p in training])
    trials = []
    for frame in (receipt["views"][0], receipt["views"][7]):
        policy = policies(controller, profiles(frame, receipt["probes"]))
        trials.append([test.multinomial(COPIES, policy @ x).tolist() for x in rates])
    return {"copies": COPIES, "training": [p.tolist() for p in training], "trials": trials}


def score(receipt, counts):
    """Score the held pairs, with the errors on calibration and test counts both included."""
    panels = [np.asarray(p) / COPIES for p in counts["training"]]
    result = fit(panels)
    largest, smallest, questions = 0.0, float("inf"), sum(x.size for x in panels)
    if counts["copies"] != COPIES:
        raise ValueError("Wrong block size")
    for j, block in zip((0, 7), counts["trials"], strict=True):
        frame = np.array(receipt["views"][j])
        target = profiles(frame, receipt["probes"])
        prediction = RADIUS * target
        for p, pair in zip(panels, block, strict=True):
            readings = np.array(pair) / COPIES
            questions += readings.size
            odd = (readings[:, 1] - readings[:, 0]).T / 2
            n = len(odd)
            expected = np.pad(prediction, ((0, n - 5), (0, 0)))
            if p.shape != (30, n) or readings.shape != (3, 2, n):
                raise ValueError("Incomplete panel")
            for x in (p, readings):
                if x.min() < 0 or not (x.sum(axis=-1) == 1).all():
                    raise ValueError("Lost a terminal answer")
            largest = max(largest, abs(odd - expected).max())
            x = frame[:n] - frame[:n].mean(axis=0)
            lower = (np.linalg.svd(x.T @ odd, compute_uv=False)[-1]
                     - np.linalg.norm(x, 2) * sqrt(3 * n) * ERROR)
            smallest = min(smallest, lower)
    if questions > BUDGET or largest > 2 * ERROR or smallest <= 0:
        raise ValueError("Prediction or spatial rank unresolved")
    return dict(questions=questions, largest_error=float(largest), smallest_bound=float(smallest),
                inverse_norm=float(np.linalg.norm(np.linalg.inv(matrix(panels)), np.inf)))


if __name__ == "__main__":
    world = json.loads(replay.RECEIPT.read_bytes())
    counts = sample(world)
    print(score(world, counts))
    COUNTS.write_text(replay.render(counts), encoding="utf-8", newline="\n")
