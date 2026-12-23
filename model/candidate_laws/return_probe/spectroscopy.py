"""Forecast a spectral answer from the first two directions in each local journal."""

from argparse import ArgumentParser
import gzip
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from ..return_vote import run
from . import hardware, publication, read, sharp


def trial(ordinary, observed, plans, code):
    original = read.recover(ordinary, plans, code)
    branch = read.recover(observed, plans, code)
    other = publication.local(observed, code, home=0)
    result = []
    for corner, (first, second, answer) in branch.items():
        if original[corner][:2] != (first, second):
            raise ValueError("preparation changed")
        target = plans[corner][2]
        for k, w in (first | second | {target: answer}).items():
            if other[k] != w:
                raise ValueError("observer 0 disagrees")
        i, j = map(read.direction, first.values())
        if j == read.opposite[i]:
            raise ValueError("impossible pair")
        group = 0 if i == j else 1 if j in read.R[i] else 2
        result.append((group, {(0, 1): 0, (1, 1): 1, (0, -1): 2}[answer]))
    return result


def forecast(group):
    t = (1.0, 1 / sqrt(5), -1 / sqrt(5))[group]
    c = (1 + t) / 2
    s = sqrt(36 * c + (1 - c) ** 2)
    weights = np.array([9 + c + s, 8.0, 9 + c - s])
    return weights / weights.sum()


def grade(counts):
    counts = np.asarray(counts)
    if (
        counts.shape != (3, 3)
        or counts.min() < 0
        or not np.issubdtype(counts.dtype, np.integer)
    ):
        raise ValueError("invalid counts")
    out = []
    for group, row in enumerate(counts):
        n = int(row.sum())
        if not n:
            raise ValueError("missing orbit")
        probabilities = forecast(group)
        tails = [
            float(binomtest(int(k), n, p).pvalue)
            for k, p in zip(row, probabilities, strict=True)
        ]
        # Matching the mean index gives the optimum on z in [0,1].
        mean = float(row @ [0, 1, 2]) / n
        z = (
            1.0
            if mean >= 1
            else 2 * mean / (sqrt((1 - mean) ** 2 + 4 * mean * (2 - mean)) + 1 - mean)
        )
        best = np.array([1.0, z, z * z]) / (1 + z + z * z)
        mask = row > 0
        gain = float(row[mask] @ np.log(probabilities[mask] / best[mask]))
        out.append(
            dict(
                n=n,
                counts=row.tolist(),
                expected=probabilities.tolist(),
                tails=tails,
                rejected=[i for i, t in enumerate(tails) if t < 0.01 / 9],
                z=z,
                log_ratio=gain,
                threshold_met=gain > log(1000),
            )
        )
    return out


def measure(root):
    raw = (root / "manifest.json").read_bytes()
    reports = json.loads(raw)
    if set(reports) != {str(i) for i in sharp.SEEDS}:
        raise ValueError("incomplete panel")
    plans = hardware.layout(sharp.setup()[1])
    if len(plans) != 12 or plans[6][0] != 3:
        raise ValueError("unexpected screen")
    code = run.calibration()
    counts = np.zeros((3, 3), dtype=int)
    for seed, expected in reports.items():
        payload = gzip.decompress((root / f"{seed}.json.gz").read_bytes())
        if sha256(payload).hexdigest() != expected:
            raise ValueError("book mismatch")
        ordinary, observed = json.loads(payload)
        for group, k in trial(ordinary, observed, plans, code):
            counts[group, k] += 1
    return dict(
        manifest=sha256(raw).hexdigest(), seeds=len(reports), orbits=grade(counts)
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    opt = cli.parse_args()
    print(json.dumps(measure(opt.root), indent=2, allow_nan=False))
