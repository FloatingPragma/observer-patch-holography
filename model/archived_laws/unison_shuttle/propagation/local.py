"""Read the next magnetic kick from prior phase measurements, then check on electric openings."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import norm

from . import read
from .. import records
from ..circulation import neighbor, replicate

ALPHA = 0.01 / 60
START = 128
TRAIN = 32
PAIRS = [("full", r) for r in ("memory", "zero", "omit", "reverse")] + [
    ("memory", "zero")
]


def lag(x, j):
    if not j:
        return x
    result = np.zeros_like(x)
    result[j:] = x[:-j]
    return result


def memories(rate):
    return np.stack([lag(rate[:, :, i], d) for d in range(8) for i in (1, 3)], axis=-1)


def advance(c, f):
    # Advect each earlier circulation to the current closing label.
    estimate = c.copy()
    shift = np.zeros_like(f)
    for i in range(1, 4):
        shift = shift + lag(f, i - 1)
        estimate += lag(c, i) + shift
    return estimate / 4


def features(rate, angle, transfer, variant):
    if variant == "memory":
        return memories(rate)
    if variant == "omit":
        angle = angle - transfer
    if variant == "reverse":
        angle = -angle
    base = memories(rate)
    out = np.empty((*angle.shape, 29))
    out[:, :, :16] = base
    j = 16
    turn = angle.copy()
    for length in (1, 2, 3, 4):
        if length > 1:
            turn += lag(angle, length - 1)
        if length == 3:
            continue
        for i, m in ((0, 9), (2, -6)):
            phase = turn / m
            sine = np.sin(phase)
            out[:, :, j] = sine
            out[:, :, j + 1] = sine * lag(rate[:, :, i], length - 1) + np.cos(
                phase
            ) * lag(rate[:, :, i + 1], length - 1)
            j += 2
    out[:, :, -1] = 0 if variant == "omit" else transfer
    return out


def online(x, targets):
    # x[i] predicts z[i+1]. Score labels 129 through T-1.
    # Slice the sufficient statistics before fitting, even on replay.
    if len(x) != len(targets) - 2:
        raise ValueError("window alignment")
    gram = x.transpose(0, 2, 1) @ x
    rhs = read.apply(x[:-1].transpose(0, 2, 1), targets[1:-2])

    def windows(v):
        summed = np.concatenate((np.zeros_like(v[:1]), np.cumsum(v, axis=0)))
        return summed[START - 1 : len(x)] - summed[START - 1 - TRAIN : len(x) - TRAIN]

    cov = windows(gram) + 0.01 * TRAIN * x.shape[1] * np.eye(x.shape[2])
    beta = np.linalg.solve(cov, windows(rhs)[..., None])
    return (x[START - 1 :] @ beta)[..., 0]


def predict(rate, c, f):
    angle = advance(c, f)
    z = rate[:, :, 1] * 0.4 - rate[:, :, 3] * 0.6
    out = {}
    for key in ("memory", "full", "omit", "reverse"):
        x = features(rate[:-2], angle[:-2], f[:-2], key)
        out[key] = online(x, z)
        del x
    out["zero"] = np.zeros_like(out["memory"])
    return out


def contrast(p, q, x, y, kick, alpha):
    delta = p - q
    rates = 2.0 ** (-np.arange(21))
    var = 4 * (39 / 25) * np.sum((kick.T @ delta.T) ** 2)
    width = np.min(np.log(42 / alpha) / rates + rates * var / 2)
    dv = np.diff(
        delta, axis=0, prepend=np.zeros_like(delta[:1]), append=np.zeros_like(delta[:1])
    )
    electric = norm.isf(alpha / 2) * np.sqrt(12 * np.sum(dv**2))

    def gain(z, w):
        value = np.sum(delta * (2 * z - p - q))
        return dict(gain=value, width=w)

    return dict(magnetic=gain(x, width), electric=gain(y, electric))


def summary(rate, c, f, opening, kick, P, alpha):
    out = dict(first=START + 1, last=len(rate) - 1, panels=[])
    # The forecaster can see only past traces, close and transfers.
    circulation = kick.multiply(np.bincount(kick.indices) / 2).tocsr()
    forecast = predict(rate, (circulation.T @ c.T).T, (circulation.T @ f.T).T)
    z = rate[START:-1] @ [0, 0.4, 0, -0.6]
    magnetic = -(kick @ z.T).T
    electric = np.diff(opening[START:], axis=0) - f[START:-1]
    for rank in (0, 15, 3):
        if rank:
            U = P[:, :rank]
            B = U.T @ kick
            x, y = magnetic @ U, electric @ U
        else:
            B = kick
            x, y = magnetic, electric
        models = {name: -(B @ pred.T).T for name, pred in forecast.items()}
        row = dict(rank=rank or "all", comparisons=[])
        for a, b in PAIRS:
            row["comparisons"].append(
                dict(
                    first=a, second=b, **contrast(models[a], models[b], x, y, B, alpha)
                )
            )
        out["panels"].append(row)
        del models
    return out


def score(info, tape, alpha=ALPHA):
    B, P, f, *_ = read.geometry(info, tape)
    return summary(
        tape["rate"], tape["close"], f, (tape["lo"] + tape["hi"]) / 2, B, P, alpha
    )


def run(long_root, short_root):
    info, tape, digest = neighbor.delivered(long_root)
    first = score(info, tape)
    del tape
    info, tape, _ = replicate.open_inbox(short_root, 0)
    return dict(
        plan=records.booking.digest(read.HERE / "LOCAL_PLAN.md"),
        alpha=ALPHA,
        long_digest=digest,
        short_digest=records.booking.digest(short_root / "manifest.json"),
        long=first,
        short=score(info, tape),
    )


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
