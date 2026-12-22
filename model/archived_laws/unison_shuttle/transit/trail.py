"""Test eight transported signs against the next opening readings along each path."""

from hashlib import sha256
import json
from pathlib import Path
from statistics import NormalDist
import sys

import numpy as np

from . import carriers, surveys
from .ranges import HERE

Z = NormalDist().inv_cdf(1 - 0.01 / 32)


def weights(q, times, homes, sign):
    quiet = np.zeros(q.shape, dtype=float)
    reverse = np.zeros_like(quiet)
    for h in np.unique(homes):
        present = times[homes == h]
        baseline = np.flatnonzero(q[:, h] == 0)
        if len(baseline):
            quiet[present, h] = sign
            quiet[baseline, h] = -sign * len(present) / len(baseline)
    reverse[times, homes] += sign
    reverse[times, homes[::-1]] -= sign
    return quiet, reverse


def score(q, w, pair, y):
    assert np.allclose(w.sum(axis=0), 0, atol=1e-10, rtol=0)
    b = w[:, pair[:, 0]] - w[:, pair[:, 1]]
    pred = float(np.sum(q * w))
    c = float(np.sum(b * y))
    squares = float(np.sum(b**2))
    se = float(np.sqrt(3 * squares))
    return dict(
        prediction=pred,
        contrast=c,
        weight=squares,
        se=se,
        gain=c / pred if pred else None,
        conditional_focus=(
            2 * max(0, abs(c) - Z * se) ** 2 / (3 * squares) if squares else 0.0
        ),
    )


def read(passage, tags, q, pair, y):
    start, n, stop, m, sign = passage[:5]
    if m >= len(q):
        raise ValueError("missing follow-up within window")
    key = tags[n - 1, start]
    times = np.arange(n - 1, m)
    matches = tags[times] == key
    if key < 0 or not np.all(matches.sum(axis=1) == 1):
        raise ValueError("discontinuous carrier")
    homes = np.argmax(matches, axis=1).astype("<i2")
    if homes[-1] != stop or not np.all(q[times, homes] == sign):
        raise ValueError("wrong arrival")
    quiet, reverse = weights(q[:-1], times, homes, sign)
    return dict(
        homes=homes.tolist(),
        digest=sha256(homes.tobytes()).hexdigest(),
        quiet=score(q[:-1], quiet, pair, y),
        reverse=score(q[:-1], reverse, pair, y),
    )


def run(*roots):
    path = (HERE / "carriers.json").read_bytes()
    data = json.loads(path)
    out = dict(
        plan=sha256((HERE / "TRAIL_PLAN.md").read_bytes()).hexdigest(),
        carriers=sha256(path).hexdigest(),
        z=Z,
        histories={},
    )
    for root, (k, row) in zip(roots, data["histories"].items(), strict=True):
        info, tape, digest = surveys.open_survey(root, 0)
        assert digest == row["manifest"]
        end = row["end"]
        tags, q, pair = carriers.complete_tracks(info, tape, end)
        y = (tape["lo"][1:end] + tape["hi"][1:end]) / 2
        out["histories"][k] = [read(p, tags, q, pair, y) for p in row["passages"]]
        del info, tape, tags, q
    if sum(map(len, out["histories"].values())) != 8:
        raise ValueError("expected eight passages")
    return out


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
