"""Frozen angular predictions and checks on independent releases."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from math import hypot, log, sqrt
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

from . import candidate, flight, rim_field as field, rim_trial

ALPHA = 0.05 / 21


def samples(panels):
    data = defaultdict(list)
    for name, p in panels.items():
        for law, pair, target, _ in p["records"]:
            assert law in flight.LAWS and 0 <= target < 20
            s = int(field.distances()[tuple(pair)])
            assert s in ((2, 3) if name == "deeper" else (1,))
            data[law, s].append(field.signal(pair, target))
    return {k: np.array(v) for k, v in data.items()}


def ball_test(t):
    """Retrospective test. Lower envelope of the product over all null means."""
    x, y = t.T
    a = sqrt(3)
    # Within one bin the minimum for a single factor occurs at
    # m=clamp(x), since the derivative has the sign of m-x.
    best = float("inf")
    for start in range(0, 1000, 25):
        lo = (start + np.arange(25)[:, None]) / 1000
        m = np.clip(x, lo, lo + 0.001)
        w = y - a * m ** (a - 1) * x + (a - 1) * m**a
        best = min(best, float(np.log1p(0.08 * w).sum(axis=1).min()))
    return best


def contrast(outer, deep, s):
    t = float(field.round_field(s, 1)[0] / field.round_field(1, 1)[0])
    diff = deep.mean() - t * outer.mean()
    scale = 1 / len(deep) + t * t / len(outer)
    error = hypot(
        deep.std(ddof=1) / sqrt(len(deep)), t * outer.std(ddof=1) / sqrt(len(outer))
    )
    assert len(outer) in (len(deep), 2 * len(deep))
    w = t * outer.reshape(len(deep), -1).mean(axis=1) - deep
    bets = np.log1p(np.arange(1, 6)[:, None] * w / 20).sum(axis=1)
    return dict(
        ratio=t,
        diff=float(diff),
        se=error,
        radius=sqrt(2 * scale * log(1 / ALPHA)),
        log_e=float(logsumexp(bets) - log(len(bets))),
    )


def score(data):
    result = {}
    for (name, s), t in sorted(data.items()):
        n = len(t)
        x = t.mean(axis=0)
        c = t[:, 0]
        fourth = (35 * c**4 - 30 * c**2 + 3) / 8
        expected = field.profile(name == candidate.NAME)[s]
        row = dict(
            n=n,
            mean=x.tolist(),
            se=(t.std(axis=0, ddof=1) / sqrt(n)).tolist(),
            graph=expected.tolist(),
            raw=field.round_field(s, field.RAW).tolist(),
            centred=field.round_field(s, 1).tolist(),
            ball=ball_test(t),
            fourth=[float(fourth.mean()), float(fourth.std(ddof=1) / sqrt(n))],
            log_four=(
                float(np.log1p((0.15 if s == 1 else -0.15) * fourth).sum())
                if s < 3
                else None
            ),
        )
        if s != 1:
            row["radius"] = (
                np.array([2, 1.5]) * sqrt(log(2 / ALPHA) / (2 * n))
            ).tolist()
            row["contrast"] = contrast(data[name, 1][:, 0], t[:, 0], s)
        result[f"{name}/{s}"] = row
    return result


def records(base, adjacent_only):
    paths = ["outer"] if adjacent_only else ["outer", "deeper"]
    panels = {}
    for path in paths:
        panels.update(json.loads((base / (path + ".json")).read_bytes()))
    assert list(panels) == (
        ["face", "ring"] if adjacent_only else ["face", "ring", "deeper"]
    )
    # The encoder sorts keys. Restore the frozen order before pairing.
    panels = {"ring": panels.pop("ring"), **panels}
    data = samples(panels)
    counts = {(name, 1): 3072 for name in flight.LAWS}
    if not adjacent_only:
        for name, _, s, _ in rim_trial.designs():
            counts[name, s] = counts.get((name, s), 0) + 1
        assert (
            panels["deeper"]["manifest"]
            == sha256((base / "deeper" / "manifest.json").read_bytes()).hexdigest()
        )
    assert {k: len(v) for k, v in data.items()} == counts
    return panels


def compare(base, adjacent_only):
    return score(samples(records(base, adjacent_only)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("--adjacent-only", action="store_true")
    args = p.parse_args()
    print(json.dumps(compare(args.base, args.adjacent_only), indent=2, allow_nan=False))
