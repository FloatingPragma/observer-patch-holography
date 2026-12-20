"""Tell the measured transfer events and the loop sampling events apart."""

from collections import Counter
from itertools import chain
import json
from pathlib import Path

import numpy as np

from ....unison_reply import packet
from ..refinement import chart, read
from . import acquire, matched, paths

OUT = Path(__file__).with_suffix(".json")
LIGHT, STEP, RHO, EPS = 6.0, 0.630, 0.995, 0.002


def shell(info):
    if info["level"] != 1:
        raise ValueError("only L1")
    edges, n = chart.bearings(info)
    angle = np.arccos(np.clip(n @ n.T, -1, 1))
    np.fill_diagonal(angle, 0.0)
    d = 2 * np.arcsin(RHO * np.sin(angle[edges].min(axis=1) / 2))
    bins = np.ceil(d / STEP).astype(int)
    for scale in (1 - EPS, 1 + EPS):
        np.testing.assert_array_equal(bins, np.ceil(scale * d / STEP))
    return d, bins


def predict(bins, w, e, changed, only_first=False):
    """First allowed response. Sources after the target cannot enter the minimum."""
    time, edge = np.where(changed)
    if w:
        if not changed[w - 1, e] or np.any(changed[: w - 1]):
            raise ValueError("wrong intervention time")
    first = w + bins[e]
    if only_first or not len(time):
        return first
    return np.minimum(first, (time[:, None] + 1 + bins[edge]).min(axis=0))


def counts(expected, actual, n):
    return dict(
        Counter(
            np.where(
                expected >= n,
                np.where(actual < 0, "short", "early"),
                np.where(
                    actual < 0,
                    "missing",
                    np.where(
                        actual < expected,
                        "early",
                        np.where(actual > expected, "late", "right"),
                    ),
                ),
            ).tolist()
        )
    )


def report():
    refs = paths.controls()
    _, bins = shell(next(iter(refs.values()))[0])
    results = []
    total = {
        k: [Counter() for _ in read.LEVELS] for k in ("single", "multiple", "at12")
    }
    for (seed, w, e, sign), trial in chain(matched.load(), paths.load()):
        if e < 0:
            continue
        base = refs[seed]
        loop, _, diff, _ = read.match(base, trial, e, sign, w)
        if 12 not in trial[0]["faces"][8]:
            raise ValueError("wrong receiver")
        single = predict(bins, w, e, diff, True)
        multiple = predict(bins, w, e, diff)
        levels = []
        for idx, tol in enumerate(read.LEVELS):
            obs = read.hits(loop, tol) - 1
            for k, p, v in [
                ("single", single, obs),
                ("multiple", multiple, obs),
                ("at12", multiple[[12]], obs[[12]]),
            ]:
                total[k][idx].update(counts(p, v, len(loop)))
            levels.append(obs.tolist())
        results.append(
            dict(
                key=[seed, w, e, sign],
                length=len(loop),
                first=single.tolist(),
                multiple=multiple.tolist(),
                observations=levels,
            )
        )
    return dict(
        receipts=[
            packet.digest(acquire.paths(k)[0])
            for k in ("opening", "addressed", "paths")
        ],
        levels=list(read.LEVELS),
        total=total,
        rows=results,
    )


if __name__ == "__main__":
    data = report()
    print(data["total"])
    OUT.write_text(
        json.dumps(data, allow_nan=False, separators=(",", ":")).replace(
            '},{"key":', '},\n{"key":'
        )
        + "\n"
    )
