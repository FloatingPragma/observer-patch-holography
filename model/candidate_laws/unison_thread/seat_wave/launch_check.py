"""Portable inputs, absolute calibration and independent checks of first motion."""

import json
import sys
from itertools import chain
from pathlib import Path

import numpy as np
from scipy.special import ndtr, roots_hermitenorm
from scipy.stats import chi2

from ...chime import sphere
from .. import window
from . import launch as l
from . import settle as s

PACKET = s.HERE / "launch_reports.npz"


def extract(path):
    out = {}
    for key, h, t in chain(
        s.verified(s.MOTION, s.LAUNCH, s.launch_pin()),
        s.verified(s.THREE, s.LARGER, s.larger_pin()),
    ):
        n = min(96, h["passes"] - 1)
        prior, _ = window.through(h, t, n)
        target, _ = window.through(h, t, n + 1)
        out[key + "_prior"] = np.array(json.dumps(prior, sort_keys=True))
        out[key + "_through"] = np.array(json.dumps(target, sort_keys=True))
        out[key + "_orders"] = t["lab"][: n + 1]
        out[key + "_opening"] = t["lo"][0] - t["hi"][0]
        out[key + "_loops"] = t["rate"][: n + 1]
    np.savez_compressed(path, **out)


def integrate(signed):
    # Conditional on this edge's closing error, each other edge
    # independently prevents a move here if ranked earlier AND it moves.
    z, w = roots_hermitenorm(96)
    out = np.full((len(signed), 4), 1 / 8)
    for i in range(3):
        other = [j for j in range(3) if i != j]
        delta = (signed[:, other] - signed[:, i, None]) / np.sqrt(3)
        wait = 1 - 0.5 * ndtr(delta[:, :, None] - z)
        out[:, i] = wait.prod(axis=1) @ w / (2 * np.sqrt(2 * np.pi))
    np.testing.assert_allclose(out.sum(axis=1), 1, rtol=0, atol=1e-12)
    return out


def check(data, key, n):
    # Use the archived numerical cutoff only for the independent check.
    # launch.report() separately computes it without seeing any results.
    h = json.loads(data[key + "_prior"].item())
    last = json.loads(data[key + "_through"].item())
    lab = data[key + "_orders"]
    rate = data[key + "_loops"]
    np.testing.assert_array_equal(sphere._codes(h), sphere._codes(last)[:, :-3])
    fields = l.fields(h, lab[:-1], data[key + "_opening"], False)
    rows = np.array(list(l.releases(h, n)))
    terms = []
    for _ in range(n):
        terms.append(next(fields))
    means, loops = [np.stack(series, axis=1) for series in zip(*terms, strict=True)]
    peers, m = l.choices(h, rows, means)
    y = l.observed(last, lab, rows, peers)
    p = integrate(m[0])
    probs = dict(
        full=p,
        additive=integrate(m[1]),
        symmetric=(p + integrate(-m[0])) / 2,
        uniform=np.broadcast_to([7 / 24] * 3 + [1 / 8], p.shape),
    )
    for name, r in l.probabilities(m).items():
        np.testing.assert_allclose(probs[name], r, rtol=0, atol=1e-12)
    positions = np.arange(len(y)), y
    result = {}
    for name, r in probs.items():
        if name == "full":
            continue
        dif = np.log(p[positions]) - np.log(r[positions])
        result[name] = dict(
            total=float(dif.sum()),
            double=float(dif[rows[:, 2] == 1].sum()),
            vacancy=float(dif[rows[:, 2] == -1].sum()),
        )
    # Loop meter errors do not influence any of the selection rules.
    a, b = (np.sum((rate[1 : n + 1] - v) ** 2) / 3 for v in loops)
    df = loops[0].size
    return dict(
        components=df,
        loop_log_ratio=float((b - a) / 2),
        power=float(a),
        tail=float(2 * min(chi2.cdf(a, df), chi2.sf(a, df))),
        trials=len(y),
        miss=int(sum(y == 3)),
        log_ratios=result,
    )


def report():
    scores = {}
    with np.load(PACKET, allow_pickle=False) as data:
        for name in ("launch", "larger"):
            records = json.loads((s.HERE / (name + ".json")).read_bytes())
            for key, row in records.items():
                scores[key] = check(data, key, row["labels"])
    return scores


if __name__ == "__main__":
    if len(sys.argv) > 1:
        extract(Path(sys.argv[1]))
    else:
        print(json.dumps(report(), indent=2, allow_nan=False))
