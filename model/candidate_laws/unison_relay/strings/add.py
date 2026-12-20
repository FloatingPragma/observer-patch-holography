"""Can earlier single-edge measurements predict line signals without fitting the line?"""

import json
import numpy as np
from scipy.stats import binom

from ...unison_reply import packet
from ..exchange import bearing_runs, remote_score as instrument
from . import read, runs


def meters(t):
    return t["close"][:25], instrument.local(t, [3, 8, 9])


def difference(plus, minus):
    return tuple((a - b) / 2 for a, b in zip(meters(plus), meters(minus), strict=True))


def isolated():
    shifts = {}
    for key, (_, t, _) in bearing_runs.load():
        if not key.startswith("sweep"):
            continue
        index = int(key.split("-")[1])
        edge, s = bearing_runs.GRID[index]
        if s < 0:
            lower = t
        else:
            shifts[edge] = difference(t, lower)
    sums = []
    for route in runs.PATHS:
        line = read.path(route, bearing_runs.PAIRS)
        sums.append(
            tuple(
                sum(line[j] * shifts[j][m] for j in np.flatnonzero(line))
                for m in (0, 1)
            )
        )
    return sums


def report():
    sums = isolated()
    decoders = [sums[k][1] for k in (0, 6)]
    reference = []
    blind = []
    evaluated = []
    for key, (_, t, _) in runs.load():
        if key.startswith("cal"):
            if key.endswith("-0"):
                lower = t
            else:
                reference.append(difference(t, lower))
        elif int(key) <= 96:
            blind.append(read.routes(meters(t)[1], decoders))
        else:
            evaluated.append(meters(t)[0])
    chosen = np.argmax(blind, axis=1)
    truth = []
    scores = []
    for _, n, k, s in runs.cases():
        if 1 <= n <= 96:
            truth.append(int(k == 6))
        elif n >= 97:
            actual = s * evaluated[n - 97]
            y, z = reference[k][0], sums[k][0]
            scores.append(
                [
                    (np.sum((actual - z) ** 2) - np.sum((actual - y) ** 2)) / 6,
                    np.sum((z - y) ** 2) / 6,
                ]
            )
    hits = int(sum(chosen == np.array(truth)))
    out = []
    for (a, b), (x, y) in zip(reference, sums, strict=True):
        out.append(
            dict(
                max_electric=float(np.max(abs(a - x))),
                max_local=float(np.max(abs(b - y))),
                local_nats=float(np.sum((b - y) ** 2) / 6),
            )
        )
    return dict(
        single_receipt=packet.digest(bearing_runs.BOOK),
        path_receipt=packet.digest(runs.BOOK),
        correct=hits,
        n=len(chosen),
        tail=float(binom.sf(hits - 1, len(chosen), 0.5)),
        actual_log_vs_sum=float(np.sum(scores, axis=0)[0]),
        predicted_log_vs_sum=float(np.sum(scores, axis=0)[1]),
        errors=out,
        decisions=chosen.tolist(),
        log_ratios=np.array(scores).tolist(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
