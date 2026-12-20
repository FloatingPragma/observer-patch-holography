"""A local signed field test on every unambiguous free step of the returned vacancy."""

from collections import defaultdict
import json

import numpy as np

from ...unison_loom import balance
from ...unison_reply import packet
from . import flux_runs, paths, release


def meter(info, t, steps):
    d = balance.design(info)[0]
    c = balance.loops(info, d)
    if not np.all(abs(c).sum(0) == 5):
        raise ValueError("wrong sphere")
    response = (2 / 5) * c
    # Each of the two independent levels has variance 3. The central
    # loop projection has variance 3*(2^2 + 3^2)/5^2 per corner.
    covariance = 6 * np.eye(len(c)) + (39 / 25) * (response @ response.T)
    groups = defaultdict(list)
    for k, a, b, f in steps:
        (edge,) = np.flatnonzero((d[a] == 1) & (d[b] == -1))
        groups[k - 1].append((edge, f))
    info_sum = score = 0.0
    for k, rows in groups.items():
        edges, gains = map(np.array, zip(*rows, strict=True))
        z = (2 * t["rate"][k, :, 1] - 3 * t["rate"][k, :, 3]) / 5
        y = (
            t["close"][k, edges]
            - (t["lo"][k, edges] + t["hi"][k, edges]) / 2
            + response[edges] @ z
        )
        weight = np.linalg.solve(covariance[np.ix_(edges, edges)], gains)
        info_sum += float(weight @ gains)
        score += float(weight @ y)
    return info_sum, score


def report():
    result = {}
    for key, reader, first in (("immediate", release, 4), ("held", flux_runs, 64)):
        information = value = 0.0
        count = 0
        for _, (i, t, _) in reader.load():
            steps = paths.ancestry(i, t["lab"], first)["motions"]
            inc, v = meter(i, t, steps)
            count += len(steps)
            information += inc
            value += v
        result[key] = dict(
            receipt=packet.digest(reader.BOOK),
            steps=count,
            signed_score=value,
            information=information,
            gain=value / information,
            log_unit_vs_zero=value - information / 2,
            log_unit_vs_reverse=2 * value,
        )
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
