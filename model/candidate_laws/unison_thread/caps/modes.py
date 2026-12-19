"""After the repeat test, separate parts of the impulse in the phase prediction."""

import json
from math import log
import numpy as np
from .. import window
from . import phase, read, repeat


def report():
    pp, pm = (phase.view(arm) for arm in ("pp", "pm"))
    delta = pm.flow[0] - pp.flow[0]
    g = read.moments(pp.head)
    low = delta @ g @ g.T
    share = float((low @ low) / (delta @ delta))
    word = phase.forecast(*window.through(pp.head, pp.readings, phase.LABEL))
    diag = np.array([1 / 9] * 3 + [-1 / 6] * 2)
    ref = phase.compare(pp, pm)["positive"][1]
    seen = repeat.score()["arms"]["pm"]
    k, n = seen["plus"], seen["n"]
    out = {}
    for name, d in (
        ("unchanged", 0 * delta),
        ("lowest_three", low),
        ("remaining", delta - low),
        ("all", delta),
    ):
        x = float(d[68])
        p = phase.chance(word * np.exp(1j * (phase.LABEL - 1) * x * diag))

        def gain(k):
            return k * log((ref - read.PAD) / (p + read.PAD)) + (n - k) * log(
                (1 - ref - read.PAD) / (1 - p + read.PAD)
            )

        out[name] = dict(
            edge=x, probability=p, observed_gain=gain(k), expected_gain=gain(n * ref)
        )
    if abs(out["all"]["probability"] - ref) > 1e-10:
        raise ValueError("missed phase")
    return dict(share=share, plus=k, n=n, comparison=out)


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
