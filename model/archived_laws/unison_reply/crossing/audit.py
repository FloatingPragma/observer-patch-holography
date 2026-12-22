"""Post-panel checks. Do not change any count or the registered tests."""

from collections import defaultdict
import json
from math import log

import numpy as np
from scipy.stats import binomtest, fisher_exact

from .. import forecast, front, readout
from . import reserve, run


def intervals():
    """All constraints in the one-coefficient class on the six untouched starts."""
    constraints = defaultdict(list)
    for key, pair in reserve.load():
        for tag, arm in pair.items():
            _, inequalities = forecast.forecasts(key, *arm, tag)
            constraints[tag].extend(inequalities)
    return {
        tag: dict(even=forecast.interval(cuts, 1), odd=forecast.interval(cuts, 2))
        for tag, cuts in constraints.items()
    }


def compare(x, y):
    """Move mass from phase π to 0 in an equal mixture of settings."""
    n = len(x)
    a, b = int(x.sum()), int(y.sum())
    total = x + y
    same_plus, same_minus = (int((total == k).sum()) for k in (2, 0))
    different = n - same_plus - same_minus
    p = (a + b) / (2 * n)
    return dict(
        p=p,
        delta=(a - b) / n,
        slope=(a - b) / n * log((1 - p) / p),
        fisher=float(fisher_exact([[a, n - a], [b, n - b]]).pvalue),
        same_plus=same_plus,
        same_minus=same_minus,
        pair_tests=dict(
            equal_rates=float(binomtest(a - same_plus, different, 0.5).pvalue),
            sum_one=float(binomtest(same_plus, same_minus + same_plus, 0.5).pvalue),
        ),
    )


def report():
    signs = defaultdict(list)
    stock = defaultdict(set)
    versions = defaultdict(set)
    for name, j, _, i, t, h in run.load():
        mesh = front.field.layout(i)
        w = front._words(i)
        gain = front._gains(mesh, w, t["lab"])
        for k, x in dict(
            gain=gain,
            loads=w[:, :, -1] // 3 % 3,
            close=t["close"],
            loops=t["rate"],
            orders=t["lab"],
        ).items():
            stock[k].add(x.tobytes())
        arm = name.replace("0", "").replace("Pi", "")
        # This is the *local active* history. Information imported at seal
        # is part of the larger delivery, not part of this detector.
        local = readout.project((i, t, h), 12, len(h))
        answer = local["signs"].pop(2)
        versions[arm].add(json.dumps(local, sort_keys=True))
        if abs(answer) != 1 or len(signs[name]) != j:
            raise ValueError("wrong measurement")
        signs[name].append(int(answer > 0))
    pairs = {}
    for name in ("signal", "quiet"):
        x, y = [np.array(signs[name + tag]) for tag in ("0", "Pi")]
        pairs[name] = compare(x, y)
    return dict(
        unique={k: len(v) for k, v in stock.items()},
        other_local_data={k: len(v) for k, v in versions.items()},
        price_intervals=intervals(),
        pairs=pairs,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
