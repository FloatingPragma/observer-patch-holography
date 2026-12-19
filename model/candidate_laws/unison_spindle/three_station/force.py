"""Forward and reciprocal predictions for the electric comparison."""

import json
import sys
from pathlib import Path
from math import log, sqrt
import numpy as np
from . import routes

HERE = routes.HERE


def decisions(info, tape):
    m = routes.rec.reader.layout(info)
    words = routes.rec.words(info, m)
    a, b, c, _ = words[1:].transpose(2, 0, 1)
    odd = a + b == 1
    selected = odd | (a + b == 3)
    # q times outward orientation at the initial holder, lower to higher positive.
    sense = (a - b)[selected]
    assert np.all(abs(sense) == 1)
    moved = (a != c)[selected]
    charge = np.where(odd[selected], -1, 1)
    last = tape["close"][:-1][selected]
    future = (tape["hi"][1:] - tape["lo"][1:])[selected]
    if not np.array_equal(sense * future > 0, moved):
        raise ValueError("allocation control")
    along = (sense * last > 0) == moved
    rows = {}
    for label, filt in (
        ("both", True),
        ("positive", charge == 1),
        ("negative", charge == -1),
    ):
        for floor in (0, 1):
            use = filt & (abs(last) > floor * np.sqrt(3))
            rows[f"{label}_{floor}"] = [int(use.sum()), int(along[use].sum())]
    return rows


def summary(n, k):
    # Hoeffding bound for the sum of twice-centred Bernoulli outcomes.
    d = sqrt(2 * (n + 1000) * log(3200 * sqrt(1 + n / 1000))) / (2 * n)

    def advantage(p):
        return -k * log(2 * p) - (n - k) * log(2 - 2 * p)

    return dict(
        n=n,
        success=k,
        rate=k / n,
        interval=[k / n - d, k / n + d],
        over_forward=advantage(0.55),
        over_backward=advantage(0.45),
    )


def run(root):
    data = {}
    for k in routes.larger.KEYS:
        info, tape, _, _ = routes.larger.read(root, "spindle", k)
        data[k] = decisions(info, tape)
    data["pool"] = {
        key: np.array([r[key] for r in data.values()]).sum(0).tolist()
        for key in data["L3-1804"]
    }
    return {k: {key: summary(*x) for key, x in r.items()} for k, r in data.items()}


if __name__ == "__main__":
    result = run(Path(sys.argv[1]))
    (HERE / "force.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
    for k, t in result.items():
        print(k, t["both_0"])
    print(result["pool"]["both_1"])
