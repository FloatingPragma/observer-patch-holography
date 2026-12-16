"""Predict the C3 contact's electric change from two unsorted charge frequencies."""

from hashlib import sha256
import json
from math import hypot, sin
from pathlib import Path

import numpy as np

OUT = Path(__file__).with_suffix(".json")
GAP = OUT.parent.parent / "row_13/neutral_gap.json"
STAR = OUT.parent.parent / "row_26/contact_transfer.json"


def limits(row):
    """Two lines, equal sum and equal sum with relative i."""
    a, b, x, y = row
    z = (a + b) / 2
    radius = hypot((a - b) / 2, x - z, y - z)
    return [z - radius, z + radius]


def panel(raw, cut, g, k):
    returns = np.array([raw["returns"][i][0] for i in ("1", "5")])
    f = np.array([raw["joint4"]["charge_at_Y"][i] for i in ("1", "5")])
    prices = np.array([k * c * (2 * cut + c) / 4 for c in (1, -3)])
    omega = [hypot(g, w / 2) for w in prices]
    hops = np.array([(g * sin(w) / w) ** 2 for w in omega])[:, None] * f
    a = hops.sum(axis=0)
    j, control = returns.T @ hops
    beta = (prices[0] - prices[1]) / (returns[0, 0] - returns[1, 0])
    alpha = prices[0] - beta * returns[0, 0]
    work = alpha * a + beta * j
    flag = f.sum(axis=0)
    return dict(
        cut=cut,
        alpha=alpha,
        beta=beta,
        arrival=a.tolist(),
        joint=j.tolist(),
        flag=flag.tolist(),
        odd=((flag - work / g) / 2).tolist(),
        work=limits(work),
        signed=limits(work / g),
        charge_test=limits(a / 8 - j),
        changed_reference=limits(a / 8 - control),
    )


def report():
    gap = json.loads(GAP.read_bytes())
    cal = json.loads(STAR.read_bytes())
    g, k = cal["exchange"], cal["work_unit"]
    return dict(
        manifest=gap["manifest"],
        inputs={p.name: sha256(p.read_bytes()).hexdigest() for p in (GAP, STAR)},
        exchange=g,
        k=k,
        N=panel(gap["N"], 0, g, k),
        P=panel(gap["P"], -3, g, k),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
