"""One detector chooses the labels, another tests the order of their powers."""

import json
import numpy as np

from .. import field_transfer as transfer
from ..dipole_clock import bulk
from . import power

THRESHOLD = np.log(23 * 2 * 2 / 0.01)


def compare(high, low, y, z, c, var):
    """Null: true total weighted power of y no larger than that of z."""
    if high.shape != low.shape or high.shape != y.shape or high.shape != z.shape:
        raise ValueError("unpaired")
    h = high * c
    M = (h * high).sum()
    S = (h * h).sum()
    w = np.arange(1, 100) / (200 * var * max(c))
    slack = 1 - 2 * w[:, None] * var * c
    tau = w[:, None] * c / slack
    denom = var * S + M / (2 * w)
    lam = M / denom
    # Penalize the companion sample's unknown mean through its measured square.
    cost = 0.5 * lam**2 * denom + len(high) * np.log(slack).sum(1) / 2
    design = lam * M - tau @ (low**2 + var).sum(0) - cost
    i = design.argmax()
    score = lam[i] * (h * y).sum() - tau[i] @ (z**2).sum(0) - cost[i]
    return dict(
        n=len(y),
        index=int(i),
        log_bound=score,
        design=design[i],
        measured_difference=np.sum(c * (y * y - z * z)) / len(y),
    )


def select(design, y, c, var):
    n = len(y) // 2
    count = max(n // 5, 1)
    rank = np.sum(c * design**2, axis=1)
    start = np.argsort(rank[:n], kind="stable")
    end = np.argsort(rank[-n:], kind="stable") + len(y) - n
    results = {}
    for key, a, b in [("rise", end, start), ("fall", start, end)]:
        i, j = a[-count:], b[:count]
        test = compare(design[i], design[j], y[i], y[j], c, var)
        test.update(high=(i + 1).tolist(), low=(j + 1).tolist())
        results[key] = test
    return results


def run():
    out = dict(pins=power.PINS, cut=THRESHOLD, panels={})
    for group in power.PINS:
        cases = {}
        for key, info, tape, *_ in power.receipts(group):
            cal, a, b, blank = power.projected(info, tape)
            c = np.repeat(cal["mean_square"], [3, 5])
            _, src, _ = transfer.prepare(info, tape["lo"][0] - tape["hi"][0])
            forecast, _ = bulk.evolve(
                cal["model"], **{k: v[..., :8] for k, v in src.items()}
            )
            row = cases[key] = dict(
                meter=select(a, b, c, 3.0),
                network=select(forecast[2:-1:3], (a + b) / 2, c, 1.5),
            )
            print(
                key,
                [
                    round(t["log_bound"], 1)
                    for method in row.values()
                    for t in method.values()
                ],
                flush=True,
            )
        pooled = {
            method: {
                kind: sum(r[method][kind]["log_bound"] for r in cases.values())
                for kind in ("rise", "fall")
            }
            for method in ("meter", "network")
        }
        out["panels"][group] = dict(cases=cases, pool=pooled)
    return out


if __name__ == "__main__":
    (power.HERE / "order.json").write_text(
        json.dumps(run(), indent=2, allow_nan=False) + "\n"
    )
