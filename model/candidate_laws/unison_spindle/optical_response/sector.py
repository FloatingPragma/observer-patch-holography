"""Measure Wilson second variations on the delivered real trace reports."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
from math import log, sqrt

import numpy as np
from scipy.special import ndtri

from ..reunion_stock import read as source

HERE = Path(__file__).parent
ALPHA = 0.01 / (200 * 6 * 16)
Z = -float(ndtri(ALPHA))
CUT = -log(ALPHA)
# Columns in this order for conditional detector covariance.
LINEAR = np.array([[1 / 3, 0], [0, 1 / 2], [2 / 15, 3 / 10], [1 / 3, -1 / 2]])
NOISE = 3 * LINEAR @ LINEAR.T
WINDOWS = {
    "1": (1, 1),
    "2+": (2, None),
    "2-8": (2, 8),
    "9-24": (9, 24),
    "25-64": (25, 64),
    "65+": (65, None),
}


def moments(info, tape):
    """Use each physical loop report once. Do not average the two copies."""
    a, b = (tape["rate"][:, :, k] for k in (0, 2))
    assert a.shape == (info["passes"], len(info["faces"]) // 2 + 2)
    k3, k2 = a / 3, b / 2
    K = 0.4 * k3 + 0.6 * k2
    # Same number of distinct edges as corners for a noise-only comparison.
    blank = (tape["lo"][:, : a.shape[1]] + tape["hi"][:, : a.shape[1]]) / 2
    blank[1:] -= tape["close"][:-1, : a.shape[1]]
    blank[1:] /= sqrt(2)
    labels = np.arange(1, len(a) + 1)
    # Neighbouring even reports have independent noise from all chosen targets.
    lower = np.zeros_like(K, bool)
    lower[1:-1] = (K[:-2] + K[2:]) < 0
    lower[1::2] = False
    result = {}
    for name, (first, last) in WINDOWS.items():
        use = (labels >= first) & (labels <= (last or len(a)))
        x, y = k3[use], k2[use]
        mid = K[use][lower[use]]
        result[name] = dict(
            n=x.size,
            s3=float(x.sum()),
            s2=float(y.sum()),
            sq3=float((x * x).sum()),
            sq2=float((y * y).sum()),
            cross=float((x * y).sum()),
            blank=float((blank[use] ** 2).sum() / 3),
            selected=len(mid),
            selected_sum=float(mid.sum()),
        )
    return result


def deviance(Q, n):
    """Minus log Chernoff upper bound under a central chi-square."""
    return float((Q - n - n * log(Q / n)) / 2) if Q > n else 0.0


def rms_bound(Q, n):
    """One-sided lower limit from the noncentral chi-square upper tail."""
    if Q <= n + 2 * sqrt(n * CUT) + 2 * CUT:
        return 0.0
    return sqrt(NOISE[3, 3] * (Q - n + 2 * CUT - 2 * sqrt((2 * Q - n) * CUT)) / n)


def metrics(row):
    n = row["n"]
    if not n:
        return dict(n=0)
    a, b = row["s3"] / n, row["s2"] / n
    means = np.array([a, b, 0.4 * a + 0.6 * b, a - b])
    se = np.sqrt(NOISE.diagonal() / n)
    Q = (row["sq3"] + row["sq2"] - 2 * row["cross"]) / NOISE[3, 3]
    # Covariance of the actual conditional means, with divisor n.
    cov = np.array([[row["sq3"], row["cross"]], [row["cross"], row["sq2"]]]) / n
    cov -= np.outer([a, b], [a, b]) + (1 - 1 / n) * NOISE[:2, :2]
    out = dict(
        n=n,
        means=means.tolist(),
        se=se.tolist(),
        covariance=[cov[0, 0], cov[0, 1], cov[1, 1]],
        chi=float(Q),
        equality=deviance(Q, n),
        rms_low=rms_bound(Q, n),
        blank=deviance(row["blank"], n),
        selected=row["selected"],
    )
    if row["selected"]:
        out["selected_mean"] = row["selected_sum"] / row["selected"]
        out["selected_se"] = sqrt(NOISE[2, 2] / row["selected"])
    return out


def one(job):
    pin, info, tape = source.extract(job)
    return job[1], pin, moments(info, tape)


def summary(rows):
    cases = {k: {name: metrics(m) for name, m in r.items()} for k, r in rows.items()}
    panels = {}
    for level in ("L2", "L3"):
        subset = [v for k, v in rows.items() if k.startswith(level)]
        panels[level] = {
            w: metrics(source.total([v[w] for v in subset])) for w in WINDOWS
        }
    return dict(
        alpha=ALPHA, cut=CUT, z=Z, noise=NOISE.tolist(), panels=panels, cases=cases
    )


def run(data, extra, large):
    pins, rows = {}, {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for key, pin, row in pool.map(one, source.jobs(data, extra, large)):
            if key in rows:
                raise ValueError("duplicate booking")
            rows[key] = row
            if pin is not None:
                pins[key] = pin, None
    source.replication.combine(pins, lambda z: len(z))
    prior = json.loads((source.HERE / "read.json").read_bytes())["cases"]
    if rows.keys() != prior.keys() or len(rows) != 180:
        raise ValueError("missing history")
    return summary(rows)


if __name__ == "__main__":
    report = run(**vars(source.parser().parse_args()))
    text = json.dumps(report, allow_nan=False)
    (HERE / "sector.json").write_text(text.replace('}, "L', '},\n"L') + "\n")
    for k, v in report["panels"].items():
        for name, entry in v.items():
            print(k, name, entry["n"], entry["means"], entry.get("selected_mean"))
