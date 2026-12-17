"""Independent rim, interior and entropy observations on the same rest setting."""

import argparse
import json
from hashlib import sha256
from math import asin, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq

from . import reader as m
from . import reference as ref

SEED = 202612171551
N = 2**56
L = 2**48
RADII = (1 / 8, 4 / 5)
BASE = {"rim": 0.5, "single": sqrt(0.5), "inside": 0.5**1.5}
X = 32
NUM = 3e-12


def stream(rng, size=2**20, horizon=8192):
    """Count literal pairs. Neither the sampling rule nor the tick uses a volume."""
    u = rng.random((size, 3)).max(axis=1)
    left = np.arange(size)
    gap = np.zeros(size, dtype=int)
    cost = np.zeros(size, dtype=int)
    mismatch = np.zeros(size, dtype=bool)
    first = np.zeros(size, dtype=bool)
    for i in range(horizon):
        cost[left] += 1
        high = rng.random((2, len(left))) < u[left]
        answer = high | (rng.random(high.shape) < 0.5)
        gap[left] += rng.integers(2, size=len(left)) - rng.integers(2, size=len(left))
        a = answer[0] != answer[1]
        mismatch[left[a]] = True
        if not i:
            first[left[a]] = True
        left = left[~a & (gap[left] != 0)]
        if not len(left):
            break
    return {
        "cycles": size,
        "cap": horizon,
        "censored": len(left),
        "pairs": int(cost.sum()),
        "hits": int(mismatch.sum()),
        "immediate": int(first.sum()),
        "launch_r2": float((u * u).mean()),
        "dwell_r2": float(np.average(u * u, weights=cost)),
        "hit_r2": float((u[mismatch] ** 2).mean()),
    }


def admission():
    v, w, _ = m.panel.design()
    hit, b = m.panel.observe(m.panel.settings()[0], False)
    assert hit == 1
    means = (v @ b / 3) ** 2
    law = np.column_stack([(1 - means) / 2, np.zeros(len(v)), (1 + means) / 2])
    score = np.arange(-1, 2)
    switch = 0.5 + (score[:, None] - score[None, :]) / 4
    return v, w, (w @ law) @ switch @ law.T


def probabilities(R, rate, order=20):
    """Average fresh responses over the three independently selected banks."""
    v, w, active = admission()
    nodes, weights = leggauss(order)
    chi = asin(R)
    theta = np.r_[chi, (nodes + 1) * chi / 2]
    # Angle to the incident polarization. No contraction coefficient enters the sampler.
    u = np.array([0.6, 0.8, 0])
    axes = nodes[:, None] * u + np.sqrt(1 - nodes**2)[:, None] * np.array([0, 0, 1])
    s = np.cos(theta)[:, None]
    y = np.sin(theta)[:, None, None] * axes
    K = (3 * (1 + y @ v.T) ** 2 + s[:, :, None] ** 2 * (1 - np.sum(v * v, axis=1))) * (
        2 / 7
    )
    np.testing.assert_allclose(K @ w, 1, rtol=0, atol=2e-14)
    p = K @ (w * active)
    dx = np.sin(theta[1:]) ** 2 * weights * chi / 2
    w_hit = dx * s[1:, 0] * (s[1:, 0] - sqrt(1 - R * R)) * 16 / (pi * R)
    rows = []
    c = ref.coefficients(64).astype(float)
    for prob in p, 1 - p:
        confirmed = prob**2 / (1 - 2 * prob * (1 - prob))
        Q = 0.5 + rate * s / sqrt(2) * (confirmed - 0.5)
        assert 0.49 < Q.min() <= Q.max() < 0.51
        mark = Q * np.polynomial.polynomial.polyval(1 - Q, c)

        def average(a):
            return a @ (weights / 2)

        rows.append(
            {
                "rim": float(average(mark[0] ** 2)),
                "single": float(average(mark[0])),
                "inside": float(dx @ average(mark[1:] ** 3) / sum(dx)),
                "ticket": float(w_hit @ average(prob[1:])),
                "disclose": float(sum(w_hit)),
            }
        )
    return rows


def sample(rng, arm):
    def draws(n, p):
        return rng.binomial(n, round(p, 14), size=N // L)

    counts = {k: int(draws(L, arm[k]).sum()) for k in BASE}
    seen = draws(L, arm["disclose"])
    active = draws(seen, arm["ticket"] / arm["disclose"])
    counts["seen"] = int(seen.sum())
    counts["D"] = int(rng.binomial(active, 0.5).sum())
    counts["B"] = int(active.sum()) - counts["D"]
    counts["blank"] = counts["seen"] - counts["D"] - counts["B"]
    return counts


def result(entry):
    R = entry["R"]
    a, b = entry["banks"]

    def delta(k):
        return 18 * (a[k] - b[k]) / N

    err = 36 * (sqrt(X / (2 * N)) + NUM)
    live = entry["disclose"]
    ticket_error = 36 * (sqrt(2 * X * live / N) + 2 * X / (3 * N) + NUM)
    v = (asin(R) - R * sqrt(1 - R * R)) / 2 * sqrt(1 - R * R) / R
    rim = R**2 / 2

    def combined(k):
        return [
            v * delta("inside") / BASE["inside"] - rim * delta(k) / BASE[k],
            err * (v / BASE["inside"] + rim / BASE[k]),
        ]

    return {
        "R": R,
        "fixed": combined("rim"),
        "single": combined("single"),
        "unadjusted": [-rim * delta("rim") / BASE["rim"], err * rim / BASE["rim"]],
        "ticket": [delta("D") + delta("B"), ticket_error],
        "volume": [delta("inside") / BASE["inside"], err / BASE["inside"]],
        "area": [delta("rim") / BASE["rim"], err / BASE["rim"]],
    }


def moved(R, rate, order=24):
    """Population check for the power-of-mark volume and area at finite drive."""

    def size(x):
        return (asin(x) - x * sqrt(1 - x * x)) / 2

    roots = []
    areas = []
    for arm in range(2):

        def residual(x, arm=arm):
            interior = probabilities(x, rate, order)[arm]["inside"]
            return size(x) * interior / BASE["inside"] - size(R)

        x = brentq(residual, R * 0.99, R * 1.01, xtol=1e-16)
        roots.append(x)
        areas.append(x * x * probabilities(x, rate, order)[arm]["rim"] / BASE["rim"])
    return roots, -9 * (areas[0] - areas[1])


def run():
    ref.registration()
    m.uniform.hardware()
    tape = (m.ROOT / "reference.json").read_bytes()
    rng = np.random.default_rng(SEED)
    rate = ref.interval(json.loads(tape)["dwell"])[1]
    record = {
        "manifest": ref.SHA,
        "tape": sha256(tape).hexdigest(),
        "seed": SEED,
        "trials": N,
        "dwell": stream(rng),
        "balls": [],
    }
    for R in RADII:
        arms = probabilities(R, rate)
        record["balls"].append(
            {
                "R": R,
                "disclose": arms[0]["disclose"],
                "banks": [sample(rng, arm) for arm in arms],
            }
        )
    return record


if __name__ == "__main__":
    opts = argparse.ArgumentParser()
    opts.add_argument("--write", action="store_true")
    data = run()
    out = m.ROOT / "volume.json"
    if opts.parse_args().write:
        out.write_text(json.dumps(data, indent=2) + "\n")
    else:
        ref.experiment.replay(data, json.loads(out.read_text()))
    print(data["dwell"])
    for entry in data["balls"]:
        print(result(entry))
        print("moved radii and area", moved(entry["R"], 4 / (3 * pi * sqrt(2))))
