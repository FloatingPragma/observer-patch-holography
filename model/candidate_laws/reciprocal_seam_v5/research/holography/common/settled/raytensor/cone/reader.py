"""Equal-area test on the v5 angular and renewal instruments, on independent banks."""

import argparse
import json
from fractions import Fraction as F
from math import sqrt
from pathlib import Path

import numpy as np

from ...skywalk import gain
from .. import experiment, pairs, panel, uniform

ROOT = Path(__file__).parent
SEED = 202612171517
N = 2**48
X = 32
R = (F(0), F(7, 25), F(8, 17), F(20, 29), F(4, 5))
C = (F(1), F(24, 25), F(15, 17), F(21, 29), F(3, 5))
SIX = np.vstack([np.eye(3), -np.eye(3)])
MODES = ("ray", "mixture", "shuffle")


def renewal(rng, r):
    # Given a reset, j counts the previously survived comparisons.
    # The conditional chance of a first return on the next pair is 1/(2j+2).
    d = float((1 - r * r) / 2)
    left = N
    rows = []
    while left:
        hits = int(rng.binomial(left, d))
        left -= hits
        tie = int(rng.binomial(left, 1 / (2 + 2 * len(rows))))
        left -= tie
        rows.append((hits, tie))
    return {
        "pairs": sum((j + 1) * sum(row) for j, row in enumerate(rows)),
        "hits": sum(row[0] for row in rows),
        "stops": [list(row) for row in rows],
    }


def kernels():
    v, w, _ = panel.design()
    for radius in R:
        y = SIX * float(radius)
        bank = np.stack([uniform.gate(point, v) for point in y]) / float(uniform.P)
        np.testing.assert_allclose(
            bank * w, panel.transition(y, v, w), atol=3e-14, rtol=0
        )
        yield bank


def contrasts(mode, banks):
    f = panel.settings()[0]
    assert f.gain == 1
    _, table = pairs.latent(f, mode == "mixture")
    diff = np.asarray(table[:, 0] - table[:, 1], float)
    return [
        np.round((np.ones_like(k) if mode == "shuffle" else k) @ diff, 14)
        for k in banks
    ]


def shutters(diff, rate, side):
    values, offers = [], []
    for z in diff:
        up, cost = gain.exit_law(4, 0.5 + side * z / 2)
        values.append(round(0.5 + rate * (up - 0.5), 13))
        offers.append(float(cost))
    return values, float(np.mean(offers))


def sample(rng, diff, rate, side, radius):
    values, cost = shutters(diff, rate, side)
    mean = round(sum(values) / len(values), 13)
    # Pulse by pulse a fresh axis and sense are chosen and compared outward.
    # The conditional polar mean r is the same in all six positions.
    area = [int(rng.binomial(N, p)) for p in values]
    visits = int(rng.binomial(N, mean))
    watch = renewal(rng, radius)
    misses = int(rng.negative_binomial(2 * watch["pairs"], mean))
    return {
        "open_by_axis": area,
        "open_clock_bank": visits,
        "clock": watch,
        "misses": misses,
        "mean_admitted_offers_per_shutter": cost,
    }


def arm(records):
    def interval(n):
        return n / N + np.array([-1, 0, 1]) * sqrt(X / (2 * N))

    def direct(group):
        watch = group["clock"]
        return np.array(
            [N / watch["pairs"], 2 * N / (2 * watch["pairs"] + group["misses"])]
        )

    def rate(group):
        hit = interval(group["clock"]["hits"])
        return np.stack([hit, hit * interval(group["open_clock_bank"])])

    centre = rate(records[0])
    out = []
    for r, row in zip(R[1:], records[1:], strict=True):
        x = float(r * r)
        area = 2 * x * interval(sum(row["open_by_axis"]) / 6)
        ratio = rate(row) / centre[:, ::-1]
        count_ratio = direct(row) / direct(records[0])
        est = ratio**2 + area - 1
        direct_est = count_ratio**2 + area[1] - 1
        out.append(np.column_stack([est, direct_est]))
    return np.array(out)


def infer(game):
    a, b = [arm(game[k]) for k in ("plus", "minus")]
    x = np.array([float(r * r) for r in R[1:]])
    # Endpoints low, centre, high from renewal termination, then the raw tick rate.
    return (a - b[:, :, [2, 1, 0, 3]]) * (9 / x[:, None, None])


def residuals(inferred):
    x = np.array([float(r * r) for r in R[1:]])
    f = ((x[1:3] - x[0]) / (x[-1] - x[0]))[:, None, None]
    outer = (1 - f) * inferred[0] + f * inferred[-1]
    return inferred[1:3] - outer[:, :, [2, 1, 0, 3]]


def run():
    rng = np.random.default_rng(SEED)
    result = {
        "manifest": panel.sky.registration()["manifest"],
        "seed": SEED,
        "opportunities": N,
        "radii": [str(r) for r in R],
    }
    reference = [renewal(rng, r) for r in R]
    result["reference"] = reference
    rates = [row["hits"] / reference[0]["hits"] for row in reference]
    banks = list(kernels())
    for mode in MODES:
        delta = contrasts(mode, banks)
        data = {}
        for key, sign in (("plus", 1), ("minus", -1)):
            data[key] = [
                sample(rng, d, s, sign, r)
                for d, s, r in zip(delta, rates, R, strict=True)
            ]
        z = infer(data)
        data["two_clocks"] = z.tolist()
        data["two_interior_residuals"] = residuals(z).tolist()
        result[mode] = data
    return experiment.rounded(result)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    data = run()
    file = ROOT / "marks.json"
    if p.parse_args().write:
        file.write_text(json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n")
    else:
        experiment.replay(data, json.loads(file.read_text()))
    for mode in MODES:
        print(mode, infer(data[mode]), residuals(infer(data[mode])))


if __name__ == "__main__":
    main()
