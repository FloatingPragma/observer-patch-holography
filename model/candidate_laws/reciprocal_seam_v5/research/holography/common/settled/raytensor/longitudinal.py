"""Matched longitudinal and sign-flip control on a single v5 exposure."""

import json
import sys
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..skywalk.gain import exit_law
from . import experiment, local_entropy, pairs, panel, uniform

HERE = Path(__file__).parent
N = 2**44
R = 3 / 4
DX = 1 / 8
X = 29
SEED = 202612171505


def probabilities():
    f = panel.settings()[0]
    assert f.gain == 1
    clock = local_entropy.clock(json.loads((HERE / "transverse.json").read_text()))
    centre, rim = clock["centre_side_counts"]
    v, _, _ = panel.design()
    _, table = pairs.latent(f, False)
    x = np.vstack([np.eye(3), -np.eye(3)]) * R
    admissions = np.stack([uniform.gate(t, v) for t in x]) / float(uniform.P)
    diff = admissions @ np.asarray(table[:, 0] - table[:, 1], float)
    for j, signal in enumerate(diff):
        sides = []
        for z in (1, -1):
            up, cost = exit_law(4, 0.5 + z * signal / 2)
            q = round(0.5 + rim / centre * (up - 0.5), 13)
            axis = panel.sky.AXES[j % 3]
            rows = []
            for m in [R - DX, R, R + DX]:
                direct = panel.sky.response(
                    q, x[j] * m / R, panel.sky.effects(False, axis)
                )
                if j >= 3:
                    direct = direct[[1, 0, 2]]
                law = [q * (1 + m) / 2, q * (1 - m) / 2, 1 - q]
                np.testing.assert_allclose(law, direct, atol=1e-13, rtol=0)
                rows.append(law)
            sides.append((rows, cost))
        yield sides


def signed(count):
    total = count[0] + count[1]
    error = sqrt(2 * X / total)
    m = (count[0] - count[1]) / total
    return np.array([m - error, m, m + error])


def length(counts):
    # Log sqrt(Fisher) on the calibrated linear family of sign means.
    left, base, right = counts
    q = (base[0] + base[1]) / N
    m = signed(base)
    slope = (signed(right) - signed(left)[::-1]) / (2 * DX)
    assert min(slope) > 0 and min(m) > 0 and max(m) < 1
    bracket = q + np.array([-1, 0, 1]) * sqrt(X / (2 * N))
    return (np.log(bracket) - np.log1p(-(m**2))) / 2 + np.log(slope)


def infer(data, key):
    readings = []
    for row in data:
        high, low = row[key], row["minus"]
        readings.append(18 * (length(high) - length(low)[::-1]))
    return np.mean(readings, axis=0)


def run():
    rng = np.random.default_rng(SEED)
    data = []
    targets = []
    for (high, up), (low, down) in probabilities():
        obs, flips = [], []
        for row in high:
            a, b, blank = map(int, rng.multinomial(N, row))
            moved = int(rng.binomial(a, 1 / 8192) - rng.binomial(b, 1 / 8192))
            obs.append([a, b, blank])
            flips.append([a - moved, b + moved, blank])
        data.append(
            {
                "plus": obs,
                "flipped": flips,
                "minus": [rng.multinomial(N, row).tolist() for row in low],
                "mean_offers_per_exit": [float(up), float(down)],
            }
        )
        targets.append(9 * log((1 - high[1][2]) / (1 - low[1][2])))
    target = float(np.mean(targets))
    t = 1 - 1 / 4096
    extra = 18 * log(t) + 9 * log((1 - R**2) / (1 - (t * R) ** 2))
    return experiment.rounded(
        {
            "manifest": panel.sky.registration()["manifest"],
            "seed": SEED,
            "surveys": N,
            "rows": data,
            "estimate": infer(data, "plus").tolist(),
            "control": infer(data, "flipped").tolist(),
            "nominal": [target, target + extra],
        }
    )


if __name__ == "__main__":
    data = run()
    dst = HERE / "longitudinal.json"
    if "--write" in sys.argv:
        dst.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        experiment.replay(data, json.loads(dst.read_text()))
    for name in ("estimate", "control", "nominal"):
        print(name, data[name])
