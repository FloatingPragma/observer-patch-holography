"""Blind principal line estimates from one-step pump records."""

import json
import math
from pathlib import Path
import numpy as np

p = Path(__file__).parent
z = json.loads((p / "loop.json").read_text())
N = z["N"]
err = math.sqrt(2 * math.log(2 * 10000 / 0.01) / N) + 1e-10


def estimate(y):
    s = y[1:-1]
    i, j = int(np.argmax(s)) + 1, int(np.argmin(s)) + 1
    a = y[i - 1] + y[i + 1] - y[j - 1] - y[j + 1]
    b = 2 * (y[i] - y[j])
    corners = [
        math.acos((a + v * 4 * err) / (b + w * 4 * err))
        for v in (-1, 1)
        for w in (-1, 1)
    ]
    return [min(corners), max(corners)]


rows = [r for r in z["data"] if r["t"] == 1 and 0 <= r["m"] <= 8]
x = rows[-1]["meter"]
flux = [(-x[1] + v * 6 * x[2]) / 8 for v in [-1, 1]]
a = estimate([r["obs"]["single"][1][0] for r in rows])
b = estimate([r["obs"]["joint"][1][2] for r in rows])
ratio = [b[0] / a[1], b[1] / a[0]]


def period(r):
    return [2 * math.pi * flux[0] / r[1], 2 * math.pi * flux[1] / r[0]]


out = dict(
    signed_error=err,
    flux_per_drive=flux,
    individual=a,
    product=b,
    ratio=ratio,
    period=period(a),
    joint_period=period(b),
)
assert ratio[0] < 2 < ratio[1]
print(out)
# Test neighbouring phase wraps using second-turn fluxes on fresh copies.
gain = z["fit"][1]
vis = z["fit"][0]
alias = {}
for j in range(-8, 9):
    slope = gain + j * math.pi / 3
    alias[j] = max(
        abs(vis * math.sin(slope * r["flux"]) - r["obs"]["joint"][1][0])
        for r in z["data"]
        if r["t"] == 2
    )
assert alias[0] < 1e-4 and min(v for j, v in alias.items() if j) > 0.1
out["second_turn_peak_errors"] = alias
print(alias)
(p / "periods.json").write_text(json.dumps(out, indent=1) + "\n")
