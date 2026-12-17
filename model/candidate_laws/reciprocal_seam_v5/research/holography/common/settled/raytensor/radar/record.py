"""v5 signed forecasts and a separate metric calibration of the one-clock reader."""

import hashlib
import json
import sys
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from .. import panel
from ..cone import bit
from ..matter import reversal
from . import finite

HERE = Path(__file__).resolve().parent
ETA = np.diag([-1.0, 1, 1, 1])
P = np.array([1.0, 0.6, 0.8, 0])
X = 1 / (189 * pi)
SPEED = 0.5
STAMP = 2**51


def forecast():
    path = HERE.parents[5] / "cloud/receipts/level202-r13952/manifest.json"
    master = hashlib.sha256(path.read_bytes()).hexdigest()
    data = (HERE.parent / "cone/bit.json").read_bytes()
    sha = hashlib.sha256(data).hexdigest()
    assert master == "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
    assert sha == "61bbaab96cd733ab814382e786dc9e0a1a843fc70bd906fe961d500d67e77f9c"
    original = json.loads(data)
    assert original["manifest"] == master
    out = {"manifest": master, "simulated_bit_followup": sha}
    for kind in ("ray", "mixture", "shuffle"):
        values = []
        for row, frame in zip(original[kind], panel.settings(), strict=True):
            assert row["gain"] == str(frame.gain)
            u, err = bit.infer(row)[3]
            weight = SPEED * (1 - SPEED**2) * X / 18
            values.append([-weight * u, weight * err])
        out[kind] = values
    return out


def estimate(pairs, tick, fifth=None):
    """Only integer pairs and time unit. Optional assumed fifth derivative bound."""
    send, back = np.array(pairs).T * tick
    time, dist = (back + send) / 2, (back - send) / 2
    assert (
        len(time) == 3
        and np.all(np.diff(time) > 0)
        and np.all((dist > 0) & (dist < time))
    )
    t = time / time[-1]
    inv = np.linalg.inv(np.array([np.ones_like(t), t**2, t**3]).T)
    inv[1] /= time[-1] ** 2
    speed, coeff = (inv @ (dist / time))[:2]
    k = -6 * coeff / (speed * (1 - speed**2))
    if fifth is None:
        return speed, k
    dv, dc = (abs(inv) @ (3 * tick / time + fifth * time**4 / 120))[:2]
    lo, hi = speed - dv, speed + dv
    if not 0 < lo <= hi < 1:
        raise ValueError("Speed uncertainty prevents division")
    vc = min(max(1 / sqrt(3), lo), hi)
    choices = [
        -6 * a / (v * (1 - v**2))
        for a in (coeff - dc, coeff + dc)
        for v in (lo, hi, vc)
    ]
    return min(choices), max(choices)


def trajectory(velocity, drive, cubic):
    """Proper geodesic for the independent conformally flat control."""

    def rhs(_, state):
        x, v = state[:4], state[4:]
        dp = (ETA @ x + drive * (P @ x) * P) / 2
        scale = 1 + dp @ x / 2 + cubic * x[0] ** 3
        dp[0] += 3 * cubic * x[0] ** 2
        return np.r_[v, (2 * (dp @ v) * v - (v @ ETA @ v) * (ETA @ dp)) / scale]

    solution = solve_ivp(
        rhs,
        (0, 0.04),
        np.r_[np.zeros(4), velocity],
        method="DOP853",
        rtol=2e-13,
        atol=1e-15,
        dense_output=True,
    )
    assert solution.success
    return solution.sol


def returns(central, mirror, h):
    # The simulator samples the reflection event. Its coordinates, mirror
    # clock and trial velocity are withheld from the inverse.
    records = []
    for step in (1, 2, 3):
        q = mirror(step * h)[:4]
        pair = []
        for sign in (1, -1):

            def equation(t, q=q, sign=sign):
                diff = central(t)[:4] - q
                return diff[0] + sign * np.linalg.norm(diff[1:])

            t = brentq(equation, 0, 0.04, xtol=1e-18, rtol=1e-15)
            pair.append(round(t * STAMP))
        records.append(pair)
    return records


def laboratory(normal, drive, cubic, h):
    central = trajectory(normal, drive, cubic)
    w = normal[1:]
    axes = np.vstack((w, np.eye(3) + np.outer(w, w) / (1 + normal[0])))
    traces = []
    for e in axes.T:
        mirror = trajectory((normal + SPEED * e) / sqrt(1 - SPEED**2), drive, cubic)
        traces.append(returns(central, mirror, h))
    return traces


def recover(traces):
    return np.array(
        [sum(estimate(pairs, 1 / STAMP)[1] for pairs in sample) for sample in traces]
    )


def experiment():
    n = reversal.normals()
    stamps = {
        key: [laboratory(row, sign * X, 0.1, 0.0015) for row in n]
        for key, sign in (("positive", 1), ("negative", -1))
    }
    plus, minus = map(recover, stamps.values())
    out = reversal.reverse_rate(1, np.zeros(4), plus, minus)
    return {
        "geometry_control_only": {
            "ticks_per_unit": STAMP,
            "synthetic_pairs": stamps,
            "ricci_plus": plus.tolist(),
            "ricci_minus": minus.tolist(),
            "odd_prediction": float(out["held_odd"]),
            "odd_observed": float(out["odd_clock"][-1]),
            "potential_prediction": float(out["held_potential"]),
            "force": float(out["wave"]),
        },
        "signed_mean_cubic_forecast_and_halfwidth": forecast(),
        "finite_controls_only": finite.report(),
        "relaunch_controls_only": finite.ordinal_control(),
    }


if __name__ == "__main__":
    path = HERE / "receipt.json"
    result = experiment()
    if "--write" in sys.argv:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    original = json.loads(path.read_text())
    for label, bank in result.items():
        if label == "geometry_control_only":
            for key, values in bank.items():
                if key == "synthetic_pairs":
                    for arm, pairs in values.items():
                        np.testing.assert_allclose(
                            pairs, original[label][key][arm], atol=2, rtol=0
                        )
                else:
                    np.testing.assert_allclose(
                        values, original[label][key], atol=1e-5, rtol=0
                    )
        else:
            assert bank == original[label]
    print("Verified forecast, synthetic records and held finite controls.")
