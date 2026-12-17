"""Held normal and angular tests from the v5 paired terminal signs."""

import argparse
import json
from math import ceil, sqrt
from pathlib import Path

import numpy as np

from ..scatter import radii, shells
from ..sky import sky
from ..skywalk.kernel import close
from . import panel as p

HERE = Path(__file__).parent
SEED = 202612171415
X = 26


def joint(rng, n, passed, signs, v, w):
    # Two independently sampled axes, matched on the pilot for each comparison.
    # Y=0 for either miss. The two preparations share just the activation
    # uniform and the fair D/B coin. Keep the joint categories.
    h = (v @ signs / 3) ** 2
    mass = passed**2
    prob = np.stack([(mass - h) / 2, np.full(len(v), 1 - mass), (mass + h) / 2], axis=1)
    assert np.min(prob) > -2e-13
    prob = np.maximum(prob, 0)
    diff = np.arange(3)[:, None] - np.arange(3)[None, :]
    plus = (w @ prob) @ np.maximum(diff, 0) @ prob.T / 2
    minus = (w @ prob) @ np.maximum(-diff, 0) @ prob.T / 2
    both = (1 - plus - minus) / 2
    pair = np.stack([plus, minus, both, both], axis=1)
    close(pair.sum(axis=1), np.ones(len(v)))
    close(2 * (plus - minus), w @ h - h)
    draws = np.array([rng.multinomial(n, row) for row in pair])
    tag = rng.binomial(draws[:, :3], 0.5)
    return np.c_[tag, draws[:, :3] - tag, draws[:, 3]]


def slope(bank, n, d):
    # D+,D-,D both,B+,B-,B both,neither.
    diff = bank[:, 0] - bank[:, 1] + bank[:, 3] - bank[:, 4]
    return 18 * diff / (d**2 * n)


def bound(f, coeff, n):
    # Bernstein per contrast. Bound pass by the largest filter singular probability.
    d = float(f.gain)
    g = float(f.normal[0])
    lim = min(1, d * (g + sqrt(g * g - 1)))
    a = coeff * 9 / d**2
    vtot = 4 * lim**2 * (a @ a) / n
    return sqrt(2 * X * vtot) + 2 * X * 4 * np.max(abs(a)) / (3 * n)


def frame(rng, f, mixed, v, w, reader):
    d = float(f.gain)
    passed, signs = p.observe(f, mixed)
    n = ceil(2**29 / d**2)
    # Independent unsigned count, fresh spatial activations and an independent
    # activation series for the squared-clock and unmodified aperture readers.
    unsigned = int(rng.binomial(n, min(1, passed**2)))
    spatial = joint(rng, n, passed, signs, v, w)
    other = joint(rng, n, passed, signs, v, w)
    reports = slope(spatial, n, d)
    journal = slope(other, n, d)
    raw = shells.kernel(np.linalg.norm(v, axis=1), p.R)
    trials = {
        "area": (reader, reports),
        "two_clocks": (48 * w * (0.5 - (v * v).sum(axis=1)), journal),
        "raw_aperture": (w * (raw - w @ raw) / p.AREA, journal),
    }
    predicted = (v @ (signs / d)) ** 2
    signed = w @ predicted - predicted
    readout = {
        key: [a @ vec, bound(f, a, n), a @ signed] for key, (a, vec) in trials.items()
    }
    readout["unsigned"] = [
        unsigned / (n * d * d),
        sqrt(2 * X / n)
        / d**2
        * min(
            1, d * (float(f.normal[0]) + np.linalg.norm(np.array(f.normal[1:], float)))
        )
        + 2 * X / (3 * n * d**2),
        (passed / d) ** 2,
    ]
    readout["successful_only"] = reader @ signed * (d / passed) ** 2
    return {
        "normal": list(map(str, f.normal)),
        "gain": str(f.gain),
        "trials_per_cell": n,
        "unsigned_pairs": unsigned,
        "spatial": spatial.tolist(),
        "second_bank": other.tolist(),
        "readings": readout,
    }


def recover(data):
    tab, held = p.decoder()
    result = {}
    for name in ("unsigned", "area", "two_clocks", "raw_aperture"):
        bank = np.array([z["readings"][name] for z in data])
        x = tab @ bank[:10, 0]
        e = np.abs(tab) @ bank[:10, 1]
        operator = held @ tab
        result[name] = {
            "components": x.tolist(),
            "bounds": e.tolist(),
            "expected": (tab @ bank[:10, 2]).tolist(),
            "held_estimate": held @ x,
            "held_width": np.abs(operator) @ bank[:10, 1],
            "held_read": bank[-1].tolist(),
        }
    return result


def run():
    reg = sky.registration()
    sky.pulse_checks()
    _, activated = radii.register("centre")
    pilots = p.native()
    v, w, m = p.design()
    reader = p.radius_filter(v, w)
    rng = np.random.default_rng(SEED)
    settings = p.settings()
    radii2 = np.sum(v * v, axis=1)
    extent = max(
        np.max(radii2 + (v @ np.array(f.normal[1:], float)) ** 2) for f in settings
    )
    assert extent < 1
    result = {
        "seed": SEED,
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "pilot_words": pilots,
        "orbit_masses": list(map(str, m)),
        "max_chart_radius_squared": extent,
        "interval_in_k": activated["interval_in_k"],
        "finite_area_factor": p.AREA * float(p.ATTENUATION),
        "extrapolated_area_factor": p.AREA,
    }
    for name, mixed in [("ray", False), ("mixture", True)]:
        bank = [frame(rng, f, mixed, v, w, reader) for f in settings]
        result[name] = {"frames": bank, "decoded": recover(bank)}
    return result


def rounded(data):
    if isinstance(data, dict):
        return {k: rounded(v) for k, v in data.items()}
    if isinstance(data, list):
        return [rounded(v) for v in data]
    if isinstance(data, float):
        return round(float(data), 10) + 0.0
    return data


def agree(actual, saved):
    """Keep integer counts exact and allow final floating-point rounding."""
    if isinstance(actual, dict):
        return actual.keys() == saved.keys() and all(
            agree(x, saved[k]) for k, x in actual.items()
        )
    if isinstance(actual, list):
        return len(actual) == len(saved) and all(map(agree, actual, saved))
    if isinstance(actual, float):
        return abs(actual - saved) < 1e-9
    return actual == saved


def replay(actual, saved):
    """Require agreement. A mismatch reports the two whole records."""
    if not agree(actual, saved):
        assert actual == saved


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    data = rounded(run())
    name = HERE / "receipt.json"
    if opt.write:
        name.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        replay(data, json.loads(name.read_text()))
    for kind in ("ray", "mixture"):
        print(kind)
        for key, z in data[kind]["decoded"].items():
            print(
                key,
                *[round(z[k], 6) for k in ("held_estimate", "held_width")],
                z["held_read"],
                "worst width",
                max(z["bounds"]),
            )
        print(data[kind]["decoded"]["area"])


if __name__ == "__main__":
    main()
