"""Interarrival clocks. No sign-selected launches, resets or time weights."""

import json
from math import atanh, log, sinh, sqrt

import numpy as np

from ..skytime import clock
from . import flight as f

SEED = 202612171216
N = 1 << 19
WORDS = ("0", "01", "0101001", "0001011")


def joint(word, reverse=False):
    # The stock is at D, always sent to A. The final search order can be
    # reversed while retaining the labels on the same physical ports.
    v = f.swap(0, 2)[:, 0]
    v = f.s.product(tuple(1 - int(t) for t in word)) @ v
    code, yes, no = f.s.analysis(1, "X")
    v = f.s.product(code) @ v
    items = [(0, *yes), (*no, 5)]
    p = np.zeros((2, 3))
    for arm in [1, 0] if reverse else [0, 1]:
        for i, j in enumerate(items[arm]):
            v = f.swap(0, j) @ v
            p[arm, i] = abs(v[0]) ** 2
            v[0] = 0
            v = f.swap(0, j) @ v
    assert np.linalg.norm(v) < 1e-13 and abs(p.sum() - 1) < 1e-13
    return p / p.sum()


def dates(z, t):
    # An end-of-round reading. A tick can be written only after a pair.
    first = z.reshape(-1, 2)
    second = t.reshape(-1, 2)
    d = first[:, 0] != first[:, 1]
    w = np.r_[0, np.cumsum(second[:, 0].astype(int) - second[:, 1])]
    last = np.maximum.accumulate(np.where(d, np.arange(1, len(d) + 1), 0))
    inc = np.zeros(len(z), int)
    inc[1::2] = w[1:] == w[last]
    out = inc.cumsum()
    assert int(out[-1]) == clock.ticks(first, second)[0]
    return out


def spans(when, tag):
    times = when[tag]
    gaps = np.diff(times)
    span = int(gaps.sum())
    assert span == int(times[-1] - times[0])
    return {
        "hits": len(times),
        "gaps": len(gaps),
        "elapsed": span,
        "leading": int(times[0]),
        "trailing": int(when[-1] - times[-1]),
        "same_date": int((gaps == 0).sum()),
        "mean": float(gaps.mean()),
    }


def train(word, rng):
    p = joint(word)
    assert abs(p - joint(word, True)).max() < 1e-13
    assert abs(p - f.aperture(word)).max() < 1e-13
    slot = rng.choice(6, size=N, p=p.flatten())
    # After each D detection, one local pulse gives the second fair sign.
    # If at B restore D with a full transfer before the next dispatch.
    t = f.s.product((0,))[:, 0]
    assert abs(abs(t[:2]) ** 2 - 0.5).max() < 1e-13
    assert abs(abs(f.swap(0, 1)[0, 1]) - 1) < 1e-13
    when = dates(slot < 3, rng.random(N) < abs(t[0]) ** 2)
    readings = [spans(when, tag) for tag in (slot < 3, slot >= 3)]
    plus, minus = (w["mean"] for w in readings)
    h = f.balls.echo(word)[0]
    y = atanh(h)
    gain = (minus - plus) / sqrt(2)
    return {
        "word": word,
        "ports": np.bincount(slot, minlength=6).tolist(),
        "ticks": int(when[-1]),
        "arrival_dates": readings,
        "relative_rate": float(when[-1] * sqrt(8) / N),
        "expected_rate": sqrt(1 - h * h),
        "raw_scaled_difference": gain,
        "target_y": y,
        "optical_radius": sinh(y),
        "log_readout": 0.5 * log(minus / plus),
        "product": plus * minus,
    }


def run():
    rng = np.random.default_rng(SEED)
    cases = [train(w, rng) for w in WORDS]
    y = cases[1]["target_y"]
    for case in cases:
        case["calibrated_at_01"] = y * case["optical_radius"] / sinh(y)
    a, b = (w["optical_radius"] / w["target_y"] for w in cases[2:])
    return {
        "manifest": f.s.registration()["manifest"],
        "N": N,
        "seed": SEED,
        "cases": cases,
        "min_relative_error": (b - a) / (b + a),
    }


if __name__ == "__main__":
    (f.HERE / "shared.json").write_text(json.dumps(run(), indent=2) + "\n")
