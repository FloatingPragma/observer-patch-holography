"""Two independent field receivers test the signed angular translations."""

import json
from math import atan, exp, sqrt

import numpy as np

from .light_plan import PLAN
from .registration import HERE, digest

RAW = HERE / "light_capture.json"
N = 2**58
EPS = 2e-8


def meter(rows, index):
    # The trial records the source answer, terminal success, two
    # electric signs and, when requested, the circular colour answer.
    a = np.asarray(rows, dtype=float) / N
    assert a.shape in ((2, 2, 5), (2, 2, 9)) and a.min() >= 0
    assert max(abs(a.sum(axis=(1, 2)) - 1)) < 1e-14
    sign = np.array([[1, 1, -1, -1], [1, -1, 1, -1]])[index]
    trials = a[:, :, 1:].reshape(2, 2, 4, -1)
    hits = trials.sum(axis=(1, 2, 3))
    if min(hits) < 0.02 or max(hits) - min(hits) > 2 * EPS:
        raise ValueError("Arrival frequency unresolved")
    w = trials[0] + 1j * trials[1]
    weight = w.sum(axis=-1)
    if w.shape[-1] == 2:
        diff = w[:, :, 0] - w[:, :, 1]
    else:
        diff = weight
    z = weight.sum(axis=0) @ sign
    y = (diff[1] - diff[0]) @ sign
    if abs(z) < 0.65 * hits[0]:
        raise ValueError("Insufficient electric visibility")
    # Empirical bound on conditional variance from the hit rate.
    eps = sqrt(2 * (max(hits) + EPS) * 44 / N) + 4 * 44 / (3 * N) + 3e-12
    radius = sqrt(2) * eps
    q = y / z
    dq = radius * (1 + abs(q)) / (abs(z) - radius)
    return z, y, q, dq, hits[0], diff.real.sum()


def gain(held, index):
    _, _, r, b, _, _ = meter(held, index)
    if abs(r.real) > b or r.imag <= b:
        raise ValueError("Invalid signed reference")
    return r.imag, b


def response(scans, cal, i, orientation=1):
    g, b = cal
    f = []
    bounds = []
    for rows in scans:
        _, _, q, dq, h, _ = meter(rows, i)
        if abs(q.real) > dq:
            raise ValueError("Unexpected phase in charge contrast")
        value = q.imag / g
        f.append(value)
        bounds.append((dq + b * abs(value)) / (g - b))
    z, p, m = f
    r, s, t = bounds
    return (
        0.75 * complex(2 * z - p - m, orientation * (m - p)),
        0.75 * (2 * r + s + t),
        0.75 * (s + t),
        h,
    )


def product_error(k, repeats, steps):
    return steps * k**3 * exp(k / repeats) / (3 * repeats**2)


def make():
    data, forecast = [json.loads(f.read_bytes()) for f in (RAW, PLAN)]
    assert data["forecast"] == digest(PLAN) and data["trials"] == N
    assert (
        data["input"] == forecast["input"]
        and data["manifest_sha256"] == forecast["manifest_sha256"]
    )
    reports = {}
    for i, site in enumerate("WT"):
        cal = gain(data["normal"]["held"], i)
        q = meter(data["reverse"]["held"], i)
        assert abs(q[2].imag + cal[0]) < cal[1] + q[3]
        answers = {}
        for label, polarity in (("normal", 1), ("reverse", -1)):
            for home, sweep in data[label]["records"].items():
                config = forecast["cameras"][home]
                rec = []
                for setting, pred in zip(sweep, config["settings"], strict=True):
                    detail = {}
                    for tag, raw in setting.items():
                        flip = tag == "flipped"
                        known = pred["sites"]["W" if flip else tag]
                        c = polarity * known["cos"]
                        s = polarity * known["sin"] * (-1 if flip else 1)
                        measured, dc, ds, h = response(
                            raw, cal, i, config["orientation"]
                        )
                        window = (
                            product_error(pred["wave_number"] + 0.000003, 64, 3)
                            + known["phase_radius"]
                        )
                        error = abs(measured - complex(c, s))
                        assert (
                            abs(measured.real - c) < dc + window
                            and abs(measured.imag - s) < ds + window
                        )
                        detail[tag] = {
                            "electric_cos": measured.real,
                            "electric_sin": measured.imag,
                            "radius_cos": dc,
                            "radius_sin": ds,
                            "phase_allowance": window,
                            "center_error": error,
                            "hit": h,
                        }
                    rec.append(detail)
                answers[home + "_" + label] = rec
        items = [p for w in answers.values() for m in w for p in m.values()]
        reports[site] = {
            "gain": cal[0],
            "radius": cal[1],
            "step": 2 * atan(cal[0]) / data["theta"],
            "worst": max(p["center_error"] for p in items),
            "max_sine_radius": max(p["radius_sin"] for p in items),
            "lower": min(
                abs(m[t]["electric_sin"]) - m[t]["radius_sin"]
                for w in answers.values()
                for m in w
                for t in ("W", "T", "flipped")
            ),
            "scans": answers,
        }
    return {
        "manifest_sha256": data["manifest_sha256"],
        "forecast": digest(PLAN),
        "input": digest(RAW),
        "meters": reports,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
