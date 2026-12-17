"""Score competing messages sent after calibration, before the check report."""

import json
from pathlib import Path

import numpy as np

from .readings import survey

STEP = 2.0**-15
ACCEPT = 0.001
HERE = Path(__file__).resolve().parent


def encode(*fields):
    message = np.rint(np.stack(fields) / STEP)
    if np.any(abs(message) >= 2**15):
        raise ValueError("message exceeds the agreed signed scale")
    return message.astype(np.int16)


def decode(msg):
    return msg.astype(float) * STEP


def forecasts(p, settings):
    x, y, k, l = p.T
    a = settings[:, 0] / settings.sum(axis=1)
    b = 1 - a
    rules = {
        "adapt_space": (
            encode(x + y, k + l, (b * k - a * l) / np.sqrt(a * b)),
            lambda u, v, w: np.sqrt(u * u + v * v + w * w),
        ),
        "mean": (encode(x + y, k + l), lambda u, v: np.hypot(u, v)),
        "space": (
            encode(x + y, k + l, k - l),
            lambda u, v, w: np.sqrt(u * u + v * v + w * w),
        ),
        "two_surfaces": (
            encode(x, y, k, l),
            lambda a, b, c, d: np.hypot(a, c) + np.hypot(b, d),
        ),
        "two_surfaces_reduced": (
            encode(x + y, k, l),
            lambda u, v, w: np.sqrt(u * u + 2 * (v * v + w * w)),
        ),
        "known_two_settings": (
            encode(k, l),
            lambda v, w: sum(
                (q + f * f / q) / 2 for q, f in zip(settings.T, (v, w), strict=True)
            ),
        ),
    }
    for name, (msg, fn) in rules.items():
        # When the receiver uses the pilot settings charge two bits for
        # the scale and one for the ratio in the agreed eight-entry table.
        extra = 3 if name == "known_two_settings" else 0
        yield name, 16 * len(msg) + extra, fn(*decode(msg))


def receipt():
    data = json.loads((HERE / "pulses.json").read_bytes())
    p, _, _ = survey(data, False)
    _, truth, _ = survey(data, True)
    result = {}
    for role in ["held", "detuned"]:
        selected = np.array([r == role for _, r in data["menu"]])
        scales = np.array([s for s, _ in data["menu"]])[selected]
        settings = np.column_stack([scales, scales * (1 if role == "held" else 0.6)])
        result[role] = {}
        for name, bits, y in forecasts(p[selected], settings):
            err = abs(y / truth[selected] - 1)
            result[role][name] = {
                "bits_per_query": bits,
                "within_tolerance_by_scale": [
                    int(np.sum(row <= ACCEPT)) for row in err.reshape(4, 8)
                ],
                "within_tolerance": int(np.sum(err <= ACCEPT)),
                "maximum_relative_error": float(np.max(err)),
            }
    return {"tolerance": ACCEPT, "quantum": STEP, "scores": result}


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=1, allow_nan=False))
