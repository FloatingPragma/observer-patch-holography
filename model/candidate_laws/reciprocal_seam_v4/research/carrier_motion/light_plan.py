"""Infer the carrier's normal and wave number on the material step.

Only the local colour scans and earlier distance bands are inputs. No
pulse code, exposure price or presumed incidence angle enters the fit.
"""

import json
from cmath import exp, phase
from math import dist, sqrt

from .joint_frame import OUT as FRAME
from .registration import HERE, digest

SITES = HERE / "light_ports.json"
PLAN = HERE / "light_plan.json"
EPS = 2.5e-7
AXIS = 0.000009
KERR = 0.000003


def means(row):
    assert min(row) >= 0 and max(row) <= 2**48
    return [2 * a / 2**48 - 1 for a in row]


def pair(row):
    a, b, c, d = means(row)
    return -3 / 8 * (a - b - c + d)


def volume(row):
    a, b, c, d, e, f, g, h = means(row)
    return 3 / 8 * (a - b - c + d - e + f + g - h)


def parameters(u, setting):
    scan, a, b, hand = setting
    j, p, m = means(scan)
    z = 3 / 4 * complex(2 * j - p - m, m - p)
    k = phase(z)
    if not (abs(abs(z) - 1) < 2e-6 and 2.9 + KERR < k < 3.1 - KERR):
        raise ValueError("Unit phase unresolved")
    s = sqrt(1 - u * u)
    x = pair(a)
    y = (pair(b) - u * x) / s
    h = volume(hand) / s
    if (
        abs(x * x + y * y + h * h - 1) > 1e-5
        or h < 0.995 + AXIS
        or sqrt(x * x + y * y) + 2 * AXIS > 0.1
    ):
        raise ValueError("Outside angular aperture")
    return k, [x, y, h]


def make():
    meta, geom = [json.loads(p.read_bytes()) for p in (SITES, FRAME)]
    assert (
        meta["map"] == digest(FRAME)
        and meta["manifest_sha256"] == geom["manifest_sha256"]
    )
    assert meta["repetitions"] == 64 and meta["trials"] == 2**48
    predictions = {}
    for home, lab in meta["reports"].items():
        cal = geom["homes"][home]
        u = pair(lab["pair"])
        assert 0.4472 < u < 0.4473
        orientation = 1 if cal["coordinates"]["T"][2][0] > 0 else -1
        settings = []
        for row in lab["settings"]:
            k, n = parameters(u, row)
            axis = [orientation * x for x in n]
            samples = {}
            for q in ("W", "T", "X"):
                co = cal["centers"][q]
                dx = cal["coordinates"][q]
                err = sum(
                    max(abs(lo - v), abs(hi - v))
                    for v, (lo, hi) in zip(co, dx, strict=True)
                )
                mag = sum(map(abs, co))
                radius = (k + KERR) * (err + mag * AXIS) + mag * KERR
                assert radius < 0.001
                theta = k * sum(x * y for x, y in zip(axis, co, strict=True))
                y = exp(1j * theta)
                samples[q] = {
                    "phase": theta,
                    "phase_radius": radius,
                    "cos": y.real,
                    "sin": y.imag,
                }
            settings.append({"wave_number": k, "direction": axis, "sites": samples})
        predictions[home] = {"ab": u, "orientation": orientation, "settings": settings}
    p, w = predictions.values()
    gaps = []
    for x, y in zip(p["settings"], w["settings"], strict=True):
        assert abs(x["wave_number"] - y["wave_number"]) < 2 * KERR
        i, j, z = x["direction"]
        gaps.append(dist([i, j, -z], y["direction"]))
    assert max(gaps) < 2 * AXIS
    return {
        "manifest_sha256": meta["manifest_sha256"],
        "geometry": digest(FRAME),
        "input": digest(SITES),
        "direction_gap": max(gaps),
        "cameras": predictions,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
