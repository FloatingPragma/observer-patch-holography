"""Weigh contact activation against a wait using only terminal charge positions."""

from math import acos, cos, sin, sqrt
from pathlib import Path
import json

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from . import spatial_gap as sg

OUT = Path(__file__).with_suffix(".json")


def angle(p, rate):
    r = 1 - p
    return acos((r * r + p * p * r - rate) / (2 * p * r**1.5))


def decode(p, left, right, s):
    """No field, exchange price, surcharge, or phase measurement supplied."""
    if s not in (-1, 1) or not 0 < p < 1:
        raise ValueError("check the orientation and transfer")
    alpha, beta = angle(p, left), angle(p, right)
    r = sqrt(1 - p)

    def parameters(t):
        w = acos(r * cos(t))
        return w, w * r * sin(t) / sin(w)

    def residual(t):
        _, b = parameters(t)
        return s * b + (2 + s) * t - (alpha - beta) / 2

    t = brentq(residual, -1.5, 1.5, xtol=1e-15)
    w, b = parameters(t)
    g = w * sqrt(p) / sin(w)
    common = alpha - b - 3 * t
    return dict(
        theta=t,
        omega=w,
        K=alpha - 3 * t - w,
        exchange=g,
        b=b,
        fee=common - g,
        left_angle=alpha,
        right_angle=beta,
    )


def observe(guide, active=0.0, all_times=0.0, first=0.0):
    """On the enrolled guide only the middle visit leaves the endpoints idle."""
    sector, ix = guide
    h, k = [sector._generator(layer)[np.ix_(ix, ix)] for layer in sector.layers]
    a = expm(
        -1j * (h + np.diag([active + all_times + first] * 2 + [active + all_times] * 6))
    )
    b = expm(-1j * (k + np.diag([all_times] + [all_times + active] * 6 + [all_times])))
    full = a @ b @ a
    return [
        float(abs(a[1, 0]) ** 2),
        float(abs(full[0, 0]) ** 2),
        float(abs(full[7, 7]) ** 2),
    ]


def reverse(guide, active=0.0, all_times=0.0, first=0.0):
    """Isolate the first three and reverse the order. Park the other five."""
    sector, ix = guide
    energy = sector.electric[ix[:3]]
    gates = []
    for j in (1, 0):
        gen = np.diag(energy + all_times)
        gen[j : j + 2, j : j + 2] += sg.dynamics.RATE * np.array(
            [[1.0, -1.0], [-1.0, 1.0]]
        )
        gen[j : j + 2, j : j + 2] += (active + (first if j == 0 else 0)) * np.eye(2)
        gates.append(expm(-1j * gen))
    return float(abs((gates[0] @ gates[1] @ gates[0])[2, 2]) ** 2)


def panel(guide, s, **fees):
    p, left, right = observe(guide, **fees)
    reading = decode(p, left, right, s)
    local = reverse(guide, **fees)
    k01 = reading["K"] + angle(p, local) - reading["left_angle"]
    return dict(
        transfer=p,
        left=left,
        right=right,
        reverse=local,
        inferred=reading,
        first_contact=k01,
    )


def report():
    data = json.loads(sg.INPUT.read_bytes())
    assert data["manifest"] == sg.PIN and data["packet_sha256"] == sg.SOURCE
    tests = []
    checks = {}
    for src in data["sources"]:
        for arm in src["settings"]:
            guide = sg.guide(src, arm)
            s = -1 if arm["pattern"] == "balanced" else 1
            key = f"{arm['pattern']}_{arm['f']}"
            reading = panel(guide, s)
            # Only now compare with the price of the isolated first contact.
            sector, ix = guide
            active = sector._generator(sector.layers[0])[np.ix_(ix[:2], ix[:2])]
            parked = sector.electric[ix[2]]
            stated = float(np.linalg.eigvalsh(active)[0] - parked)
            tests.append(
                dict(
                    group=src["group"],
                    entry=src["entry"],
                    key=key,
                    left_holder=src["path"][-8],
                    right_holder=src["path"][-1],
                    reverse_holder=src["path"][-6],
                    s=s,
                    **reading,
                    direct=stated,
                )
            )
            if key not in checks:
                checks[key] = dict(
                    active=panel(guide, s, active=0.006),
                    first=panel(guide, s, first=0.006),
                    common=panel(guide, s, all_times=2.37),
                )
    return dict(manifest=sg.PIN, packet=sg.SOURCE, tests=tests, controls=checks)


if __name__ == "__main__":
    result = report()
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(
        len(result["tests"]),
        max(abs(r["direct"] - r["first_contact"]) for r in result["tests"]),
    )
