"""Freeze weights using only a calibrated field profile and three or four rest frames."""

from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from . import tilted_cap as cap

OUT = Path(__file__).with_suffix(".json")
A = 1 / 8
PANELS = {
    "X": (1, 3 / 5, 1),
    "Y": (2, 3 / 5, -1),
    "rest": (1, 0, 0),
    "Z": (3, 4 / 5, 0),
}
Q = sqrt(1 - A * A)


def shell(star, v, sign, r):
    s = v * v / (1 - v * v)
    u = (1 + s) * r * r
    rim = 4 * pi * star**3 * r * r * sqrt(1 - r * r) / (1 - u) ** 2
    return rim * (1 + sign * s * star**2 * r * r * (1 + 5 * u) / (3 * (1 - u) ** 2))


def survey(c, axis, v, sign):
    origin = np.array(c["point"])
    star = origin @ c["gain_coefficients"]
    frame = np.array(c["flat_frame"])
    g = 1 / sqrt(1 - v * v)
    tips = []
    for j in (-1, 1):
        m = star * Q / (1 - j * g * A)
        tips.append(
            origin + (m - star) * frame[0] + j * g * v * A * m / Q * frame[axis]
        )
    margin = min(min(x[0] - 0.25, 0.75 - x[0]) - np.linalg.norm(x[1:]) for x in tips)
    if margin <= 0:
        raise ValueError("diamond outside the common preparation")
    b = shell(star, v, sign, A)
    vol = quad(lambda r: shell(star, v, sign, r) / sqrt(1 - r * r), 0, A, epsabs=1e-16)[
        0
    ]
    return dict(speed=v, aperture_margin=margin, B=b, V=vol, H=3 * Q * vol / A - b)


def freeze(rows):
    # Unit coefficient for the half-difference (X-Y)/2, no observed area input.
    columns = ["B", "V"] + (["offset"] if len(rows) == 4 else [])
    bank = np.array(
        [[1.0 if key == "offset" else row[key] for row in rows] for key in columns]
    )
    bank /= bank[:, 2, None]
    system = np.vstack(([1.0, -1.0, *([0.0] * (len(rows) - 2))], bank))
    return np.linalg.solve(system, np.eye(len(rows))[0]), np.linalg.cond(system)


def report():
    raw = cap.h.OUT.read_bytes()
    c = json.loads(raw)
    panels = {k: survey(c, *p) for k, p in PANELS.items()}
    combos = {}
    for count in (3, 4):
        names = list(panels)[:count]
        weights, condition = freeze([panels[k] for k in names])
        combos[str(count)] = dict(
            names=names,
            weights=weights.tolist(),
            cost=sum(abs(weights)),
            offset=sum(weights),
            scaled_condition=condition,
        )
    # Source predictions withheld until the weights have been fixed.
    matched = cap.slopes(cap.cap(c, A, PANELS["X"][1]))["half_bulk"]
    for name, (_, _, sign) in PANELS.items():
        row = panels[name]
        row.update(T=sign * matched, Y=sign * matched + pi * row["B"] / 3)
    for data in combos.values():
        for key in ("B", "V", "H", "T", "Y"):
            data[key] = sum(
                w * panels[k][key]
                for k, w in zip(data["names"], data["weights"], strict=True)
            )
    return dict(
        group=c["group"],
        manifest_sha256=c["manifest_sha256"],
        calibration_sha256=sha256(raw).hexdigest(),
        radius=A,
        calibrated_centre=np.dot(c["gain_coefficients"], c["point"]),
        scope="Same prepared scalar profile, conditional first variations in a unit reference",
        panels=panels,
        combinations=combos,
        measured_area=None,
        measured_entropy=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
