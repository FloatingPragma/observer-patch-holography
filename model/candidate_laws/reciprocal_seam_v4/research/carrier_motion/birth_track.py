"""Register the two colour-only reconstructions using four shared sightings."""

import json
from itertools import permutations
from math import sqrt

import numpy as np

from . import birth_beat as beat
from . import born, network, opening
from .registration import HERE, digest

COLOUR = HERE / "birth_colour_signs.json"
SURFACE = HERE / "birth_surface_signs.json"
EPS = 8e-8
WAVE = 1e-10
PAIRS = list(permutations(range(5), 2))
REFERENCE = [(1, 2), (0, 3), (0, 2), (0, 4)]
IDX = [born.SITES.index(k) for k in REFERENCE]
LIFT = np.array([born.SITES.index(tuple(sorted(z))) for z in PAIRS])


def pilot_frame():
    # E uses only its end-colour calibration and the registered port names.
    colours = np.array(
        [np.subtract(row["plus"], row["minus"]) for row in network.colour_bank()]
    )
    u, v = np.array(opening.read()["contacts"])[:, :2].T
    arms = (colours[u] - colours[v]) / 2
    pilot = np.vstack([-arms[::-1].cumsum(axis=0)[::-1], np.zeros(12)])
    points, _ = born.receiver_frame(pilot, born.SECOND)
    return np.array(
        [
            np.r_[
                (points[i] + points[j]) / 2, np.linalg.norm(points[j] - points[i]) / 2
            ]
            for i, j in born.SITES
        ]
    )


def signal(row, digits):
    x, y = np.moveaxis(np.asarray(row), -1, 0)
    return (x + 1j * y) / digits


def square(k):
    if abs(k.imag).max() > WAVE or k.real.min() < 0.6:
        raise ValueError("Unresolved gain")
    return 9 * (1 / k.real - 1)


def frame(k):
    # Keep only the four reference columns for the inverse.
    d = square(k[:, IDX])
    norm = d[:, 0]
    base = norm[IDX[1:]]
    dot = (base + norm[:, None] - d[:, 1:]) / 2
    G = dot[IDX[1:]]
    if abs(G - G.T).max() > 1e-8:
        raise ValueError("Reciprocity")
    w, V = np.linalg.eigh((G + G.T) / 2)
    e = 9 * WAVE / (0.6 * (0.6 - WAVE))
    floor = w.min() - 4.5 * e
    if floor <= 0:
        raise ValueError("Plane")
    x = dot @ ((V / np.sqrt(w)) @ V.T)
    residual = abs(norm - (x * x).sum(axis=1)).max()
    size = np.linalg.norm(x, axis=1).max()
    m = sqrt(floor)
    rad = (1.5 * sqrt(3) * e + 4.5 * e * size / (2 * m)) / m
    if residual > 1e-7:
        raise ValueError("Non-Euclidean")
    return x, {
        "gram": G.tolist(),
        "least_axis_squared": float(floor),
        "square_error": float(e),
        "largest_norm": float(size),
        "position_radius": float(rad),
        "orthogonal_allowance": float(sqrt(residual + e + rad * (2 * size + rad))),
    }


def recover(panel, shots, tags, mode):
    calibration = {tuple(row["pair"]): row["yes"] for row in panel["pilots"]}
    if set(calibration) != set(PAIRS) or len(panel["pilots"]) != 20:
        raise ValueError("Sharp preparations")
    cal = np.array([calibration[k] for k in PAIRS]).T / shots
    samples = {q["tag"]: q[mode] for q in panel["records"]}
    if set(samples) != set(tags) or len(panel["records"]) != len(tags):
        raise ValueError("Timing")
    y = np.array([samples[j] for j in tags]).T / shots
    M = np.vstack((np.ones(20), cal[:19]))
    R = np.linalg.inv(M)
    if np.linalg.norm(R @ M - np.eye(20), np.inf) > 1e-9:
        raise ValueError("Defective inverse")
    p = (R @ np.vstack((np.ones(len(tags)), y[:19]))).T
    gain = np.linalg.norm(R[:, 1:], np.inf)
    if 2 * EPS * gain > 0.00013:
        raise ValueError("Conditioning")
    limit = 2 * EPS * np.linalg.norm(cal[19:] @ R[:, 1:], np.inf) + 2 * EPS
    diff = abs(p @ cal[19:].T - y[19:].T).max(axis=1)
    return (
        p,
        R[:, 1:],
        {
            "pilot_norm": float(gain),
            "bin_radius": float(2 * EPS * gain),
            "least_bin": float(p.min()),
            "reserve_limit": float(limit),
            "largest_held_per_stop": diff.tolist(),
            "reserve_failures": int((diff > limit).sum()),
        },
    )


def paths(p, R, xyz, clock, space_error):
    x = xyz[LIFT]
    c = p @ x
    # Direct functional bound. The exact probabilities sum to one.
    # Evaluate each coordinate on the inverse, avoiding 20 separate radii.
    r = 2 * EPS * np.linalg.norm(abs(x.T @ R).sum(axis=1)) + space_error
    step = np.diff(c, axis=0)
    distance = np.linalg.norm(step, axis=1)
    if min(distance) <= 2 * r:
        raise ValueError("Unresolved motion")
    bands = np.asarray(clock["intervals"])
    dt = bands.mean(axis=1)
    velocity = step / dt[:, None]
    err = (
        2 * r + np.linalg.norm(velocity, axis=1) * np.ptp(bands, axis=1) / 2
    ) / bands[:, 0]
    sigma = np.linalg.svd(step[:3], compute_uv=False)[-1] - 2 * sqrt(3) * r
    if sigma <= 0:
        raise ValueError("Flat history")
    return {
        "positions": c.tolist(),
        "radius": float(r),
        "first_three_minimum_singular_lower": float(sigma),
        "distance": distance.tolist(),
        "distance_radius": float(2 * r),
        "bearings": (step / distance[:, None]).tolist(),
        "bearing_angle_radians": np.arcsin(2 * r / distance).tolist(),
        "velocities": velocity.tolist(),
        "velocity_radius": err.tolist(),
    }


def compare(a, b, x, y):
    i, *j = IDX
    # The three directions determine the map up to the errors of the
    # surface inversion. Test only on settings outside that calibration.
    u, _, v = np.linalg.svd(y[j] - y[i])
    O = u @ v
    # x is in the positive square-root frame. No independent length fit.
    delta = y[i] - x[i] @ O
    err = x @ O + delta - y
    pos = np.array(a["positions"]) @ O + delta - b["positions"]
    vel = np.array(a["velocities"]) @ O - b["velocities"]
    direct = np.array(a["bearings"]) @ O - b["bearings"]
    return {
        "orthogonal": O.tolist(),
        "translation": delta.tolist(),
        "max_pilot_discrepancy": float(np.linalg.norm(err, axis=1).max()),
        "max_position_difference": float(np.linalg.norm(pos, axis=1).max()),
        "max_velocity_difference": float(np.linalg.norm(vel, axis=1).max()),
        "max_bearing_chord": float(np.linalg.norm(direct, axis=1).max()),
    }


def field(control, x, y, p, R, order):
    # The A calibration gave four columns only at zero lag. Compare all
    # three lags with the second frame and test the two alternative filters.
    d = ((y[:, None, :] - y[None, :, :]) ** 2).sum(axis=2)
    r = ((x[:, None, :] - x[None, :, :]) ** 2).sum(axis=2)
    size = control["digits"]
    data = {name: signal(v, size) for name, v in control["probes"].items()}
    lag = np.asarray(control["lags"])[:, None, None]
    ideal = 9 / ((3 + 1j * lag) ** 2 + d)
    f = 9 / ((3 + 1j * lag) ** 2 + r)
    err = abs(data["turned"] - ideal)
    if err.max() > WAVE:
        raise ValueError("Ruler error")
    reserve = signal(
        [
            next(row["reading"] for row in control["moving"] if row["tag"] == tag)
            for tag in order
        ],
        size,
    )
    at = ideal[2, LIFT]
    radius = 2 * EPS * np.linalg.norm(at.T @ R, np.inf) + 2 * WAVE
    diff = abs(p @ at - reserve)
    if diff.max() > radius:
        raise ValueError("Moving reading")
    return {
        "ten_pair_max_complex_error": float(err.max()),
        "surface_frame_later_max": float(abs(data["turned"][1:] - f[1:]).max()),
        "max_square_difference": float(abs(d - r).max()),
        "controls": {
            k: {
                "max_later_error": float(abs(arr[2] - ideal[2]).max()),
                "different_pairs": int(
                    np.sum(abs(arr[2] - ideal[2])[np.triu_indices(10, 1)] > 1e-7)
                ),
            }
            for k, arr in data.items()
        },
        "moving_tests": int(reserve.size),
        "max_moving_error": float(diff.max()),
        "moving_radius": float(radius),
    }


def make():
    colour = json.loads(COLOUR.read_bytes())
    surf = json.loads(SURFACE.read_bytes())
    raw = json.loads(beat.INPUT.read_bytes())
    assert colour["pair_clock_source_sha256"] == digest(beat.INPUT)
    assert surf["colour_sha256"] == digest(COLOUR)
    assert colour["positions"] == [list(p) for p in PAIRS]
    assert surf["sightings"] == [list(p) for p in born.SITES]
    assert (
        colour["manifest_sha256"]
        == surf["manifest_sha256"]
        == raw["manifest_sha256"]
        == opening.read()["manifest_sha256"]
    )
    assert colour["delays"] == [*range(20), 24, 31]
    assert surf["width"] == 3 and surf["lags"] == [0, 2, 4]
    k = signal(surf["probes"]["turned"][0], surf["digits"])
    x, space = frame(k)
    y = pilot_frame()
    rows = []
    order = None
    for c, h, xyz, e in zip(
        colour["panels"],
        raw["panels"],
        [x, y],
        [space["position_radius"], 1e-11],
        strict=True,
    ):
        assert c["home"] == h["home"]
        clock = beat.read(h, raw)
        if order is not None and order != clock["order"]:
            raise ValueError("Unmatched order")
        order = clock["order"]
        p, R, fit = recover(c, colour["shots"], order, "ignored")
        _, _, quiet = recover(c, colour["shots"], order, "quiet")
        if fit["reserve_failures"] or quiet["reserve_failures"] != len(order):
            raise ValueError("Marking control")
        path = paths(p, R, xyz, clock, e)
        held = {row["tag"]: row["ordered"] for row in colour["check"]}
        check = np.array([held[tag] for tag in order]) / colour["shots"]
        test = abs(p - check).max()
        if test > fit["bin_radius"] + EPS:
            raise ValueError("Location")
        rows.append(
            {
                "home": h["home"],
                "calibrated": fit,
                "unmarked_control": quiet,
                "held_ordered_error": float(test),
                "track": path,
            }
        )
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "source_sha256": {f.name: digest(f) for f in (COLOUR, SURFACE, beat.INPUT)},
        "scope": "Centres and secant velocities over fresh strict releases. Separate clock and position measurements. Spatial units use the registered apertures and material calibration.",
        "order": order,
        "anchors": IDX,
        "surface": space,
        "panels": rows,
        "comparison": compare(rows[0]["track"], rows[1]["track"], x, y),
        "field": field(surf, x, y, p, R, order),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
