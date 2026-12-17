"""Infer distances, frames and motion from two independent receiver tapes.

The position fit reads only polarity counts at fixed filters. The other
settings, the unknown launch and the pilot comparison are later tests.
"""

import json
from math import exp, log, pi

import numpy as np

from . import colour_aperture as ca
from . import contrast_bounds as bounds
from . import visit_clock
from .registration import HERE, digest

FILE = HERE / "colour_aperture.json"


def positions(k):
    r = k[:, 1, 1].real
    d = np.linalg.det(k).real
    assert min(d) > 0 and min(r) > 0
    return np.column_stack([k[:, 0, 1].real, k[:, 0, 1].imag, np.sqrt(d)]) / r[:, None]


def fresh(first, second, a, b, comp):
    p, q = np.array(first[:2]) / sum(first)
    r, s = np.array(second[:2]) / sum(second)
    if comp:
        p, q, r, s = 0.5 - np.array([p, q, r, s])
    assert min(p, q, r, s) > 0
    return (np.sqrt(p * s) - np.sqrt(q * r)) ** 2 / (a * b)


def squared(x):
    return np.sum((x[:, None] - x) ** 2, axis=2)


def filter_tests(mode, section, bank):
    row = section["teams"][bank]
    stops = section["stops"]
    k = ca.trained(mode, bank, row["training"])
    x = positions(k)
    best = squared(x)
    readings = []
    for i, j, p, q in row["pairs"]:
        a, b = stops.index(i), stops.index(j)
        g, h = k[[a, b], 1, 1].real
        score = fresh(p, q, g, h, mode == "free" and bank == 1)
        readings.append([i, j, score, 1 / (1 + score), 1 / (1 + best[a, b])])
    values = np.array(readings)
    out = {
        "receiver": row["receiver"],
        "positions": x.round(9).tolist(),
        "observed_and_optimal_responses": [
            [i, j, round(float(d), 9), round(float(p), 9), round(float(q), 9)]
            for i, j, d, p, q in readings
        ],
        "max_response_difference": round(
            float(abs(values[:, 3] - values[:, 4]).max()), 9
        ),
        "enclosures": bounds.enclose(section, bank, mode),
    }
    return out, k, x


def test_launch(record, bank, reference):
    # Use the second stop in the recorded list (write three) once.
    # Only that one unknown comparison is visible until prediction.
    n = record["stops"].index(3)
    trials = record["teams"][bank]["unknown"]
    c = ca.trained("free", bank, [trials[n]])[0, 0, 1] / reference[n, 0, 1]
    predicted = reference.copy()
    predicted[:, 0, 1] *= c
    predicted[:, 1, 0] *= c.conjugate()
    point = positions(predicted)
    # The withheld counts are opened here.
    hidden = ca.trained("free", bank, trials)
    accepted = positions(hidden)
    rest = [i for i in range(len(point)) if i != n]
    a, b = predicted[rest], hidden[rest]
    spread = np.trace((a - b), axis1=1, axis2=2).real / 2
    delta = (a - b)[:, 0, 1]
    differences = np.column_stack(
        [
            (a - b)[:, 0, 0].real,
            (a - b)[:, 1, 1].real,
            spread + delta.real,
            spread - delta.real,
            spread + delta.imag,
            spread - delta.imag,
        ]
    )
    return {
        "at_three": [round(float(c.real), 9), round(float(c.imag), 9)],
        "held_stops": len(rest),
        "max_probability_error": round(float(abs(differences).max()), 9),
        "max_position_error": round(
            float(np.max(np.linalg.norm(point[rest] - accepted[rest], axis=1))), 9
        ),
    }, accepted


def clock():
    # Separate uniform launch reference, with the same active contacts.
    record = visit_clock.simultaneous([5 / 7, 1 / 7, 1 / 7], 0.5)
    sigma, residual, _ = visit_clock.infer(record)
    measured = visit_clock.fit(sigma)
    rho = measured["gap_from_sector_averages"]
    assert residual < 1e-12 and abs(rho - log(3)) < 1e-12
    return pi / (2 * rho)


def match(stops, position, other):
    ref = [stops.index(n) for n in bounds.REF]
    held = [i for i in range(len(stops)) if i not in ref]
    first, second = position
    x = first - first[ref[0]]
    y = second - second[ref[-1]]
    a, b = x[ref].mean(axis=0), y[ref].mean(axis=0)
    left, _, right = np.linalg.svd((x[ref] - a).T @ (y[ref] - b))
    rot = left @ right
    shift = b - a @ rot
    err = x @ rot + shift - y
    dets = [np.linalg.det(points[ref[1:]] - points[ref[0]]) for points in position]
    assert np.linalg.det(rot) > 0.999999999 and min(abs(np.array(dets))) > 0.30
    dt = clock()
    vel = np.diff(position, axis=1) / dt
    view = np.linalg.norm(vel[0] @ rot - vel[1], axis=1)
    # Keep both origins, the original time calibration and the fitted
    # transformation fixed when opening the second launch.
    blind = (other[0] - first[ref[0]]) @ rot + shift - (other[1] - second[ref[-1]])
    blind_v = np.diff(blind, axis=0) / dt
    return {
        "shared_stops": list(bounds.REF),
        "withheld_stops": [stops[j] for j in held],
        "interval": round(dt, 10),
        "determinants": np.round(dets, 9).tolist(),
        "rotation_rows": rot.round(9).tolist(),
        "shift": shift.round(9).tolist(),
        "held_max": round(float(np.linalg.norm(err[held], axis=1).max()), 9),
        "velocities": vel.round(9).tolist(),
        "velocity_max": round(float(view.max()), 9),
        "second_launch_max": round(float(np.linalg.norm(blind, axis=1).max()), 9),
        "second_velocity_max": round(float(np.linalg.norm(blind_v, axis=1).max()), 9),
    }


def run():
    data = json.loads(FILE.read_bytes())
    assert data["copies_per_setting"] == ca.SAMPLES
    assert data["chart_sha256"] == digest(ca.reply_chart.META)
    out = {"manifest_sha256": data["manifest_sha256"], "tape_sha256": digest(FILE)}
    settings = 0
    for mode in ("pilot", "free"):
        section = data[mode]
        teams = []
        views = []
        blind = []
        for bank in (0, 1):
            report, k, x = filter_tests(mode, section, bank)
            if mode == "free":
                report["unknown"], check = test_launch(section, bank, k)
                blind.append(check)
            teams.append(report)
            views.append(x)
            settings += 3 * len(x) * (2 if mode == "free" else 1) + 2 * len(
                section["teams"][bank]["pairs"]
            )
        out[mode] = teams
        if mode == "free":
            out["matched"] = match(section["stops"], np.array(views), blind)
    # Only after formation of the measured scores compare with the
    # earlier pilot program. No positions of a released mark are read.
    planes = json.loads((HERE / "station_response.json").read_bytes())
    assert planes["manifest_sha256"] == data["manifest_sha256"]
    sharp = []
    for bank, t in enumerate(data["sharp"]["teams"]):
        fitted = ca.trained("sharp", bank, t["training"])
        # Sharp answers have zero width by preparation. Their measured
        # dark residual is a calibration check, preserved here.
        z = fitted[:, 0, 1] / fitted[:, 1, 1].real
        normalized = 1 / (1 + abs(z[:, None] - z) ** 2)
        actual = np.array(planes["teams"][bank]["plane"])
        sharp.append(
            {
                "maximum_pilot_error": round(float(abs(normalized - actual).max()), 10),
                "maximum_dark_residual": round(
                    float(abs(np.linalg.eigvalsh(fitted)[:, 0]).max()), 10
                ),
            }
        )
        settings += 3 * len(z)
    out["sharp"] = sharp
    out["setting_count"] = settings
    out["simultaneous_risk"] = (
        4 * settings * exp(-2 * ca.SAMPLES * (float(bounds.TOL) - 1e-9) ** 2)
    )
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
