"""Radar comparisons from signed pulse tapes. No gate coefficients enter the fit."""

import gzip
import hashlib
import json
from math import acosh, atan2, log, pi, sinh, sqrt

import numpy as np

from . import meeting_source, meetings, one_colour, sky_pulses
from .registration import HERE, digest

PIN = "858113cfb853d6a97a03bec50e80871845bb463f93c71c791a156143bfb10c29"
ANCHORS = [1, 3, 5]  # B,D,F with C central
CENTRE = 2


def read():
    raw = gzip.decompress(sky_pulses.FILE.read_bytes())
    assert hashlib.sha256(raw).hexdigest() == PIN
    r = json.loads(raw)
    assert r["contacts_sha256"] == digest(meeting_source.FILE)
    assert r["sightings_sha256"] == digest(meetings.RECEIPT)
    assert r["selection_sha256"] == digest(HERE / "one_colour.json")
    assert r["manifest_sha256"] == meeting_source.read()["manifest_sha256"]
    return r


def moments(trace, time, width):
    dt = time[1] - time[0]
    base, one, two = (
        -trace @ np.stack((time, time**2 / 2, time**3 / 3), axis=1) * dt
    ).T
    assert base.min() > 0
    mu = one / base
    sq = 3 * (two / base - mu**2 - 2 * width**2)
    assert sq.min() > -1e-8
    return base, mu, np.sqrt(np.maximum(sq, 0))


def tables(raw, trace):
    v = np.array(raw["time"])
    vals = moments(np.array(trace), v, raw["width"])
    n = len(raw["labels"])
    first, shift, dist = [np.full((n, n), np.nan) for _ in range(3)]
    for (i, j), m, u, d in zip(raw["pairs"], *vals, strict=True):
        first[i, j] = first[j, i] = m
        shift[i, j], shift[j, i] = u, -u
        dist[i, j] = dist[j, i] = d
    assert abs(np.diag(dist)).max() < 1e-4
    np.fill_diagonal(dist, 0)
    q = np.sqrt(first[CENTRE, CENTRE] / np.diag(first))
    return q, shift, dist


def infer(q, d):
    # Orient the three anchor vectors by Cholesky. The only off-diagonal
    # responses given to this operation touch B, D or F. C sets zero.
    inner = 1 - (q[:, None] * q[ANCHORS]) * np.cosh(d[:, ANCHORS])
    gram = inner[ANCHORS]
    a = np.linalg.cholesky(gram)
    x = np.linalg.solve(a, inner.T).T
    x[CENTRE] = 0
    return x, float(np.linalg.det(gram))


def analytic(time, width, q, p, d):
    # The entire withheld tape, including the sign and size at each lag.
    mu = log(q / p)

    def h(t):
        return np.exp(-t * t / (4 * width**2)) / (2 * sqrt(pi) * width)

    if d < 1e-7:
        t = time - mu
        return -t * h(t) / (2 * width**2 * q * p)
    return (h(time - mu + d) - h(time - mu - d)) / (2 * q * p * sinh(d))


def predict(x, y, time, width):
    q = sqrt(1 - x @ x)
    p = sqrt(1 - y @ y)
    d = acosh(max(1.0, (1 - x @ y) / (q * p)))
    return d, analytic(time, width, q, p, d)


def local_kinematics(team, x):
    # Fitted locations of the seven single-site gates, then only the six
    # exposure frequencies at counts 1 to 5. The private mixture is hidden.
    receipt = json.loads((HERE / "one_colour.json").read_bytes())
    _, records = meetings.read()
    table = one_colour.counts(records["fork"], "terminal")
    decoder = one_colour.readout(table, team)[0]
    out = []
    for row in receipt["examples"][9:15]:
        priors = (
            np.array(decoder @ np.r_[row["denominator"], row["inputs"][team]], float)
            / row["denominator"]
        )
        assert abs(sum(priors) - 1) < 1e-11 and min(priors) >= 0
        out.append([priors @ table[at] @ x[:7] / 64 for at in [5, 7]])
    return np.array(out)


def check(raw, tape, team):
    q, shift, d = tables(raw, tape["trace"])
    t = np.array(raw["time"])
    gram = 1 - (q[ANCHORS, None] * q[ANCHORS]) * np.cosh(d[np.ix_(ANCHORS, ANCHORS)])
    margin = float(np.linalg.eigvalsh(gram)[0])
    measured = 2 * d[CENTRE, [0, 1, 7]]
    forecast = 2 * np.arccosh(1 / q[[0, 1, 7]])
    test = {
        "bearings": tape["bearings"],
        "anchor_least_eigenvalue": margin,
        "max_central_echo_error": float(abs(forecast - measured).max()),
    }
    if margin <= 0:
        return {**test, "positions": None}, None, q, d
    x, det = infer(q, d)
    centre = raw["labels"][CENTRE]
    assert centre == "C"
    after = local_kinematics(team, x)
    check = np.vstack([after[0, 0], after[:, 1]])
    # The pulse reconstruction is independent of the early six sightings.
    # The latter forecast all seven new comparisons with receiver G.
    motion_error = float(np.max(np.linalg.norm(check - x[8:], axis=1)))
    residuals = []
    for (i, j), y in zip(raw["pairs"], tape["trace"], strict=True):
        if i == j or i in ANCHORS or j in ANCHORS:
            continue
        a = check[i - 8] if i >= 8 else x[i]
        b = x[j]
        gap, tr = predict(a, b, t, raw["width"])
        residuals.append((i, j, abs(gap - d[i, j]), float(abs(tr - y).max())))
    shift_error = np.nanmax(abs(shift - np.log(q[:, None] / q)))
    return (
        {
            **test,
            "anchor_gram_det": det,
            "max_shift_error": float(shift_error),
            "max_held_distance_error": float(max(e[2] for e in residuals)),
            "max_held_pulse_error": float(max(e[3] for e in residuals)),
            "held_pairs": len(residuals),
            "motion_error": motion_error,
        },
        x,
        q,
        d,
    )


def run():
    raw = read()
    results = []
    stations = []
    for group in raw["receivers"]:
        rows = []
        for tape in group["tapes"]:
            row, x, q, d = check(raw, tape, group["team"])
            rows.append(row)
        stations.append((x, q, d))
        results.append({"team": group["team"], "errors": rows})
    x, q, d = stations[0]
    y = stations[1][0]
    fit = one_colour.geometry(meeting_source.read())[0] * one_colour.SCALE / 2
    rotation = np.linalg.solve(x[ANCHORS], fit[ANCHORS])
    frame_error = abs(rotation @ rotation.T - np.eye(3)).max()
    positions = x @ rotation
    agreement = np.linalg.norm(y - x, axis=1).max()
    held = np.linalg.norm(positions[:7] - fit, axis=1).max()
    velocity = (positions[9:] - positions[8]) / 2
    assert np.linalg.matrix_rank(velocity, tol=1e-7) == 3
    angle = atan2(np.linalg.norm(np.cross(x[0], x[7])), x[0] @ x[7])
    aa = x[[0, 1, 2, 3]] - x[CENTRE]
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "unpacked_sha256": PIN,
        "teams": results,
        "alignment_error": float(frame_error),
        "max_position_error": float(held),
        "max_team_gap": float(agreement),
        "coplanar_min_singular": float(np.linalg.svd(aa, compute_uv=False)[-1]),
        "AC_A_angle": angle,
        "clock_range": [
            [key, float(q[k]), float(2 * d[CENTRE, k]), float(np.linalg.norm(x[k]))]
            for k, key in enumerate(raw["labels"][:8])
        ],
        "mean_velocity_per_write": velocity.tolist(),
        "reference_inputs": "C as origin and the three independent directions B,D,F",
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
