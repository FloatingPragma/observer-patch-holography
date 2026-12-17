"""Predict intermediate angular, pair and free-charge readings.

Read two signed endpoint records with the independent P and T surveys.
This module never reads the preparation, the generator or the answer file.
"""

import json
from itertools import combinations
from math import sqrt

import numpy as np

from .registration import HERE, digest

M = "PKVWXHYZT"
EPS = 1.1e-9
GRAM = (1 + 1 / sqrt(5)) * np.eye(3) - 1 / sqrt(5)
ANGLE = 7.5 + 2 * sqrt(3)
SCALE = np.array([ANGLE] * 3 + [54.0])


def signed(n):
    return np.asarray(n, dtype=float) / 2**65 - 1


def frame(survey, axis):
    origin = survey["origin"]
    assert len(set(axis)) == 3
    slots = [survey["links"][origin + a][0] for a in axis if a != "*"]
    if "*" in axis:
        (free,) = set(range(3)) - set(slots)
        slots.append(free)
    assert sorted(slots) == [0, 1, 2]
    words = np.array(survey["words"])[:, slots]
    assert not words[M.index(origin)].any()
    assert abs(GRAM - np.array(survey["cells"][origin]["gram"])).max() < 0.00012
    # Use the exact calibrated cell Gram in the axes ordered by the
    # measured port matching. No orientation of the three axes is fixed.
    root = np.linalg.cholesky(GRAM)
    positions = words @ root
    d = positions[:, None] - positions
    squares = np.sum(d * d, axis=-1)
    assert abs(squares - np.array(survey["squares"])).max() < 0.0014
    response = np.vstack([np.ones(5), GRAM @ words[:5].T, squares[M.index(origin), :5]])
    return positions, squares, root, np.linalg.inv(response)


def path(a, b):
    # Signed changes at PK, PV, PW and VX. The Xi arm meets V once.
    p, k, v, _, _ = np.eye(5)
    first = a + (b[1] - a[1]) * (k - p)
    second = first + (b[2] + b[4] - a[2] - a[4]) * (v - p)
    return np.stack([a, first, second, b])


def interpolate(record, inv):
    raw = signed(record)
    assert len(raw) == 10
    gain = raw[0]
    assert gain > 0.038
    factors = np.r_[1.0, SCALE, SCALE]
    coeff = raw[[0, 2, 3, 4, 5, 6, 7, 8, 9]] * factors
    bases = []
    for d in np.eye(9):
        bases.append(path(inv @ d[:5], inv @ d[[0, 5, 6, 7, 8]]))
    linear = np.array(bases).transpose(1, 2, 0)
    weights = linear @ coeff / gain
    radius = EPS * ((abs(linear) @ factors) + abs(weights)) / (gain - EPS)
    assert np.max(abs(weights.sum(axis=1) - 1)) < 1e-12
    return gain, weights, radius


def effects(standards):
    y = (signed(standards) + 1) / 2
    assert y.shape == (36, 6, 9)
    h = np.zeros((6, 9, 6, 6), complex)
    for i in range(6):
        h[:, :, i, i] = y[i]
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        m = (y[i] + y[j]) / 2
        h[:, :, i, j] = (y[6 + 2 * k] - m) - 1j * (y[7 + 2 * k] - m)
        h[:, :, j, i] = h[:, :, i, j].conj()
    assert np.max(abs(h.sum(axis=1) - np.eye(6))) < 2e-8
    return h


def free(record, base, effect):
    # Use a linear combination of calibrated response columns. Its
    # coefficients predict new detector counts by polarization.
    c = np.linalg.solve(base, signed(record))
    least = np.linalg.svd(base, compute_uv=False)[-1]
    assert least > 0.00034 + 10 * EPS
    radius = EPS * (sqrt(10) + 10) / least
    assert abs(np.linalg.norm(c) - 1) <= radius
    u = c[:5] + 1j * c[5:]
    y = np.stack([np.r_[u, phase] / sqrt(2) for phase in (1, -1)])
    pred = np.einsum("pi,tsij,pj->pts", y.conj(), effect, y).real
    err = (2 + radius) * radius / sqrt(2) + 12 * EPS * (1 + radius) ** 2
    return pred, err


def visits(survey):
    clock = [survey["clock"]["P" + j] for j in "KVW"]
    return np.array([x["interval"] for x in clock]), np.array(
        [x["bounds"] for x in clock]
    )


def forecast(survey, ends, phase):
    pos, d, root, inv = frame(survey, ends["axes"])
    t, bounds = visits(survey)
    base = signed(phase["basis"]).T
    effect = effects(phase["free_standards"])
    answer = {}
    for name, extra in phase["extra"].items():
        if len(extra) == 10:
            record = extra
        else:
            r = ends["records"][name]
            record = [r["idle"], *extra, *r["endpoints"][0], *r["endpoints"][1]]
        gain, w, err = interpolate(record, inv)
        x = w @ pos[:5]
        v = np.diff(x, axis=0) / t[:, None]
        radius = np.linalg.norm(err @ abs(pos[:5]), axis=1)
        verr = (
            radius[1:]
            + radius[:-1]
            + np.linalg.norm(v, axis=1) * np.max(abs(bounds - t[:, None]), axis=1)
        ) / bounds[:, 0]
        pred, fee = free(record, base, effect)
        centre = pred[:, :4] @ pos
        answer[name] = {
            "gain": gain,
            "contributions": w.tolist(),
            "error": err.tolist(),
            "positions": x.tolist(),
            "position_error": radius.tolist(),
            "velocity": v.tolist(),
            "velocity_error": verr.tolist(),
            "directional": (x @ root.T).tolist(),
            "anchors": (w @ d[:5]).tolist(),
            "free": pred.tolist(),
            "free_error": fee,
            "charge_centre": centre.tolist(),
            "charge_velocity": (np.diff(centre, axis=1) / t[None, :, None]).tolist(),
        }
    return {
        "stations": pos.tolist(),
        "clock": t.tolist(),
        "bounds": bounds.tolist(),
        "least_gain": np.linalg.svd(base, compute_uv=False)[-1],
        "paths": answer,
    }


def make():
    files = [
        HERE / (a + ".json") for a in ("compass_forecast", "port_ends", "port_phase")
    ]
    plan, ends, phase = [json.loads(x.read_bytes()) for x in files]
    assert digest(files[0]) == ends["forecast_sha256"] == phase["forecast_sha256"]
    for key in (
        "manifest_sha256",
        "attempts",
        "contacts",
        "prepare_sha256",
        "order",
        "registration_sha256",
    ):
        assert ends[key] == phase[key]
    assert ends["order"] == plan["order"] == M and ends["attempts"] == 2**66
    assert ends["contacts"][:3] == [["PK"], ["PV"], ["PW", "VX"]]
    assert phase["stops"] == [0, 1, 2, 3, 6, 13]
    return {
        "manifest_sha256": ends["manifest_sha256"],
        "inputs": {x.name: digest(x) for x in files},
        "teams": {
            l: forecast(plan["surveys"][l], ends["teams"][l], phase["teams"][l])
            for l in "PT"
        },
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
