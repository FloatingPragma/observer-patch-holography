"""Score the frozen predictions against later signs and unbooked arrivals."""

import json
from math import exp

import numpy as np

from .port_prediction import ANGLE, EPS, GRAM, M, signed
from .registration import HERE, digest


def to_array(rows, key):
    return np.asarray([x[key] for x in rows.values()])


def measure(team, tape, free):
    rows = team["paths"]
    pos = np.array(team["stations"])
    w = to_array(rows, "contributions").reshape(-1, 5)
    e = to_array(rows, "error").reshape(-1, 5)
    g = np.repeat(to_array(rows, "gain"), 4)
    assert tape["order"] == [l + str(i) for l in rows for i in range(4)]
    gains = g[:, None] * g
    z = np.triu_indices(len(g))
    d = pos[:5, None] - pos
    sq = np.sum(d * d, axis=-1)
    anchor = np.array([tape["anchors"][key] for key in tape["order"]], dtype=float)
    read = signed(anchor) * 54 / g[:, None]
    err_a = abs(read - w @ sq)
    bound_a = e @ sq + (54 + abs(read)) * EPS / (g[:, None] - EPS)
    assert np.all(err_a < bound_a)
    observed = 162 * signed(tape["pairs"]) / gains[z]
    error = abs(observed - (w @ sq[:, :5] @ w.T)[z])
    term = e @ sq[:, :5] @ (abs(w) + e / 2).T
    gp = EPS * (g[:, None] + g + EPS)
    bound = (term + term.T)[z] + (162 * EPS + abs(observed) * gp[z]) / (gains - gp)[z]
    assert np.all(error < bound)
    diagonal = z[0] == z[1]
    self_read = observed[diagonal].reshape(-1, 4)
    cell = pos[:5] @ np.linalg.cholesky(GRAM).T
    h = np.arange(len(g)).reshape(-1, 4)[:, 1:3].ravel()
    assert list(tape["middle"]) == [tape["order"][i] for i in h]
    sky = signed(list(tape["middle"].values())) * ANGLE / g[h, None]
    err_s = abs(sky - w[h] @ cell)
    b_s = e[h] @ abs(cell) + (ANGLE + abs(sky)) * EPS / (g[h, None] - EPS)
    assert np.all(err_s < b_s)
    record = np.array([free[name] for name in rows], dtype=float) / 2**66
    gap = abs(to_array(rows, "free") - record).max(axis=(1, 2, 3))
    assert np.all(gap < to_array(rows, "free_error") + EPS / 2)
    assert np.max(abs(record.sum(axis=-1) - 1)) < 9 * EPS / 2
    y = record[:, :, :4] @ pos
    actual = abs(y - to_array(rows, "charge_centre"))
    direct = EPS / 2 * np.linalg.norm(pos, axis=1).sum()
    radius = to_array(rows, "free_error") * np.linalg.norm(pos, axis=1).sum()
    assert np.all(np.linalg.norm(actual, axis=-1) < (direct + radius)[:, None, None])
    bend = rows["bend"]
    z0 = np.array(bend["positions"])
    speed = np.linalg.norm(np.array(bend["velocity"]), axis=1)
    return {
        "range_max_error": err_a.max(),
        "range_budget": bound_a.max(),
        "pair_max_error": error.max(),
        "pair_budget": bound.max(),
        "direction_max_error": err_s.max(),
        "direction_budget": b_s.max(),
        "free_max_error": gap.max(),
        "free_budget": max(to_array(rows, "free_error")) + EPS / 2,
        "self": dict(zip(rows, self_read.tolist(), strict=True)),
        "max_position_bound": to_array(rows, "position_error").max(),
        "max_velocity_bound": to_array(rows, "velocity_error").max(),
        "max_charge_centre_error": np.linalg.norm(actual, axis=-1).max(),
        "max_charge_centre_bound": radius.max() + direct,
        "bend_lengths": np.linalg.norm(np.diff(z0, axis=0), axis=1).tolist(),
        "bend_speeds": speed.tolist(),
        "bend_velocity_least": np.linalg.svd(
            np.array(bend["velocity"]), compute_uv=False
        )[-1],
        "bend_charge_steps_least": np.linalg.svd(
            np.diff(y[list(rows).index("bend"), 0], axis=0), compute_uv=False
        )[-1],
    }


def register(a, b):
    x, y = [np.array(r["stations"]) for r in (a, b)]
    q = np.linalg.solve(y[1:4] - y[0], x[1:4] - x[0])
    shift = x[0] - y[0] @ q
    assert abs(q @ q.T - np.eye(3)).max() < 1e-12
    assert abs(y @ q + shift - x).max() < 1e-12
    report = {"matrix": q.tolist(), "shift": shift.tolist()}
    for k in ("positions", "velocity", "charge_centre", "charge_velocity"):
        r, t = [to_array(h["paths"], k) for h in (a, b)]
        report[k] = np.linalg.norm(
            r - t @ q - (0 if "velocity" in k else shift), axis=-1
        ).max()
    return report


def make():
    path = HERE / "port_prediction.json"
    tape = HERE / "port_checks.json"
    f, c = [json.loads(k.read_bytes()) for k in (path, tape)]
    assert (
        digest(path) == c["prediction_sha256"]
        and f["manifest_sha256"] == c["manifest_sha256"]
    )
    assert (
        c["order"] == M and c["stops"] == [0, 1, 2, 3, 6, 13] and c["attempts"] == 2**66
    )
    stats = {
        name: measure(team, c["teams"][name], c["free"])
        for name, team in f["teams"].items()
    }
    return {
        "manifest_sha256": c["manifest_sha256"],
        "prediction_sha256": digest(path),
        "answers_sha256": digest(tape),
        "sampling_bound": 2 * 8500 * exp(-(2**65) * (EPS - 2e-12) ** 2),
        "teams": stats,
        "registration": register(f["teams"]["P"], f["teams"]["T"]),
        "W_after_one": {
            n: c["free"][n][0][1][M.index("W")] / 2**66 for n in ("plus", "minus")
        },
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
