"""Recover motion with a single quiet bit. Verify against unused instruments."""

import json
from math import exp, sqrt

import numpy as np

from . import beacon_reading as b
from .registration import HERE, digest

TRACKS = HERE / "beacon_tracks.json"
CHECKS = HERE / "beacon_checks.json"
WORDS = 9
N = 2**36
ERR = 0.000020
COLOUR = 1e-5


def occupancy(quiet):
    # Conservation. No prediction, pulse strength, site name or clipping.
    p = np.array(quiet) / N
    assert p.shape == (b.STOPS + 1,) and p[0] == 1
    w = np.eye(4)[0]
    out = [w.copy()]
    for k, j in enumerate(-np.diff(p)):
        w[0] -= j
        w[1 + k % 3] += j
        out.append(w.copy())
    return np.array(out)


def route(bits, at_home):
    # Each reader knows only one of the two strings. If neither end
    # held the lower before this visit, the answer must be negative.
    out = [0]
    for k, x in enumerate(bits):
        assert x in "01"
        edge = 1 + k % 3
        if out[-1] in (0, edge):
            out.append(0 if (x == "1") == at_home else edge)
        else:
            assert x == "0"
            out.append(out[-1])
    return out


def align(x, y):
    # Align all three measured arm vectors. Reflections are allowed.
    u, _, v = np.linalg.svd((x[1:] - x[0]).T @ (y[1:] - y[0]))
    q = u @ v
    assert abs(q.T @ q - np.eye(3)).max() < 1e-12
    return q, y[0] - x[0] @ q


def largest(a):
    return float(np.linalg.norm(a, axis=1).max())


def velocity(loc, tau):
    return np.diff(loc, axis=0) / tau[: len(loc) - 1, None]


def frame(s):
    return np.array(s["positions"]), np.tile(
        [s["clock"][l]["interval"] for l in b.M[1:]], 5
    )


def direct(s, data):
    # Independent question at the receiving colour filter. Keep null
    # trials as fair signs to remove arrival bias in the two gains.
    assert data["colour_trials"] == 2**40 and len(data["direct"]) == 12
    worst = 0
    for (i, j), (stop, a, c) in data["direct"].items():
        assert 1 <= stop <= 5
        ref, r = np.array([a, c]) / 2**39 - 1
        assert ref > 0.124 and abs(r / ref) < 0.34
        d = 2.25 - 3.75 * r / ref
        difference = abs(d - s["squares"][b.M.index(i)][b.M.index(j)])
        assert difference < b.SQUARE + 3.75 * COLOUR * (1 + abs(r / ref)) / (
            ref - COLOUR
        )
        worst = max(worst, difference)
    return worst


def motion(s, p, observed):
    x, tau = frame(s)
    pos = p @ x
    v = velocity(pos, tau)
    z = np.array(s["unprobed"])
    assert abs(observed - z).max() < b.STOPS * 6e-5 + ERR
    assert abs(observed - p).max() < 11 * ERR
    # Only the three first changes use a fresh edge with no previous exit.
    alpha = np.linalg.norm(np.diff(pos[:4], axis=0), axis=1)
    legs = -np.diff(p[:4, 0])
    assert legs.min() - 2 * ERR > 0.124
    assert sqrt(0.102) * 0.124 > 0.0395
    assert np.linalg.svd(np.diff(pos[:4], axis=0), compute_uv=False)[-1] > 0.059
    return {
        "frequencies": p.tolist(),
        "positions": pos.tolist(),
        "velocities": v.tolist(),
        "first_lengths": alpha.tolist(),
        "least_step_singular": np.linalg.svd(
            np.diff(pos[:4], axis=0), compute_uv=False
        )[-1],
        "max_site_error": abs(observed - p).max(),
        "max_prediction_error": abs(observed - z).max(),
        "max_quiet_prediction_error": abs(p[:, 0] - z[:, 0]).max(),
        "max_interval_error": max(
            max(abs(v["interval"] - u) for u in v["interval_bounds"])
            for v in s["clock"].values()
        ),
    }


def monitored(archive, raw, surveys, q, shift):
    assert raw["monitored_visits"] == WORDS
    x, a = frame(surveys["H"])
    y, c = frame(surveys["R"])
    decoder = [
        {k[1][j]: b.M.index(l) for l, k in archive["profiles"].items()}
        for j in range(2)
    ]
    assert all(len(row) == 4 for row in decoder)
    histogram = np.zeros((WORDS + 1, 4), dtype=np.int64)
    assert sum(row[-1] for row in raw["journal"]) == N
    witnesses = []
    max_dp, max_dv = 0, 0
    for home, peer, h, r, count in raw["journal"]:
        assert len(home) == len(peer) == WORDS and count > 0
        l = route(home, True)
        m = route(peer, False)
        assert l == m and l[-1] == decoder[0][h] == decoder[1][r]
        for j, k in enumerate(l):
            histogram[j, k] += count
        dp = largest(y[m] @ q + shift - x[l])
        dv = largest(velocity(y[m], c) @ q - velocity(x[l], a))
        max_dp, max_dv = max(max_dp, dp), max(max_dv, dv)
        if len(set(l)) == 4:
            witnesses.append(
                {
                    "P_word": home,
                    "peer_word": peer,
                    "end_H_R": [h, r],
                    "path": "".join(b.M[k] for k in l),
                    "count": count,
                    "from_P": x[l].tolist(),
                    "from_peers": y[m].tolist(),
                    "velocities_P": velocity(x[l], a).tolist(),
                    "velocities_peers": velocity(y[m], c).tolist(),
                }
            )
    assert witnesses
    z = histogram / N
    error = max(
        abs(z - np.array(s["monitored"])[: WORDS + 1]).max() for s in surveys.values()
    )
    assert error < ERR + WORDS * b.EPS
    return {
        "prefix_frequencies": z.tolist(),
        "max_prediction_error": error,
        "max_position_difference": max_dp,
        "max_velocity_difference": max_dv,
        "spanning": witnesses,
    }


def make():
    raw = json.loads(TRACKS.read_bytes())
    ref = json.loads(b.RAW.read_bytes())
    checks = json.loads(CHECKS.read_bytes())
    plan = json.loads(b.PLAN.read_bytes())
    for k in ("manifest_sha256", "registration_sha256", "names", "receivers"):
        assert raw[k] == ref[k] == checks[k]
    assert checks["forecast_sha256"] == raw["forecast_sha256"] == digest(b.PLAN)
    assert checks["track_sha256"] == digest(TRACKS) and plan[
        "calibration_sha256"
    ] == digest(b.RAW)
    assert raw["trials"] == checks["trials"] == N and checks["order"] == b.M
    s = plan["forecasts"]
    observed = np.array(checks["locations"]) / N
    assert observed.shape == (b.STOPS + 1, 4) and (observed.sum(axis=1) == 1).all()
    reports = {}
    for l in b.READERS:
        reports[l] = motion(s[l], occupancy(raw["quiet"][l]), observed)
        reports[l]["max_colour_error"] = direct(s[l], checks)
    q, shift = align(np.array(s["R"]["positions"]), np.array(s["H"]["positions"]))
    errs = {}
    for label, off in (("positions", shift), ("velocities", 0)):
        errs[label] = largest(
            np.array(reports["R"][label]) @ q + off - reports["H"][label]
        )
    histories = monitored(ref, raw, s, q, shift)
    watched = np.array(histories["prefix_frequencies"])
    assert abs(observed[:4] - watched[:4]).max() < 2 * ERR
    assert observed[4, 0] + 0.064 < watched[4, 0]
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "tracks_sha256": digest(TRACKS),
        "checks_sha256": digest(CHECKS),
        "forecasts_sha256": digest(b.PLAN),
        "R_to_H": {
            "matrix": q.tolist(),
            "translation": shift.tolist(),
            "maximum_discrepancies": errs,
        },
        "unprobed": reports,
        "monitored": histories,
        "quiet_P_at_four": [observed[4, 0], watched[4, 0]],
        "frequency_risk": 2 * (32 + 64 + 40) * exp(-2 * N * (ERR - 1e-10) ** 2),
        "colour_risk": 48 * exp(-(2**39) * (COLOUR - 1e-10) ** 2),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
