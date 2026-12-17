"""Recover a candidate light cone from labelled cut changes, without port geometry.

The input is twelve binary channels per preparation. The archived pulse
comparison is opened only after reconstructing the cone and all settings.
"""

import json
from itertools import combinations
from math import acosh, exp, sqrt

import numpy as np

from .registration import HERE, digest

FILE = HERE / "cut_channels.json"
FRAMES = {"ACE": "BDF", "BD": "BDG"}
NINE = {"ACE": [0, 2, 3, 4, 5, 6, 8, 10, 11], "BD": [0, 2, 3, 5, 6, 8, 9, 10, 11]}
EPS = 6.1e-8
SUBSETS = np.array(list(combinations(range(12), 9)))
I, J = np.triu_indices(3)


def design(d):
    """k=(1,d) in a basis of four changes of the preparation."""
    return np.c_[2 * d, d[:, I] * d[:, J] * (1 + (I != J))]


def light_cone(d):
    """Exactly nine directions, normalized by the first diagonal charge."""
    assert d.shape == (9, 3)
    a = design(d)
    u = np.linalg.solve(a, np.ones(9))
    q = np.zeros((4, 4))
    q[0, 0] = -1
    q[1:, 0] = q[0, 1:] = u[:3]
    q[I + 1, J + 1] = q[J + 1, I + 1] = u[3:]
    if (np.linalg.eigvalsh(q) < 0).sum() != 1:
        raise ValueError("The inferred form must have Lorentz signature")
    return q


def charges(q, d):
    k = np.c_[np.ones(len(d)), d]
    return ((k @ q) * k).sum(axis=1)


def certify(d, q):
    """A posteriori norm bound. The first diagonal entry is fixed."""
    delta = sqrt(3) * EPS
    r = np.linalg.norm(d, axis=1).max()
    # All nine rows move, including the doubled off diagonals.
    row = delta * sqrt(4 + 2 * (2 * r + delta) ** 2)
    sigma = np.linalg.svd(design(d), compute_uv=False)[-1]
    lower = sigma - 3 * row
    assert lower > 0
    k = np.c_[np.ones(9), d]
    residual = delta * (
        2 * np.linalg.norm((k @ q)[:, 1:], axis=1).max()
        + np.linalg.norm(q[1:, 1:], 2) * delta
    )
    dq = sqrt(2) * 3 * residual / lower
    inv = np.linalg.norm(np.linalg.inv(q), 2)
    assert dq * inv < 1
    return {
        "design_min": float(sigma),
        "design_lower": float(lower),
        "inverse_metric_error": float(dq),
        "metric_error": float(inv**2 * dq / (1 - inv * dq)),
    }


def read(labels, team, counts, n):
    f = np.array(counts) / (n // 2)
    assert np.max(abs(f[labels.index("C")] - 1)) < EPS
    # A fractional change of the central delay gives 1 in each channel.
    # The other three columns are measured differences against this setting.
    d = f[[labels.index(label) for label in FRAMES[team]]].T - 1
    used = NINE[team]
    spare = sorted(set(range(12)) - set(used))
    q = light_cone(d[used])
    g = np.linalg.inv(q)
    assert g[0, 0] < 0
    bounds = certify(d[used], q)
    # The two teams employ different axes. Project on the central rest space.
    unit = g / (-g[0, 0])
    metric = unit[1:, 1:] + np.outer(unit[0, 1:], unit[0, 1:])
    basis = np.linalg.cholesky(metric)
    a = np.c_[np.ones(9), d[used]]
    coords = np.linalg.lstsq(a, f[:, used].T, rcond=None)[0].T
    prediction = coords @ np.c_[np.ones(3), d[spare]].T
    # At fixed mean delay, the central rest projections define the positions.
    spatial = coords[:, 1:] @ basis
    coeff = np.linalg.svd(a, compute_uv=False)[-1]
    ec = (
        3
        * (EPS + sqrt(3) * EPS * np.linalg.norm(coords[:, 1:], axis=1).max())
        / (coeff - 3 * sqrt(3) * EPS)
    )
    e = bounds["metric_error"]
    error = np.max(np.linalg.norm(coords, axis=1))
    ds = e * error**2 + (np.linalg.norm(g, 2) + e) * ec * (2 * error + ec)
    assert np.max(abs(coords[:, 0] - 1)) < ec
    # Predict every signed pulse from the inferred inner products.
    inner = -(coords @ g @ coords.T)
    assert min(np.diag(inner)) > ds
    across = np.linalg.svd(design(d)[SUBSETS], compute_uv=False)[:, -1]
    return {
        "design": FRAMES[team],
        "directions": used,
        "stable_nines": int((across > 0.001).sum()),
        "smallest_stable": float(min(across[across > 0.001])),
        "largest_deficient": float(max(across[across <= 0.001])),
        **bounds,
        "coordinate_error": float(ec),
        "pair_inner_error": float(ds),
        "spare_null_error": float(max(abs(charges(q, d[spare])))),
        "changed_spare_error": float(min(abs(charges(q, 1.05 * d[spare])))),
        "spare_delay_error": float(abs(prediction - f[:, spare]).max()),
        "time_cross": float(abs(g[0, 1:]).max()),
        "signature": np.linalg.eigvalsh(g).tolist(),
        "metric": g.tolist(),
        "locations": spatial.tolist(),
        "response_singular": np.linalg.svd(
            (spatial[9:] - spatial[8]) / 2, compute_uv=False
        ).tolist(),
    }, inner


def pulse_check(s, inner):
    from .inside_sky import analytic

    time = np.array(s["time"])
    rate = np.sqrt(np.diag(inner))
    trace = []
    for i, j in s["pairs"]:
        d = acosh(max(1, inner[i, j] / (rate[i] * rate[j]))) if i != j else 0
        trace.append(analytic(time, s["width"], rate[i], rate[j], d))
    return np.array(trace)


def make():
    raw = json.loads(FILE.read_bytes())
    n = raw["trials"]
    assert n == 2**54
    teams = {}
    matrices = {}
    for team in FRAMES:
        teams[team], matrices[team] = read(raw["labels"], team, raw["passed"][team], n)
    from . import inside_sky

    old = inside_sky.read()
    for key in [
        "manifest_sha256",
        "contacts_sha256",
        "sightings_sha256",
        "selection_sha256",
        "labels",
    ]:
        assert raw[key] == old[key]
    for rec in old["receivers"]:
        team = rec["team"]
        predict = pulse_check(old, matrices[team])
        teams[team]["pulse_errors"] = {
            str(t["bearings"]): float(abs(predict - np.array(t["trace"])).max())
            for t in rec["tapes"]
        }
    # The only station matches used to relate the charts are C and B,D,F.
    x, y = [np.array(r["locations"]) for r in teams.values()]

    def frame(z):
        return z - z[2]

    x, y = frame(x), frame(y)
    common = [1, 3, 5]
    u, _, vt = np.linalg.svd(y[common].T @ x[common])
    rot = u @ vt
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "pass_sha256": digest(FILE),
        "pulse_sha256": inside_sky.PIN,
        "labels": raw["labels"],
        "teams": teams,
        "simultaneous_tail": 720 * exp(-n * (EPS - 1e-12) ** 2 / 2),
        "BD_to_ACE": rot.tolist(),
        "position_gap": float(np.linalg.norm(y @ rot - x, axis=1).max()),
        "velocity_gap_per_write": float(
            np.linalg.norm((y[9:] - y[8]) @ rot - (x[9:] - x[8]), axis=1).max() / 2
        ),
        "inner_gap": float(abs(matrices["ACE"] - matrices["BD"]).max()),
        "pulse_values_per_team": len(old["time"]) * len(old["pairs"]),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
