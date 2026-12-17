"""Fit a local contact recurrence and forecast hidden Level 202 receiver histories."""

import argparse
import json
from hashlib import sha256
from math import log, sqrt

import numpy as np

from .bank import FILE, HOLD, ROOT, TRAIN, stencils

RESULT = ROOT / "result.json"


def fmt(x):
    return round(float(x), 10)


def contrasts(row, shots, arm):
    data = np.array(row["differences"][arm])
    n = len(row["stations"])
    values = (data[:, 0] - 1j * data[:, 1]) * sqrt(n) / (2 * shots)
    return {
        (t, x): values[i, k]
        for i, t in enumerate(row["steps"])
        for k, x in enumerate(row["columns"])
    }


def fit(data, delta):
    row = data["guides"][0]
    assert row["name"] == "L202-1" and row["stations"][3] == 1597151118
    assert (3, 0, 1) in list(stencils(row["order"]))
    w = contrasts(row, data["shots"], 0)
    X = np.array([(w[t, 2] + w[t - 1, 4], w[t - 1, 3]) for t in TRAIN[1:]])
    y = np.array([w[t, 3] for t in TRAIN[1:]])
    c, _, _, s = np.linalg.lstsq(X, y, rcond=None)
    bound = 4 * sqrt(len(y)) * delta * sqrt(14) / s[-1] + 1e-10
    assert np.linalg.norm(c - [0.5 + 0.5j, -1j]) < bound
    return (
        c,
        bound,
        {
            "b": [fmt(c[0].real), fmt(c[0].imag)],
            "memory": [fmt(c[1].real), fmt(c[1].imag)],
            "singular_min": fmt(s[-1]),
            "joint_radius": fmt(bound),
        },
    )


def forecast(row, w, coeff, radius, delta):
    """Hide whole sites, including earlier targets in the same panel."""
    targets = [(t, x) for t in HOLD[1:] for x, _, _ in stencils(row["order"])]
    delays = {x: (a, b) for x, a, b in stencils(row["order"])}
    ids = {point: i for i, point in enumerate(targets)}
    observed = {key: z for key, z in w.items() if key not in ids}

    def solve(wrong):
        M = np.eye(len(ids), dtype=complex)
        y = np.zeros(len(ids), complex)
        for (t, x), i in ids.items():
            a, b = delays[x]
            if wrong:
                a = b = 1
            for point, d in [
                ((t - a, x - 1), coeff[0]),
                ((t - b, x + 1), coeff[0]),
                ((t - 1, x), coeff[1]),
            ]:
                if point in ids:
                    M[i, ids[point]] -= d
                else:
                    y[i] += d * observed[point]
        inverse = np.linalg.inv(M)
        assert abs(M @ inverse - np.eye(len(y))).max() < 1e-10
        return inverse @ y, np.sum(abs(inverse), axis=1)

    predicted, amp = solve(False)
    wrong, amp0 = solve(True)
    truth = np.array([w[key] for key in targets])
    eps = delta * sqrt(2 * len(row["stations"]))
    tolerance = 4 * eps + radius * sqrt(5) * (1 + eps) + 1e-9
    err = abs(predicted - truth)
    bound = amp * tolerance
    assert (err <= bound).all()
    return {
        "cases": len(ids),
        "max_error": fmt(err.max()),
        "max_allowance": fmt(bound.max()),
        "max_fraction": fmt(max(err / bound)),
        "both_neighbors_late_misses": int(
            np.sum(abs(wrong - truth) > amp0 * tolerance)
        ),
        "predicted_terminal_contrast": {
            key: [fmt(h.real), fmt(h.imag)]
            for key, h in [(str(x), predicted[ids[HOLD[-1], x]]) for x in delays]
        },
    }


def waves(sharp):
    result = {}
    for n in [7, 14, 21]:
        rows = [r for r in sharp if r[3] == n]
        j = (n - 1) // 2
        p = np.pi * (0.5 - j / n)
        h = 4 * np.arcsin(np.sin(p) / sqrt(2))
        k = np.pi * np.arange(n) / n
        w = np.arcsin(np.sin(k) ** 2)
        w = np.where(k > np.pi / 2, np.pi - w, w)
        separation = abs(w[:, None] - w[None, :] - h)
        assert np.argwhere(separation < 1e-7).tolist() == [[n - j, j]]
        assert len(rows) == 16 and all(abs(r[4] - h) < 1e-7 for r in rows)
        assert 0 < sqrt(2) * p - h / 2 < sqrt(2) * p**3 / 6
        result[str(n)] = {
            "pair": [j, n - j],
            "detuning": fmt(p),
            "beat": fmt(h),
            "nearest_other_beat_distance": fmt(np.sort(separation.ravel())[1]),
            "speed": fmt(h / (2 * p)),
            "sharp_panels": len(rows),
        }
    return result


def analyze():
    raw = FILE.read_bytes()
    data = json.loads(raw)
    bins = 2 * sum(np.asarray(row["differences"]).size for row in data["guides"])
    delta = sqrt(log(2 * bins / 0.001) / (2 * data["shots"])) + 1e-10
    coeff, radius, cal = fit(data, delta)
    panels = []
    for row in data["guides"]:
        for arm in range(2):
            w = contrasts(row, data["shots"], arm)
            report = forecast(row, w, coeff, radius, delta)
            panels.append(
                {
                    "guide": row["name"],
                    "end": arm,
                    "held_stations": [
                        row["stations"][x] for x, _, _ in stencils(row["order"])
                    ],
                    **report,
                }
            )
    return {
        "bank_sha256": sha256(raw).hexdigest(),
        "manifest_sha256": data["manifest_sha256"],
        "scalar_bins": bins,
        "epsilon": fmt(delta),
        "risk": 0.001,
        "observer_0_fit": cal,
        "beats": waves(data["sharp"]),
        "total_held": sum(p["cases"] for p in panels),
        "failed_control": sum(p["both_neighbors_late_misses"] for p in panels),
        "max_error": max(p["max_error"] for p in panels),
        "panels": panels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    report = json.dumps(analyze(), indent=2) + "\n"
    if parser.parse_args().check:
        assert report == RESULT.read_text()
        print("Held spatial histories and beat assignments agree.")
    else:
        print(report, end="")
