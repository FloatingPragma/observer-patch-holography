"""Independent scores for the reconstructed visits, currents and clock."""

import json
from math import exp

import numpy as np

from .registration import HERE, digest


def make():
    files = [
        HERE / (f + ".json")
        for f in ("journal_motion", "journal_visits", "compass_forecast")
    ]
    f, v, c = [json.loads(x.read_bytes()) for x in files]
    assert f["manifest_sha256"] == v["manifest_sha256"] == c["manifest_sha256"]
    assert digest(files[0]) == v["prediction_sha256"] and v["attempts"] == 2**52
    assert f["earliest"] == [sorted(group) for group in v["contacts"]]
    elapsed = np.array(f["intervals"])
    for r in c["surveys"].values():
        for b, (lo, _, hi) in zip("KVW", elapsed, strict=True):
            u = r["clock"]["P" + b]
            assert u["bounds"][0] < lo < u["interval"] < hi < u["bounds"][1]
    reports = f["predictions"]
    error = []
    for k, row in reports.items():
        answer = np.array(v["answers"][k]) / 2**52
        assert np.all(answer.sum(axis=1) == 1)
        error.extend(abs(np.array(row["matched"])[1:5] - answer).ravel())
    return {
        "manifest_sha256": f["manifest_sha256"],
        "sources": {p.name: digest(p) for p in files},
        "count": len(error),
        "max_error": max(error),
        "min_current": min(
            abs(d["current"]["P" + b]) for d in reports.values() for b in "KVW"
        ),
        "min_step_singular": min(x["least_step"] for x in reports.values()),
        "max_position_difference": max(x["position_gap"] for x in reports.values()),
        "max_velocity_difference": max(x["velocity_gap"] for x in reports.values()),
        "launch_A_speeds": np.linalg.norm(reports["A"]["velocity_P"], axis=1).tolist(),
        "launch_A_concurrent_shift": reports["A"]["third_difference"],
        "failure": 2 * 216 * exp(-(2**53) * (8e-8 - 1e-12) ** 2),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
