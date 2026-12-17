"""Resolve the final silent comparison with a second launch from Y."""

import json

import numpy as np

from . import outer_echo, outer_net
from .registration import HERE, digest

VISIT = HERE / "outer_visit.json"
FIRST = HERE / "outer_net.json"


def read(lab, shortcut, prior, signal):
    # No name for the test setting. Other contacts have finished
    # before the charge can reach their endpoints from Y.
    arm, strict, _ = outer_net.receive(lab, shortcut)
    assert prior["silent"] == "YT" and prior["possible"] == [1, 2, 3]
    assert prior["visits"]["WY"] == 5 and prior["visits"]["XT"] == 4
    other = prior["source_cut"]
    change = (
        outer_echo.raw_counts(signal) - outer_echo.raw_counts(lab["pilots"]["Y"])[-1]
    )
    # The two new possible departures W←Y and X←T have reversed signs
    # relative to the P launch. Keep the source fraction free.
    fixed = np.column_stack([-arm[:, 7, 5].T, -arm[:, 5, 4].T, strict[4 - other]])
    choices = [fixed] + [
        np.column_stack([fixed, arm[:, 8, t].T]) for t in prior["possible"]
    ]
    out = []
    for t, m in enumerate(choices):
        a = m[: outer_echo.SIZE]
        ref = change[: outer_echo.SIZE]
        scale = 10**10
        left = (
            np.rint(np.linalg.pinv(np.array(a, float) / outer_echo.DEN) * scale)
            .astype(np.int64)
            .astype(object)
        )
        d = scale * outer_echo.DEN
        x = np.array((left @ ref) / d, float)
        defect = np.abs(
            np.eye(len(left), dtype=np.int64).astype(object) * d - left @ a
        ).sum(axis=1)
        tol = (
            np.array(
                (defect + np.abs(left).sum(axis=1) * 120e-9 * outer_echo.DEN) / d, float
            )
            + 1e-12
        )
        # 3*6+2+2=22 signed mean errors at 5e-9 each.
        q = np.array(m, float) / outer_echo.DEN
        gap = abs(np.array(change, float) / outer_echo.DEN - q @ x)
        margin = abs(q) @ tol + 120e-9
        if (gap[: outer_echo.SIZE] > margin[: outer_echo.SIZE]).any():
            continue
        if t and x[-1] + tol[-1] < 0.4:
            continue
        assert all(gap[outer_echo.SIZE :] <= margin[outer_echo.SIZE :])
        out.append(
            {
                "extra": t,
                "cross_YW": x[1],
                "cross_TX": x[3],
                "fraction": x[4],
                "cross_YT": x[-1] if t else 0,
                "radii": tol.tolist(),
                "largest": max(tol),
                "reserve_error": max(gap[outer_echo.SIZE :]),
            }
        )
    if len(out) != 1:
        raise ValueError("Silent visit unresolved")
    return out[0]


def make():
    first = json.loads(FIRST.read_bytes())
    raw = json.loads(outer_echo.RAW.read_bytes())
    extra = json.loads(outer_net.EXTRA.read_bytes())
    more = json.loads(VISIT.read_bytes())
    assert more["forecast"] == digest(FIRST)
    assert extra["receipt"] == more["input"] == digest(outer_echo.RAW)
    assert more["manifest_sha256"] == raw["manifest_sha256"]
    answers = {}
    for key, data in first["surveys"].items():
        runs = []
        for i, registered in enumerate(data):
            rows = more["survey"][i]
            pred = [
                read(
                    raw["surveys"][key],
                    extra["held_after_transfer"][key],
                    registered,
                    q[key],
                )
                for q in rows["blind"]
            ]
            assert sorted(t["extra"] for t in pred) == [0, 1, 2, 3]
            for q, v in zip(pred, rows["opened"], strict=True):
                assert q["extra"] == v["extra"]
                p = v["weights"]
                assert abs(q["cross_YW"] - p["W"]) < q["radii"][1]
                assert abs(q["cross_TX"] - p.get("X", 0)) < q["radii"][3]
                if q["extra"]:
                    assert abs(q["cross_YT"] - p["T"] - p["X"]) < q["radii"][-1]
            runs.append(pred)
        answers[key] = runs
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "input": digest(VISIT),
        "calibration": digest(outer_net.EXTRA),
        "previous": digest(FIRST),
        "surveys": answers,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
