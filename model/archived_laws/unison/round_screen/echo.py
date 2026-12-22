"""On separately tagged pulses, predict the last return phase from the first two."""

import json
from pathlib import Path
import numpy as np
from . import hand, radar


def read_clock(row, marks):
    j = np.asarray(marks)
    q, p = np.asarray(row["q"]), np.asarray(row["p"])
    present = j < len(p)
    m = np.full(j.shape, np.nan)
    jj = j[present]
    m[present] = -(p[jj - 1] + p[jj]) / (2 * q[jj])
    if np.any(m <= 0):
        raise ValueError("ratio hand outside its quadrant")
    clocks = dict(writes=(j - 77) * (np.pi / 51), log_ratio=np.log(m))
    for name, sigma, delay in (
        ("local", 4, 51),
        ("narrow", 3, 51),
        ("medium", 3.5, 51),
        ("early", 4, 41),
    ):
        t, phi, w = hand.local(row["clock"], delay, sigma)
        ii = slice(77 - t[0], 98 - t[0])
        if np.min(w[ii]) <= 0:
            raise ValueError("clock did not advance")
        scale = w[87 - t[0]] * (51 / np.pi)
        clocks[name] = (phi[j - t[0]] - phi[77 - t[0]]) / scale
    return clocks


def forecast(data):
    (x1, x2, x), (z1, z2, z) = np.array(data).T
    slope = (z2 - z1) / (x2 - x1)
    affine = z1 + slope * (x - x1)
    constant = x + (z1 + z2 - x1 - x2) / 2
    a, b, y = np.exp([x1, x2, x])
    c, d = np.exp([z1, z2])
    B1 = (d - b - c + a) / (b * d - a * c)
    B0 = c - a - B1 * a * c
    ok = bool(B0 > 0 and B1 > 0 and 1 - B1 * y > 0)
    ds = float(np.log((y + B0) / (1 - B1 * y))) if ok else None
    return dict(
        pairs=np.asarray(data).tolist(),
        fixed=float(constant),
        affine=float(affine),
        ds=ds,
        coeff=[float(B0), float(B1)],
        effective_angle=float(np.arctan(np.sqrt(B0 * B1))) if ok else None,
        errors=dict(
            fixed=float(constant - z),
            affine=float(affine - z),
            ds=float(ds - z) if ok else None,
        ),
    )


def check(trial):
    silent = trial["silent"]
    seed = silent["seed"]
    if silent["back"] or silent["receive"]:
        raise ValueError("false trigger")
    detail = dict(seed=seed, duration=silent["writes"], qualified="mirrors" in trial)
    if "mirrors" not in trial:
        return detail
    groups = []
    drift = []
    old = []
    transfers = []
    for emit, r, d in zip(radar.EMIT, trial["mirrors"], trial["disabled"], strict=True):
        if any(i["seed"] != seed or i["writes"] != silent["writes"] for i in (r, d)):
            raise ValueError("unmatched preparation")
        if (
            not (
                emit
                == r["launch"]
                == d["launch"]
                < r["receive"]
                == d["receive"]
                == r["turn"]
                < r["back"]
            )
            or d["turn"]
            or d["back"]
        ):
            raise ValueError("missing probe or failed control")
        for i in (r, d):
            if i["home"]["active_sha256"] != i["relay"]["active_sha256"]:
                raise ValueError("observer mismatch")
            old.append([radar.crossing(i["tx"], 2**15), radar.crossing(i["rx"], 64)])
            drift.append(
                max(
                    np.max(abs(np.subtract(i[key], silent[key])))
                    for key in ["clock", "p", "q"]
                )
            )
        transfers.append([emit, r["receive"], r["back"]])
        groups.append(read_clock(r, [emit, r["back"]]))
    detail.update(
        transfers=transfers,
        control_drift=float(max(drift)),
        old_threshold=old,
        forecasts={name: forecast([g[name] for g in groups]) for name in groups[0]},
    )
    return detail


def run():
    data = json.loads(Path(radar.__file__).with_suffix(".json").read_text())
    return [check(trial) for trial in data]


if __name__ == "__main__":
    result = run()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    for d in result:
        print(d["seed"], d["duration"], d.get("control_drift"), d.get("old_threshold"))
        for k, f in d.get("forecasts", {}).items():
            print(
                k,
                np.round(np.diff(f["pairs"]).ravel(), 5),
                f["effective_angle"],
                [round(v, 5) if v is not None else None for v in f["errors"].values()],
            )
