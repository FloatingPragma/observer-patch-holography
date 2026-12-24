"""Test the most generous common action compatible with the exact quantum pointer."""

import argparse
import json
from pathlib import Path

import numpy as np

from . import capacity as cap, history, records as r, vacuum as vac

TAU = np.log(5 * 16 / 0.01)


def maximum(inst):
    cal = r.drive.scales(inst)
    peaks = []
    for j in (0, 3):
        sigma, M, cert = vac.detector(cal, j, inst["alpha"][j], 1)
        weights = r.instrument(cal)[j] / sigma[:, None]
        variances = np.array(cert["same"]) + cert["profile"]["norm2"] / 2
        R = weights * np.sqrt(variances * 6 * r.kg.H / cal[0])
        peak = np.linalg.eigvalsh(R.T @ R)[-1]
        np.testing.assert_allclose(M, R @ R.T, atol=1.0e-12)
        np.testing.assert_allclose(peak, cert["maximum"], atol=1.0e-12)
        peaks.append(peak)
    return peaks, 1 / max(peaks)


def add(rows):
    out = {}
    for method in cap.METHODS:
        z = [v[method] for v in rows]
        row = {
            name: (max if name == "norm" else sum)(v[name] for v in z) for name in z[0]
        }
        err = cap.radius(row, TAU)
        out[method] = dict(**row, lower=row["actual"] - err, upper=row["actual"] + err)
    return out


def run(root, extra):
    if history.trial_booking.digest(extra / "manifest.json") != history.PIN:
        raise ValueError("different comparison panel")
    chosen, _, _, info, _ = r.receiver.frozen()
    peaks, limit = maximum(r.kg.instrument(info))
    focus = {}
    cases = {}

    def take(panel, key, info, tape):
        if key in history.FOCUS:
            focus[key] = add([history.read(info, tape, scale=limit)])
        if panel != "selected":
            cases[key] = dict(panel=panel, **cap.read(info, tape, scale=limit))
            print(key, flush=True)

    for args in r.receipts(root):
        take(*args)
    for key, row in json.loads((extra / "manifest.json").read_bytes()).items():
        if key != chosen:
            i, y, _ = history.clock_trial.read(extra, key, row)
            take("extra", key, i, y)
    if len(cases) != 167 or set(focus) != set(history.FOCUS):
        raise ValueError("incomplete set")
    groups = {
        name: add([v for v in cases.values() if v["panel"] == name])
        for name in ("original", "clock", "validation", "receivers", "extra")
    }
    groups["combined"] = add([v for v in cases.values() if v["panel"] != "extra"])
    return dict(
        tau=TAU, peaks=peaks, limit=limit, groups=groups, focus=focus, cases=cases
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("extra", type=Path)
    args = parser.parse_args()
    result = run(args.root, args.extra)
    (r.HERE / "scale.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
