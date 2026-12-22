"""Read the spatial charge moment of released one- and two-mark sphere faces."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .instrument import acquire, CONFIDENCE_BANKS
from . import point_control

HERE = Path(__file__).resolve().parent
PROTON_FM, PROTON_SIGMA = 0.84075, 0.00064
NEUTRON_FM2, NEUTRON_SIGMA = -0.1155, 0.0017


def allowance(n, span):
    return float(span * np.sqrt(np.log(2 * CONFIDENCE_BANKS / 0.01) / (2 * n)))


def signed(bank, scale):
    n = bank.sum()
    return float(scale * (bank[0] - bank[1]) / n)


def band(value, radius):
    return [
        round(float(value), 9),
        float(np.floor((value - radius) * 1e9) / 1e9),
        float(np.ceil((value + radius) * 1e9) / 1e9),
    ]


def calibrations(raw):
    rows = []
    for station in raw["calibration"]:
        estimates = {}
        for key, nominal in (("empty_port", -1 / 3), ("marked_port", 2 / 3)):
            counts = np.asarray(station[key]).sum(axis=0)
            value = signed(counts, 1)
            estimates[key] = band(value, allowance(counts.sum(), 2))
        gain_error = max(
            abs(endpoint - nominal)
            for name, nominal in (("empty_port", -1 / 3), ("marked_port", 2 / 3))
            for endpoint in estimates[name][1:]
        )
        rows.append({"amplitudes": estimates, "gain_error": gain_error})
    return rows


def readout(cells, target, origin, station):
    faces = [r["faces"][target] for r in cells]
    arms = [f["arms"][origin] for f in faces if origin in f.get("arms", {})]
    if not arms:
        return {"offered": len(cells), "cells": 0}
    data = {}
    for key in arms[0]["labs"][station]:
        counts = sum((np.asarray(a["labs"][station][key]) for a in arms))
        n = int(counts.sum())
        tag = float(counts[0].sum() / n)
        if counts.shape[1] == 3:
            value = signed(counts.sum(axis=0), 3)
            radius = allowance(n, 6)
        else:
            value = float(counts[:, 0].sum() / n)
            radius = allowance(n, 1)
        data[key] = {
            "reading": band(value, radius),
            "determinant": band(tag, allowance(n, 1)),
            "starts": n,
        }
    remainder = float(np.mean([a["taylor_remainder"] for a in arms]))
    g0, g1, second = [data[k]["reading"] for k in ("wave0", "wave1", "radius")]
    delta = g1[0] - g0[0] + second[0] / 6
    error = sum(h[2] - h[0] for h in (g0, g1)) + (second[2] - second[0]) / 6
    moments = np.array([a["moment_geometry"] for a in arms])
    return {
        "offered": len(cells),
        "cells": len(arms),
        "readouts": data,
        "cosine_remainder": round(remainder, 10),
        "fourier_difference": band(delta, error),
        "fourier_consistent": bool(abs(delta) <= remainder + error),
        "geometric_moment_range": np.round([moments.min(), moments.max()], 8).tolist(),
        "negative_zero_positive": [
            int((moments < -1e-10).sum()),
            int((abs(moments) <= 1e-10).sum()),
            int((moments > 1e-10).sum()),
        ],
    }


def physical(radius, standard, gain_error):
    # All three path amplitudes have bounded gain error; each squared radius is <=1.
    padding = 3 * gain_error
    low, high = standard[1] - padding, standard[2] + padding
    if low <= 0:
        raise ArithmeticError("Proton length anchor unresolved")
    value = PROTON_FM**2 * radius[0] / standard[0]
    candidates = [
        PROTON_FM**2 * num / den
        for num in (radius[1] - padding, radius[2] + padding)
        for den in (low, high)
    ]
    return {
        "fm2": [
            round(value, 7),
            float(np.floor(min(candidates) * 1e7) / 1e7),
            float(np.ceil(max(candidates) * 1e7) / 1e7),
        ],
        "proton_standard_u_fm2": round(abs(value) * 2 * PROTON_SIGMA / PROTON_FM, 7),
    }


def summary(raw, full_digest):
    gains = calibrations(raw)
    labs = []
    for station, cal in enumerate(gains):
        levels = {}
        for level in (12, 13):
            cells = [r for r in raw["cells"] if r["level"] == level]
            levels[str(level)] = {
                origin: {
                    target: readout(cells, target, origin, station)
                    for target in ("neutron", "proton")
                }
                for origin in ("geometry", "maintenance")
            }
        lengths = {}
        for origin in ("geometry", "maintenance"):
            standard = levels["12"][origin]["proton"]["readouts"]["radius"]["reading"]
            lengths[origin] = {
                target: physical(
                    levels["13"][origin][target]["readouts"]["radius"]["reading"],
                    standard,
                    cal["gain_error"],
                )
                for target in ("neutron", "proton")
            }
        labs.append(
            {"calibration": cal, "levels": levels, "level_13_physical": lengths}
        )
    return {
        "input_sha256": raw["input_sha256"],
        "protocol_sha256": raw["protocol_sha256"],
        "raw_sha256": full_digest,
        "proton_radius_fm": [PROTON_FM, PROTON_SIGMA],
        "neutron_held_fm2": [NEUTRON_FM2, NEUTRON_SIGMA],
        "familywise_counting_confidence": 0.99,
        "labs": labs,
    }


def encode(obj):
    return (
        json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--archive", type=Path)
    args = ap.parse_args()
    records = acquire(args.archive)
    records["point_test"] = point_control.experiment(records)
    raw = encode(records)
    report = summary(records, sha256(raw).hexdigest())
    report["point_test"] = point_control.reduce_banks(
        records["point_test"], allowance, band, signed
    )
    out, banks = HERE / "results.json", HERE / "counts.json.gz"
    if args.check:
        if (
            json.loads(out.read_bytes()) != report
            or gzip.decompress(banks.read_bytes()) != raw
        ):
            raise SystemExit("Charge radii or held detector banks differ.")
        print(
            "The signed radii, forward spectra and joint charge/colour counts reproduce."
        )
    else:
        out.write_text(
            json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n"
        )
        banks.write_bytes(gzip.compress(raw, mtime=0))


if __name__ == "__main__":
    main()
