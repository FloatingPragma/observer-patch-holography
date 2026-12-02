"""Test whether Fourier analysis of sharp first receipts alone can mimic the radial identity."""

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from ...openwave.row_30.cross_level import RUNS, central_reads, require


HERE = Path(__file__).resolve().parent


def project(traces, versions, origin, window):
    phase = (np.arange(traces.shape[1]) - origin)[:, None] * np.pi * np.arange(1, 4) / window
    sine = traces @ np.sin(phase)
    cosine = traces @ np.cos(phase)
    require(np.all(sine[:, 0] > 0), "Interior positive impulses required")
    inferred = np.arccos(np.clip(sine[:, 1] / (2 * sine[:, 0]), -1, 1)) / np.pi
    held = sine[:, 1] ** 2 / sine[:, 0] - sine[:, 0]
    brightness = traces.sum(axis=1)
    error = float(np.max(np.abs(held - sine[:, 2])))
    time_error = float(np.max(np.abs(inferred - (versions - origin) / window)))
    modulus_error = float(np.max(np.abs(np.hypot(sine, cosine) - brightness[:, None])))
    require(max(error, time_error, modulus_error) < 1e-12, "First-receipt impulse identity failed")
    return inferred, {
        "analysis_epoch_in_journal_versions": origin,
        "max_third_sine_coefficient_prediction_error": error,
        "max_fraction_error_compared_with_normalized_arrival": time_error,
        "max_complex_modulus_difference_from_recorded_load": modulus_error,
    }


def measure():
    folder = RUNS / "level202-r3000"
    manifest = json.loads((folder / "level202-central.json").read_text())
    records = central_reads(folder / manifest["journal"], manifest, max_version=16)
    # A single native ingress, positive sharp load and first acquisition within
    # the certified window. Each row is the increment of that source's retained load.
    selected = sorted((owner, version, load) for owner, (version, slot, load) in records.items()
                      if 1 <= version <= 16 and slot == 0 and load > 0)
    ids, versions, loads = map(np.asarray, zip(*selected, strict=True))
    traces = np.zeros((len(ids), 17))
    traces[np.arange(len(ids)), versions] = loads
    window = 18
    first, audit = project(traces, versions, origin=0, window=window)
    shifted, shifted_audit = project(traces, versions, origin=-1, window=window)
    require(np.allclose(shifted - first, 1/window, rtol=0, atol=1e-12), "Unexpected epoch effect")
    # Reuse the recorded pair for which all 29 withheld receivers confirmed
    # the same relative two-version transit lag in the earlier route test.
    route = json.loads((HERE / "radial-parallax.json").read_text())
    pair = route["examples"]["all_held_arrivals_agree"]
    require(route["journal_sha256"] == manifest["journal_file_sha256"], "Different route-test archive")
    examples = []
    for owner in pair["near_far_offsets"]:
        i, = np.flatnonzero(ids == owner)
        examples.append({"origin_offset": owner, "version": int(versions[i]), "sharp_load": int(loads[i]),
                         "decoded_fraction_epoch_0": round(float(first[i]), 8),
                         "decoded_fraction_epoch_minus_1": round(float(shifted[i]), 8)})
    return {
        "schema": "reciprocal-seam-v3.radial-timing-alias.v1", "journal_sha256": manifest["journal_file_sha256"],
        "receiver_offset": route["observer"], "certified_cut": 16, "native_slot": 0,
        "positive_origins": len(selected), "first_receipts_by_load": {str(k): n for k, n in sorted(Counter(map(int, loads)).items())},
        "analysis_window_in_versions": window, "analysis_epochs": [audit, shifted_audit],
        "two_fixed_origins": examples, "fraction_shift_for_every_origin": "1/18",
        "scope": "The transform acts on one localized acquisition already recorded per source. The third projection uses the same acquisition; it is a false-positive control, not an independently acquired field amplitude. The three full complex moduli all equal the recorded load. Changing the analysis phase reference moves every sine-only inferred coordinate while retaining the same observer, sources and records.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure()
    if args.verify:
        expected = json.loads((HERE / "radial-timing-alias.json").read_text())
        # Local floating-point backends may differ below the checked 1e-12 bound.
        for data in (result, expected):
            for arm in data["analysis_epochs"]:
                for k in arm:
                    if k.startswith("max_"):
                        require(abs(arm[k]) < 1e-12, "Alias error exceeds the registered tolerance")
                        arm[k] = 0
        require(result == expected, "Timing-alias receipt changed")
    else:
        print(json.dumps(result, indent=2))
