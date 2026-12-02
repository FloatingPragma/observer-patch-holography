"""Test proposed horizon readouts using only the named receivers' archived journals."""

import argparse
from fractions import Fraction
from hashlib import file_digest
import json
from math import isqrt
from pathlib import Path
from zipfile import ZipFile

import numpy as np


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "v3/runs"
FIRST_DURATIONS = (16, 32, 64, 128, 256, 512, 1024)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_file(path, receipt):
    with path.open("rb") as stream:
        digest = file_digest(stream, "sha256").hexdigest()
    require(digest == receipt["journal_file_sha256"], f"Digest differs for {path.name}")


def slice_journal(receipt_path):
    receipt = json.loads(receipt_path.read_text())
    path = receipt_path.parent / receipt["journal"]
    verify_file(path, receipt)
    with np.load(path, allow_pickle=False) as data:
        keys = np.cumsum(data["offset_delta"], dtype=np.uint64)
        versions = np.cumsum(data["version_delta"], dtype=np.int32)
        reads = data["port_and_load"]
    require(keys.size == versions.size == reads.size == receipt["origin_count"],
            "Incomplete receiver journal")
    require(np.all(keys[1:] > keys[:-1]), "Repeated native origin")
    require(np.min(versions) == 0 and np.max(versions) == receipt["last_exact_version"],
            "Wrong receiver version window")
    return receipt, keys, versions, reads


def sealed_version_counts(path, receipt):
    """Read the Level 13 observer's version column with bounded memory."""
    verify_file(path, receipt)
    counts = np.zeros(receipt["last_exact_version"] + 1, dtype=np.int64)
    n = receipt["origin_count"]
    with ZipFile(path) as archive, archive.open("version_delta.npy") as stream:
        require(np.lib.format.read_magic(stream) == (1, 0), "Unrecognized version column")
        shape, fortran, dtype = np.lib.format.read_array_header_1_0(stream)
        require(shape == (n,) and not fortran, "Incorrect journal shape")
        previous = 0
        for first in range(0, n, 1 << 20):
            size = min(1 << 20, n - first)
            delta = np.frombuffer(stream.read(size*dtype.itemsize), dtype=dtype, count=size)
            versions = previous + np.cumsum(delta, dtype=np.int64)
            require(versions.min() >= 0 and versions.max() < len(counts), "Out-of-range version")
            counts += np.bincount(versions, minlength=len(counts))
            previous = int(versions[-1])
    require(int(np.sum(counts)) == n and counts[0] == 1 and counts[-1] > 0,
            "Incomplete version counts")
    return counts


def duration_pairs(counts):
    cumulative = np.cumsum(counts)
    pairs = []
    for t in FIRST_DURATIONS:
        first, second = int(cumulative[t]), int(cumulative[2*t])
        pairs.append({"version": t, "first_distinct_origins": first,
                      "double_version_distinct_origins": second,
                      "excess_over_four_times_first": second - 4*first})
    return pairs


def rational_sqrt(value):
    root = Fraction(isqrt(value.numerator), isqrt(value.denominator))
    require(root*root == value, "Expected rational square")
    return root


def waist_control():
    # Stationary de Sitter reference with tanh(c T/(2R)) = 1/4.
    horizon = Fraction(400)
    amplitude = Fraction(1, 4)
    areas = []
    for _ in range(3):
        areas.append(horizon * amplitude**2)
        amplitude = 2*amplitude/(1+amplitude**2)
    first, second, held = areas
    inferred = first/(2*rational_sqrt(first/second)-1)
    held_prediction = 4*second/(1+second/inferred)**2
    require(inferred == horizon and held == held_prediction, "Static-patch control failed")
    return {"reference_horizon_area": str(horizon), "first_area": str(first),
            "second_area": str(second), "inferred_horizon_area": str(inferred),
            "held_four_duration_area_predicted_and_read": str(held)}


def radial_timing_control(counts):
    """Infer and replay radial null delays with two different static-patch radii."""
    versions = np.flatnonzero(counts)
    outcomes = []
    for horizon_radius in (60_000, 120_000):
        # A common emission time and c times one version equal to one are supplied
        # to this control. The actual journal supplies neither distance nor time.
        areal_radii = horizon_radius*np.tanh(versions/horizon_radius)
        central_delays = horizon_radius*np.arctanh(areal_radii/horizon_radius)
        require(np.all(np.abs(central_delays-versions) < 1e-9),
                "Radial null comparison changed the observed sequence")
        outcomes.append({"hypothetical_horizon_radius": horizon_radius,
                         "origins_with_reproduced_arrival_version": int(np.sum(counts[versions])),
                         "assigned_areal_radius_at_last_arrival": round(float(areal_radii[-1]), 5)})
    return outcomes


def audit(level13_journal):
    small, small_keys, small_versions, small_reads = slice_journal(RUNS/"level202-central.json")
    wide, wide_keys, wide_versions, wide_reads = slice_journal(RUNS/"level202-r3000/level202-central.json")
    for field in ("observer_native_address", "base_seed", "key_offset_base"):
        require(small[field] == wide[field], f"Slice preparations differ at {field}")
    last = small["last_exact_version"]
    prior = wide_versions <= last
    for old, new in ((small_keys, wide_keys), (small_versions, wide_versions), (small_reads, wide_reads)):
        require(np.array_equal(old, new[prior]), "Changed origin, version, ingress or load")
    counts202 = np.bincount(wide_versions)
    sphere = json.loads((RUNS/"level13-observer0.json").read_text())
    counts13 = sealed_version_counts(level13_journal, sphere)
    return {
        "law": "Reciprocal Seam v3",
        "measurement": "A named observer's distinct sharp-load origins received through each local version.",
        "level202": {"receiver": wide["observer_native_address"], "base_seed": wide["base_seed"],
                     "original_journal_sha256": small["journal_file_sha256"],
                     "extended_journal_sha256": wide["journal_file_sha256"],
                     "original_window_last_version": last,
                     "extended_window_last_version": wide["last_exact_version"],
                     "unchanged_initial_receipts": len(small_keys),
                     "subsequent_new_origins": int(np.sum(~prior)),
                     "origins_at_first_new_version": int(counts202[last+1]),
                     "receiver_closure_certified": wide["closure_certified"],
                     "duration_pairs": duration_pairs(counts202),
                     "alternative_radial_null_readbacks": radial_timing_control(counts202)},
        "level13": {"receiver": sphere["observer_native_address"],
                    "journal_sha256": sphere["journal_file_sha256"], "seal_version": sphere["seal_version"],
                    "reached_origins_in_sealed_record": int(np.sum(counts13)),
                    "updates_with_paired_clock_sample": sphere["clock_readout"]["v3_updates_with_paired_clock_sample"],
                    "duration_pairs": duration_pairs(counts13),
                    "alternative_radial_null_readbacks": radial_timing_control(counts13)},
        "tested_dictionary": "Equal proper duration per journal version and proper central diamond waist area proportional to distinct received origins with a common positive factor.",
        "static_patch_necessary_relation": "A(2T) = 4 A(T)/(1 + A(T)/A_H)^2 < 4 A(T) for A(T), A_H > 0.",
        "calibrated_static_patch_positive_control": waist_control(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level13-journal", required=True, type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = audit(args.level13_journal)
    if args.verify:
        require(result == json.loads((HERE/"horizon_readout.json").read_text()), "Replay differs")
    else:
        print(json.dumps(result, indent=2))
