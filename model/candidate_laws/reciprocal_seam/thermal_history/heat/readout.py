"""Compare new sharp readings as a named observer's journal fills and reaches its seal."""

import argparse
from contextlib import ExitStack
from hashlib import file_digest
import json
import math
from pathlib import Path
from zipfile import ZipFile

import numpy as np


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"


def read_archive(path, receipt):
    with path.open("rb") as stream:
        if file_digest(stream, "sha256").hexdigest() != receipt["journal_file_sha256"]:
            raise ValueError("Journal checksum mismatch")
    last = receipt["last_exact_version"]
    count = receipt["origin_count"]
    histogram = np.zeros((last + 1, 4, 4), dtype=np.int64)
    n_bins = histogram.size
    previous = 0
    with ZipFile(path) as archive, ExitStack() as stack:
        streams = []
        for filename in ("version_delta", "port_and_load"):
            source = stack.enter_context(archive.open(filename + ".npy"))
            if np.lib.format.read_magic(source) != (1, 0):
                raise ValueError("Unexpected NPY encoding")
            shape, _, dtype = np.lib.format.read_array_header_1_0(source)
            if shape != (count,):
                raise ValueError("Journal length mismatch")
            streams.append((source, dtype))
        for start in range(0, count, 1 << 21):
            size = min(1 << 21, count - start)
            delta, data = [np.frombuffer(s.read(size * d.itemsize), dtype=d, count=size)
                           for s, d in streams]
            versions = previous + np.cumsum(delta, dtype=np.int64)
            previous = versions[-1]
            if versions.min() < 0 or versions.max() > last or data.max() >= 16:
                raise ValueError("Out-of-domain journal entry")
            histogram += np.bincount(16 * versions + data, minlength=n_bins).reshape(histogram.shape)
    if histogram.sum() != count or histogram[:, :, 3].any() or histogram[0].sum() != 1:
        raise ValueError("Invalid sharp-load histogram")
    return histogram[:, :, :3]


def describe(counts):
    total = int(counts.sum())
    p = counts / total
    return {"origins": total, "sharp_loads_0_1_2": counts.tolist(),
            "vacant_or_double_fraction": round(float(p[0] + p[2]), 9),
            "shannon_bits_per_sharp_reading": round(float(-np.sum(p[p > 0] * np.log2(p[p > 0]))), 9)}


def stratified_contrast(panel):
    """Conditional permutation of extreme/single labels independently in each ingress stratum.

    Use the exact finite-population variance of the difference of quarter proportions.
    """
    early = panel[0].sum()
    late = panel[-1].sum()
    totals = panel.sum(axis=0)
    observed = (panel[-1, :, [0, 2]].sum() / late - panel[0, :, [0, 2]].sum() / early)
    expected = variance = 0.
    for slot, cells in enumerate(totals):
        n = int(cells.sum())
        if n == 0:
            continue
        p = (cells[0] + cells[2]) / n
        a = panel[0, slot].sum()
        b = panel[-1, slot].sum()
        total_weight = b / late - a / early
        expected += p * total_weight
        if n == 1:
            continue
        weight_sq = a / early**2 + b / late**2
        variance += p * (1-p) * (n * weight_sq - total_weight**2) / (n-1)
    excess = observed - expected
    return {"late_minus_early_fraction": round(float(observed), 9),
            "same_ingress_permutation_expected_difference": round(float(expected), 9),
            "same_ingress_permutation_sd": round(math.sqrt(variance), 9),
            "centered_contrast_in_permutation_sd": round(excess / math.sqrt(variance), 4)}


def quarters(hist, last):
    bounds = np.rint(np.linspace(0, last+1, 5)).astype(int)
    panel = np.array([hist[a:b].sum(axis=0) for a, b in zip(bounds[:-1], bounds[1:])])
    records = []
    for (a,b), group in zip(zip(bounds[:-1],bounds[1:]),panel):
        records.append({"versions_inclusive": [int(a),int(b)-1], **describe(group.sum(axis=0))})
    # Reassign 0.5 percent of first-quarter arrivals in the dominant common ingress.
    # Swap existing early singles and late extreme labels. Leave counts, times, and slots fixed.
    control = panel.copy()
    per_slot = np.minimum(control[0, :, 1], control[-1, :, 0])
    slot = int(np.argmax(per_slot))
    switched = int(round(panel[0].sum() * 0.005))
    if switched > per_slot[slot]:
        raise ValueError("Not enough existing labels to realize the cooling control")
    control[0,slot] += [switched, -switched, 0]
    control[-1,slot] += [-switched, switched, 0]
    return {"cohorts": records, "observed_contrast": stratified_contrast(panel),
            "sensitivity_control": {"early_singles_swapped_with_late_vacancies": switched, "ingress": slot,
                                    **stratified_contrast(control)}}


def summarize(path, receipt):
    hist = read_archive(path, receipt)
    arrivals = hist.sum(axis=(1,2))
    counts = hist.sum(axis=(0,1))
    if "load_counts" in receipt and counts.tolist() != receipt["load_counts"]:
        raise ValueError("Inconsistent receiver marginal")
    last = receipt["last_exact_version"]
    whole = quarters(hist, last)
    boundaries = np.rint(np.linspace(0, last + 1, 97)).astype(int)
    series = []
    for start, stop in zip(boundaries[:-1], boundaries[1:]):
        loads = hist[start:stop].sum(axis=(0, 1))
        series.append([int(start), int(stop - 1), int(loads.sum()), int(loads[0] + loads[2])])
    return {"source_sha256": receipt["journal_file_sha256"], "receiver":receipt["observer_native_address"],
            "distinct_initial_origins": int(arrivals.sum()), "last_exact_version":last,
            "closure_certified": receipt["closure_certified"], "peak_version":int(np.argmax(arrivals)),
            "peak_arrivals":int(arrivals.max()), "final_arrivals":int(arrivals[-1]),
            "all_receipts":describe(counts), "four_equal_version_windows":whole,
            "binned_series_columns":["first_version", "last_version_inclusive", "new_origins", "new_nonunit_origins"],
            "binned_series":series,
            "matched_prefix_through_3000": quarters(hist[:3001], min(3000,last)),
            "last_twelve_version_arrivals":arrivals[-12:].tolist()}


def main():
    pars = argparse.ArgumentParser(description=__doc__)
    pars.add_argument("level13_journal", type=Path)
    pars.add_argument("--verify", action="store_true")
    args = pars.parse_args()
    r13 = json.loads((RUNS/"level13-observer0.json").read_text())
    region = RUNS/"level202-r3000"
    r202 = json.loads((region/"level202-central.json").read_text())
    result = {"level13_complete": summarize(args.level13_journal, r13),
              "level202_prefix": summarize(region/r202["journal"], r202)}
    if args.verify:
        if result != json.loads((HERE/"history.json").read_text()):
            raise ValueError("Different reconstruction")
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
