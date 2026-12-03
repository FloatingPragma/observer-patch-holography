"""Stream signed held-code trials and idle weak pairs from a deposited native electric run."""
import argparse
import json
from hashlib import sha256
from math import log, sqrt
from pathlib import Path

import numpy as np

from .. import RELEASE
from ..electric_archive import SCHEMA


def chart_fit(counts):
    # The chart is selected on settings and enrollment, before scores are opened.
    by_chart = counts[:, :, :, 0].sum(axis=(1, 2))
    chart = int(by_chart.argmax())
    panel = counts[chart].reshape(12, 2, 24, 3)
    n = panel[..., 0]
    report = {"chart": chart, "signed_trials": int(by_chart[chart]), "minimum_setting_count": int(n.min()),
              "positive_and_negative_fully_sampled_cells": int(np.all(n > 0, axis=1).sum())}
    if np.any(n == 0):
        report["fit"] = "incomplete signed panel"
        return report
    # Conditional on booked settings and independent Born draws, each scalar
    # summand has size <= 1/n and variance <= 1/(4n^2). The self-adjoint
    # dilation of a rectangular matrix gives dimension 12+24. Its variance
    # bound is the larger of the row and column sums. Bonferroni covers both arms.
    variances = (1 / n[:, 0] + 1 / n[:, 1]) / 4
    variance = max(variances.sum(axis=0).max(), variances.sum(axis=1).max())
    log_tail = log((12 + 24) * 2 / 0.05)
    bound = sqrt(2 * variance * log_tail) + (2 / (3 * n.min())) * log_tail
    report["simultaneous_coverage_two_arms"] = 0.95
    report["spectral_error_bound"] = float(bound)
    report["arms"] = {}
    for k, arm in enumerate(("raw", "corrected"), 1):
        means = panel[..., k] / n
        s = np.linalg.svd(means[:, 0] - means[:, 1], compute_uv=False)
        report["arms"][arm] = {"singular_values": s.tolist(), "rank_lower_95": int((s > bound).sum())}
    return report


def survey(folder, output):
    receipt = json.loads((folder / "electric-summary.json").read_bytes())
    if receipt["schema"] != SCHEMA or receipt["release"] != RELEASE:
        raise ValueError("A current native electric preparation is required")
    n = receipt["owners"]
    raw = folder / "rows.u8"
    if raw.stat().st_size != n * 48:
        raise ValueError("Material rows have the wrong width")
    rows = np.memmap(raw, mode="r", dtype="u1", shape=(n, 48))
    mask_path = folder / "core-mask.u8"
    mask = np.memmap(mask_path, mode="r", dtype="u1") if mask_path.exists() else None
    if mask is not None and len(mask) != n:
        raise ValueError("Wrong reporting mask")
    counts = np.zeros((120, 24, 24, 3), dtype=np.int64)
    weak = np.zeros((3, 3, 3), dtype=np.int64)
    digest, reported, acquired = sha256(), 0, 0
    for start in range(0, n, 1 << 18):
        batch = rows[start:start + (1 << 18)]
        digest.update(batch)
        # File data contain halo owners and bookings. Only report certified core.
        if mask is not None:
            scope = mask[start:start + len(batch)]
            if np.any(scope > 1):
                raise ValueError("Reporting mask is not binary")
            batch = batch[scope == 1]
        reported += len(batch)
        terminal = batch[batch[:, 22] == 1]
        acquired += len(terminal)
        if np.any(terminal[:, 47] != 1):
            raise ValueError("Uncertified terminal record in reporting core")
        held = terminal[(terminal[:, 2] == 1) & (terminal[:, 29] >= 1) & (terminal[:, 29] <= 24)]
        if np.any(held[:, 24] >= 120) or np.any(held[:, 30] >= 24) or np.any(held[:, 31:33] > 1):
            raise ValueError("Invalid held-code trial")
        index = (held[:, 24].astype('i4') * 24 + held[:, 29] - 1) * 24 + held[:, 30]
        for k, w in enumerate((None, held[:, 31], held[:, 32])):
            counts[..., k] += np.bincount(index, weights=w, minlength=120*24*24).astype('i8').reshape(120,24,24)
        formed = terminal[(terminal[:, 2] == 2) & (terminal[:, 29] == 0)]
        a, b = formed[:, 34] % 4, formed[:, 34] // 4
        if np.any(a >= 3) or np.any(b >= 3) or np.any(formed[:, 35:37] > 3):
            raise ValueError("Invalid original-partner trial")
        for k, w in enumerate((None, np.isin(formed[:,35], (1,2)), np.isin(formed[:,36], (1,2)))):
            weak[..., k] += np.bincount(a*3+b, weights=w, minlength=9).astype('i8').reshape(3,3)
    if digest.hexdigest() != receipt["input_sha256"]["rows.u8"] or reported != receipt["reported_owners"]:
        raise ValueError("Material digest or core count disagrees with the electric acquisition")
    summary = json.loads((folder / "summary.json").read_bytes())
    if acquired != summary["core_probe_status_counts"][1]:
        raise ValueError("Core terminal acquisition count differs")
    output.mkdir(parents=True, exist_ok=True)
    bin_file = output / "signed-detector-counts.npz"
    np.savez_compressed(bin_file, held=counts, formed_idle=weak)
    report = {"release": RELEASE, "scope": "reporting core; held single signed native pulses and original formed pairs under idle",
              "seed": receipt["seed"], "rows_sha256": digest.hexdigest(), "reporting_owners": reported,
              "terminal_acquisitions": acquired, "held_signed_trials": int(counts[..., 0].sum()),
              "bin_sha256": sha256(bin_file.read_bytes()).hexdigest(),
              "held_axes": ["signed chart 0..119", "signed trial 1..24", "blade 0..23", "total, raw plus, corrected plus"],
              "formed_idle_axes": ["active X,Y,Z", "held X,Y,Z", "total, raw opposite, corrected opposite"],
              "formed_idle_equal_axis": {axis: weak[i,i].tolist() for i,axis in enumerate("XYZ")},
              "most_sampled_chart": chart_fit(counts)}
    (output / "signed-detector-summary.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    print(json.dumps(survey(args.material, args.out), indent=2))
