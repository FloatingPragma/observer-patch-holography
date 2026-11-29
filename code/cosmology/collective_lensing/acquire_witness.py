"""Read shared neighboring-head flags on freshly prepared native sharp classes."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.experiments.interval_echo_shell_flux.product_address.green_response.material_recoil.overlap_source.native_boundary.stock.aperture import (
    record_density as native,
)
from . import shared_witness as source
from .measure import ROOT


def flags(rng, size, classes, filling):
    inventories = rng.binomial(4, filling, size)
    result = np.empty(size, dtype=bool)
    for k, words in enumerate(classes):
        selected = np.flatnonzero(inventories == k)
        addresses = rng.integers(len(words), size=len(selected))
        # This is the declared terminal memory-magnitude instrument on a sharp
        # source, including every blank and failed preparation.
        head = words[addresses, 6]
        result[selected] = native.stock.MAG[head] == 2
    return result


def read_pair(rng, trials, classes, offset):
    counts = np.zeros(4, dtype=np.int64)
    query_counts = np.zeros(16, dtype=np.int64)
    shared = 0
    first = np.asarray(source.NEIGHBORS)
    second = first + np.array(offset)
    for start in range(0, trials, 65536):
        size = min(trials - start, 65536)
        i = rng.integers(4, size=size)
        j = rng.integers(4, size=size)
        a = first[i]
        b = second[j]
        same = (a == b).all(axis=1)
        x = flags(rng, size, classes, 1 / 16)
        y = np.empty(size, dtype=bool)
        y[same] = x[same]
        y[~same] = flags(rng, int((~same).sum()), classes, 1 / 16)
        counts += np.bincount(2 * x.astype(int) + y.astype(int), minlength=4)
        query_counts += np.bincount(4 * i + j, minlength=16)
        shared += int(same.sum())
    return counts, query_counts, shared


def run():
    _, classes = native.classes()
    bank = json.loads((source.LAB / "record_density.json").read_text())
    sizes = [len(c) for c in classes]
    totals = [int((native.stock.MAG[c[:, 6]] == 2).sum()) for c in classes]
    assert sizes == [r["words"] for r in bank["classes"]]
    assert totals == bank["third_magnitude_two_words"]
    rng = np.random.default_rng(68243819)
    n = 2**22
    calibration = int(flags(rng, n, classes, 1 / 16).sum())
    alpha = 0.001
    interval = [
        float(beta.ppf(alpha / 2, calibration, n - calibration + 1)),
        float(beta.ppf(1 - alpha / 2, calibration + 1, n - calibration)),
    ]
    assert interval[1] < 0.5
    f, blind, informed, odds = source.local_readings(bank, source.Q(1, 16))
    fringe = json.loads((source.LAB / "record_receiver.json").read_text())[
        "fringe_calibration"
    ]
    delta = float(informed - blind)
    assert interval[0] <= float(f) <= interval[1]
    offsets = [(1, 0), (2, 0), (1, 1), (3, 0)]
    half = math.sqrt(math.log(2 * len(offsets) * 4 / 0.009) / (2 * n))
    rows = []
    for offset in offsets:
        counts, queries, shared = read_pair(rng, n, classes, offset)
        p = counts / n
        lower = np.maximum(p - half, 0)
        upper = np.minimum(p + half, 1)
        cov = [
            float(lower[3] - (upper[2] + upper[3]) * (upper[1] + upper[3])),
            float(upper[3] - (lower[2] + lower[3]) * (lower[1] + lower[3])),
        ]
        sharing = source.common_queries(offset) / 16
        predicted = [sharing * x * (1 - x) for x in interval]
        exact = float(source.pair_covariance(f, offset))
        assert cov[0] <= exact <= cov[1]
        assert predicted[1] >= cov[0] and predicted[0] <= cov[1]
        rows.append(
            dict(
                offset=list(offset),
                four_joint_counts=counts.tolist(),
                sixteen_query_counts=queries.tolist(),
                common_record_reads=shared,
                native_flag_readings=2 * n - shared,
                predicted_covariance_interval=predicted,
                predicted_modular_covariance_interval_nats2=[
                    delta**2 * math.log(float(odds)) ** 2 * x for x in predicted
                ],
                predicted_fringe_crosscopy_covariance_interval=[
                    delta**2 * predicted[0] * fringe[0] ** 2,
                    delta**2 * predicted[1] * fringe[1] ** 2,
                ],
                held_covariance_interval=cov,
                held_covariance=float(p[3] - (p[2] + p[3]) * (p[1] + p[3])),
                exact_law_covariance=exact,
            )
        )
    paths = [
        source.LAB / "record_density.json",
        source.LAB / "record_receiver.json",
        Path(__file__),
        Path(source.__file__),
        source.HERE / "measure.py",
    ]
    pending = [native]
    visited = set()
    while pending:
        module = pending.pop()
        file = Path(module.__file__).resolve()
        if file in visited:
            continue
        visited.add(file)
        paths.append(file)
        for item in vars(module).values():
            name = getattr(item, "__file__", None)
            if name:
                child = Path(name).resolve()
                if child.is_relative_to(ROOT) and child.relative_to(ROOT).parts[0] in {
                    "model",
                    "code",
                }:
                    pending.append(item)
    paths = sorted(set(paths))
    return dict(
        scope="Simulated terminal head-magnitude records on committed native stationary sharp classes; shared classical query records, fresh source copies and all zero flags retained.",
        native_classes=sizes,
        third_magnitude_two_counts=totals,
        seed=68243819,
        source_trials=n,
        source_positive_flags=calibration,
        source_probability_interval=interval,
        held_trials_per_pair=n,
        joint_coverage_lower=0.99,
        fringe_prediction_scope="The source-flag coverage is combined with the inherited independent fringe-calibration interval; no combined coverage beyond that experiment's stated error budget is assigned.",
        joint_error_allocation=dict(
            source_Clopper_Pearson=0.001, held_16_cell_Hoeffding=0.009
        ),
        held_cell_half_width=half,
        sha256={
            str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in paths
        },
        pairs=rows,
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    out = run()
    path = source.HERE / "witness_records.json"
    if args.write:
        path.write_text(json.dumps(out, indent=2) + "\n")
    else:
        assert json.loads(path.read_text()) == out
    print(
        "Native shared flags:",
        out["source_trials"],
        "source readings;",
        len(out["pairs"]),
        "held pairs of",
        out["held_trials_per_pair"],
        "trials; joint coverage >=",
        out["joint_coverage_lower"],
    )


if __name__ == "__main__":
    main()
