"""Predict four held remote time distributions from the independently released source pairs."""

import argparse
import json
import math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
TIMEOUT = 257
BASELINE = np.array([4, 2, 2, 1]) / 9
TRANSFER = np.array([1, -1, -1, 1]) / 24
FAMILY = 64


def dkw(n):
    return math.sqrt(math.log(2 * FAMILY / 0.01) / (2 * n))


def distribution(times):
    return np.bincount(times, minlength=TIMEOUT + 1).cumsum() / len(times)


def median_band(cdf, radius):
    if radius >= 0.5:
        return [0, TIMEOUT]
    return [int(np.searchsorted(cdf, p)) for p in (0.5 - radius, 0.5 + radius)]


def readings(raw, cells, destination):
    r = raw[:, 2:].reshape(-1, 8, cells).astype(int)
    early, late = r[:, 6, destination], r[:, 7, destination]
    assert np.all(late >= early)
    duration = np.where(late < TIMEOUT, late - early, TIMEOUT)
    return {
        "first_internal": r[:, 0, destination],
        "polarimeter_a": r[:, 4, destination],
        "polarimeter_b": r[:, 5, destination],
        "duration_8_to_32": duration,
    }


def reduce():
    room = json.loads((HERE / "local_calibrations.json").read_text())["rooms"][0]
    with np.load(HERE / "local_calibrations.npz") as z:
        raw = [z[f"calibrated_cap_{i}"] for i in range(4, 10)]
    results = [readings(a, len(room["cell_ids"]), room["receiver"]) for a in raw]
    for label in range(4):
        assert np.all(raw[label][:, 0] == label)
    output = {}
    for clock in results[0]:
        x = [r[clock] for r in results]
        pure = np.array([distribution(a) for a in x[:4]])
        arms = []
        matched_cdfs = []
        for idx, weight in enumerate(
            (BASELINE - TRANSFER, BASELINE + TRANSFER), start=4
        ):
            obs = distribution(x[idx])
            model = weight @ pure
            available = x[idx][x[idx] < TIMEOUT]
            complete_cdf = distribution(available)
            # A mixture of calibrated CDFs has the weighted sum of their uniform errors.
            radius = dkw(len(x[idx])) + sum(
                w * dkw(len(draws)) for w, draws in zip(weight, x[:4], strict=True)
            )
            delta = float(np.max(abs(obs - model)))
            assert delta < radius
            categories = []
            # Both arms use the same ordinary source mixture over the three bright lines.
            # The double-middle source is quiet throughout. Its mass is reported as a timeout.
            assert np.all(x[idx][raw[idx][:, 0] == 2] == TIMEOUT)
            standardized = np.zeros(TIMEOUT + 1)
            uncertainty = 0.0
            for label, w in zip((0, 1, 3), np.array([4, 2, 1]) / 7, strict=True):
                sample = x[idx][(raw[idx][:, 0] == label) & (x[idx] < TIMEOUT)]
                cdf = distribution(sample)
                standardized += w * cdf
                uncertainty += w * dkw(len(sample))
                categories.append(
                    dict(
                        label=label,
                        completed=len(sample),
                        median=int(np.searchsorted(cdf, 0.5)),
                    )
                )
            matched_cdfs.append(standardized)
            arms.append(
                dict(
                    launches=len(x[idx]),
                    completed=len(available),
                    timeouts=len(x[idx]) - len(available),
                    largest_forecast_cdf_error=delta,
                    simultaneous_99_uniform_allowance=radius,
                    per_time_median=int(np.searchsorted(complete_cdf, 0.5)),
                    median_interval=median_band(complete_cdf, dkw(len(available))),
                    matched_bright_median=int(np.searchsorted(standardized, 0.5)),
                    matched_median_interval=median_band(standardized, uncertainty),
                    conditional_labels=categories,
                    observed_histogram={
                        str(t): int(k)
                        for t, k in enumerate(
                            np.bincount(x[idx], minlength=TIMEOUT + 1)
                        )
                        if k
                    },
                )
            )
        output[clock] = dict(
            low_transfer=arms[0],
            high_transfer=arms[1],
            matched_cdf_difference=float(
                np.max(abs(matched_cdfs[1] - matched_cdfs[0]))
            ),
        )
    return dict(
        source_cell=room["cell_ids"][room["source"]],
        receiver_cell=room["cell_ids"][room["receiver"]],
        service_horizon=TIMEOUT - 1,
        simultaneous_failure_probability=0.01,
        clocks=output,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    options = cli.parse_args()
    result = json.loads(
        json.dumps(reduce()), parse_float=lambda v: float(f"{float(v):.10g}")
    )
    path = HERE / "collar-timing.json"
    if options.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(path.read_text())
    for key, row in result["clocks"].items():
        print(
            key,
            [
                (
                    arm["completed"],
                    arm["per_time_median"],
                    arm["median_interval"],
                    arm["largest_forecast_cdf_error"],
                )
                for arm in (row["low_transfer"], row["high_transfer"])
            ],
        )
