"""Sensitivity to resampling the trials, not a simultaneous confidence set."""

import json

import numpy as np

from . import infer, records

SEED = 2026122208


def peak(data, rates):
    table = infer.statistics(data, rates, "ready")
    grid = infer.waves(256)
    losses = infer.fit_grid(table, grid, 65)[0]
    j = losses.argmin()
    fine = np.linspace(grid[max(0, j - 1)], grid[min(len(grid) - 1, j + 1)], 121)
    best = int(infer.fit_grid(table, fine, 110)[0].argmin())
    return float(fine[best])


def resample(repeats=512):
    data = records.panel().reshape(-1, 2, 4)
    yes, n = np.sum(records.reference()["counts"], axis=0).T
    rng = np.random.default_rng(SEED)
    values = []
    for _ in range(repeats):
        # Keep each adjacent double/vacancy pair intact. For the other
        # instrument condition on the two nonpayment question totals.
        sample = data[rng.integers(len(data), size=len(data))].reshape(-1, 4)
        ref = rng.binomial(n, yes / n) / n
        rate = infer.estimate(sample)
        angle = peak(sample, rate)
        scale = 2 * np.log(ref[0] / ref[1])
        split = np.log(rate[1] / rate[0])
        values.append(
            [angle, split, scale, angle / scale, split / scale, angle / split]
        )
    a = np.asarray(values)
    keys = (
        "angle",
        "split",
        "scale",
        "angle_per_price",
        "split_per_price",
        "angle_per_split",
    )
    return dict(
        seed=SEED,
        pairs=len(data),
        repeats=repeats,
        percentiles={
            k: np.quantile(v, [0.025, 0.5, 0.975]).tolist()
            for k, v in zip(keys, a.T, strict=True)
        },
        range=[float(a[:, 0].min()), float(a[:, 0].max())],
    )


if __name__ == "__main__":
    print(json.dumps(resample(), indent=2))
