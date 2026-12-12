"""Resolution of the entropy, output-rate and shell comparisons."""

import argparse
import json
from math import exp, expm1, log1p, pi, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def finite_gap(p, extra, budget):
    x = extra / budget
    if p * x >= 1:
        raise ValueError("The small-displacement bound requires more headroom.")
    return log1p((p**2 * (x**2 + expm1(2 * x) / 2)) / (1 - (p * x) ** 2))


def run():
    out = {}
    for n, experiment in json.loads((HERE / "smooth.json").read_text()).items():
        blank = experiment["blank"]
        source = experiment["readings"]["1"]
        a, b = [sqrt(blank[r]["faces"] * sqrt(3) / (2 * pi)) for r in ("8", "16")]
        table = {}
        for r, size in zip(("8", "16"), ("small", "large"), strict=True):
            s = source[size]
            slope = s["scaled_entropy"] * pi * sqrt(6)
            table[r] = dict(
                entropy_slope=slope,
                half_slope_requires_p_below=2 * exp(1 - slope / 2),
                area_loss_if_calibrated=[
                    slope / d for d in blank[r]["nats_per_chart_area"]
                ],
                gap_at_one_per_thousand=[
                    finite_gap(0.001, s["occupation_step"], N) for N in (1, 2)
                ],
            )
        floor = table["8"]["entropy_slope"]
        out[n] = dict(
            disks=table,
            radii=[a, b],
            flat_minimum_error=3 * (b - a) * floor / (a + b),
            required_integrated_optical_term=1.5 * (b - a) * floor,
        )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    if p.parse_args().verify:
        from .smooth import verify

        verify(run(), json.loads((HERE / "resolution.json").read_text()))
        print("Verified finite limits and the shell bounds.")
    else:
        print(json.dumps(run(), indent=2, allow_nan=False))
