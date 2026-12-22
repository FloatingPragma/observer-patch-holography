"""Compare polarization-accessible horizon pixels with the weighted DESI release."""

import argparse
import gzip
import hashlib
import json
import math

import numpy as np

from measure import HERE, require


def run():
    packet = HERE.parents[2] / "row_28" / "submission"
    config = json.loads((packet / "inputs.json").read_bytes())
    columns = packet / "inputs-desi.txt.gz"
    with gzip.open(columns, "rb") as stream:
        _, weight, h0, omega = np.loadtxt(stream).T
    c, mpc = 299792458, 3.0856775814913673e22
    x = 3 * omega * (h0 * 1000 / mpc * float(config["planck_length_m"]) * 1e61 / c) ** 2
    order = np.argsort(x)
    cum = np.cumsum(weight[order])
    q = x[order][np.searchsorted(cum, np.array([0.025, 0.975]) * cum[-1])]
    mean = np.average(x, weights=weight)
    sd = math.sqrt(np.average((x - mean) ** 2, weights=weight))
    whole = 3 * math.pi * 1e122 / (5 * float(config["pixel"]) * 4**202)
    band = 1 - whole / q
    corrected = whole / (1 - 1 / 8)
    cells = 20 * 4**202
    # E[I_i] = 1/8. Two different nonadjacent cell indicators are independent.
    # Adjacent cells share one mismatch bit, hence E[I_i I_j] = 1/32.
    var_fraction = (5 / 32) / cells
    require(
        band[1] < 1 / 8, "The accessible-pixel correction is compatible with the band"
    )
    delta = 1 / 8 - band[1]
    chebyshev = var_fraction / delta**2
    native = json.loads((HERE / "results.json").read_bytes())["surveys"]
    held = {}
    for name in ("12", "13"):
        fraction = native[name]["fraction"]
        lo, hi = native[name]["joint_99_interval"]
        held[name] = {
            "projected_amplitude_if_fraction_transfers": whole / (1 - fraction),
            "projected_band": [whole / (1 - lo), whole / (1 - hi)],
            "minimal_excluded_fraction_exceeds_posterior_ceiling": bool(lo > band[1]),
        }
    require(
        all(
            data["minimal_excluded_fraction_exceeds_posterior_ceiling"]
            for data in held.values()
        ),
        "A held projection overlaps the released interval",
    )
    return {
        "units": "1e122 times Lambda times Planck length squared",
        "rows": len(x),
        "weight": int(weight.sum()),
        "posterior_mean": mean,
        "posterior_sd": sd,
        "weighted_95_interval": list(q),
        "whole_screen": whole,
        "loss_fraction_needed_at_mean": 1 - whole / mean,
        "loss_fraction_for_95_interval": list(band),
        "isolation_fraction_mean": 1 / 8,
        "amplitude_at_mean_loss": corrected,
        "whole_offset_posterior_sd": (whole - mean) / sd,
        "at_mean_loss_offset_posterior_sd": (corrected - mean) / sd,
        "variance_of_isolated_fraction": var_fraction,
        "probability_bound_enough_accessible_pixels_under_source_preparation": chebyshev,
        "held_if_transferred": held,
        "posterior_columns_sha256": hashlib.sha256(columns.read_bytes()).hexdigest(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    target = HERE / "sky.json"
    if args.write:
        serialized = json.dumps(result, indent=2) + "\n"
        with target.open("x") as stream:
            stream.write(serialized)
    else:
        require(
            result == json.loads(target.read_bytes()),
            "Accessible-pixel calculation changed",
        )
    print(
        "Posterior SD offsets (whole, accessible at mean loss):",
        result["whole_offset_posterior_sd"],
        result["at_mean_loss_offset_posterior_sd"],
    )
