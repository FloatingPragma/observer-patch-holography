"""Check if the whole and half-patch inputs could summarize one coin journal."""

import json
from unittest.mock import patch

import numpy as np

from model.candidate_laws.hush import coins, law, observers


class _FirstFit(Exception):
    """Stop after inspecting the first pre-fit inputs, before fitting any model."""


def audit():
    """Measure a linear identity independent of any wave or noise model."""
    s = law.settle_sphere(2, 1802)
    region = observers.K.Patch(s, 0)
    centres = region.X[region.hop <= max(1, region.inradius - 3)]
    right = centres[:, 0] >= np.median(centres[:, 0])
    n0, n1 = int((~right).sum()), int(right.sum())
    if min(n0, n1) == 0:
        raise ValueError("The control requires both halves.")
    group = [("all", 0), ("half0", 0), ("half1", 0)]
    result = dict(level=2, seed=1802, noise_seed=7, dwells=10**13, sizes=[n0, n1])

    def discrepancy(whole, left, right):
        return whole - (n0 * left + n1 * right) / (n0 + n1)

    def inspect(obs, keys, classes, tm, ts, mode):
        # At distance zero both endpoints are the same centre. Its contribution
        # occurs in exactly one half and once in the full average.
        delta = discrepancy(*(classes[key][0] for key in group))
        result["max_weight_error"] = float(np.abs(delta).max())
        if result["max_weight_error"] > 1e-12:
            raise ValueError("Pooling weights no longer implement this comparison.")
        records = []
        for i, lag in enumerate(ts):
            # Odd lags use kick-probe, even lags use probe-probe.
            values = [float(obs[key][int(lag % 2)][i]) for key in group]
            records.append(dict(lag=int(lag), values=values, gap=discrepancy(*values)))
        result["first_two"] = records[:2]
        result["max_input_error"] = max(abs(row["gap"]) for row in records)
        result["consistent_to_1e_minus_10"] = result["max_input_error"] <= 1e-10
        raise _FirstFit

    with patch.object(observers, "fit", inspect):
        try:
            observers.campaign(
                s,
                np.sqrt(0.01 / observers.N_PER_G2),
                coins.coin_unit(s),
                dwells=(result["dwells"],),
                seed=result["noise_seed"],
            )
        except _FirstFit:
            return result
    raise RuntimeError("Campaign never reached the fit.")


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, allow_nan=False))
