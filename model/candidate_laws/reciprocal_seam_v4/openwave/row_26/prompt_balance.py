"""Test one inverse transmission scale against both entropy comparisons."""

import json
from math import sqrt
from pathlib import Path

import numpy as np

from . import patch_charge as c, patch_balance as b, finite_surplus as f
from ..consensus import volume_response as v
from . import patch_exterior as e

OUT = Path(__file__).with_suffix(".json")


def measure(rho, visits):
    # All twelve rays, on separate copies at each age.
    rows = []
    for _ in b.AGES:
        readings = []
        for j in [0, 1]:
            rates = v.detect(c.a.pair(rho, j), j, visits)
            np.testing.assert_allclose(rates[:-1, 0], rates[:-1, 1], atol=1e-13, rtol=0)
            readings.append(1.5 * (rates[-1, 1] - rates[-1, 0]))
        rows.append(readings)
        for gate in visits:
            rho = gate @ rho @ gate.conj().T
    return np.array(rows)


def run():
    visits = c.a.layer_matrices()
    cycle, q, x, _ = c.d.setup(visits)
    branches = list(c.d.branches(cycle))
    _, w = c.prepare()
    calibration = e.run()["reference"][0]["exterior"]
    s = calibration["log_ratio"]
    p0 = calibration["predicted_inner_odd"]
    # Neither held-trial entropy nor any measured gravitational response enters.
    scale = s * (1 + 3 * p0) ** 2 / 24
    ref = sum(t * d for t, d in zip(w, branches, strict=True))
    receipt = f.run()
    rb = b.run()
    rows = {}
    for name in ("reference", "uniform", "same_adjacent", "coherent"):
        if name == "coherent":
            rho = ref + (x - q) / (128 * c.d.NORM)
            delta = 0.0
        else:
            rho = sum(
                t * d for t, d in zip(receipt[name]["inferred"], branches, strict=True)
            )
            delta = rb["stationary"][name]["whole_change"]
        trials = measure(rho, visits)
        pooled = b.AGES @ trials
        val = float((scale / pooled).sum())
        p = c.a.mean(rho, q)
        np.testing.assert_allclose(pooled, (1 + 3 * p) / 8, atol=1e-13, rtol=0)
        score = val - 16 * scale / (1 + 3 * p0)
        rows[name] = dict(
            contrasts_by_age=trials.tolist(),
            pooled_A_B=pooled.tolist(),
            q=p,
            indicator=val,
            change=score,
            entropy_gain=delta,
            residual=score + delta,
            inverse_before_pooling=scale * float((b.AGES @ (1 / trials)).sum()),
        )
    ratio = rows["uniform"]["indicator"] / rows["reference"]["indicator"]
    return dict(
        source=receipt["source"],
        per_contact_scale=scale,
        quadratic_margin=4 - 6 * s,
        trials=rows,
        if_inverse_is_proper_area_at_equal_volume_from_flat=dict(
            area_ratio=ratio,
            radius_ratio=sqrt(ratio),
            volume_over_euclidean=ratio ** (-1.5),
            upper_bound_on_min_radial_rate=ratio**1.5,
            upper_bound_on_min_f=ratio**3,
            if_nonnegative_mass_min_distance_ratio=sqrt(ratio)
            * (2 + ratio ** (-1.5))
            / 3,
        ),
        independent_area_calibration=None,
        proper_volume=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
