"""Finite comparison of the calibrated pair and three-holder entropy changes."""

from itertools import product
import json
from pathlib import Path

import numpy as np

from . import patch_charge as c, patch_exterior as e

OUT = Path(__file__).with_suffix(".json")
AGES = np.array([4, 3, 3, 4]) / 14
ERROR = 0.0001


def decode(two, four):
    p = 3 - 4 * two
    m = (49 + 30 * p - 80 * four) / 39
    return np.array([1 - m, (c.HIGH * m - p) / c.R, (p - c.LOW * m) / c.R]), np.array(
        [1 - p, p]
    )


def cross(x, base, ranks):
    return float(-x @ np.log(base / ranks))


def interval(two, four):
    """Bounds on twice pair entropy minus whole entropy from exterior reports."""
    w, p = decode(two, four)
    lower, upper = [], []
    for u, v in product((-ERROR, ERROR), repeat=2):
        y, q = decode(two + u, four + v)
        assert min(*y, *q) > 0
        lower.append(2 * cross(q, q, [6, 3]) - cross(y, w, c.RANKS))
        upper.append(2 * cross(q, p, [6, 3]) - cross(y, y, c.RANKS))
    return min(lower) - 1e-12, max(upper) + 1e-12


def stationary(weights, ref, branches, visits):
    rho = sum(x * b for x, b in zip(weights, branches, strict=True))
    two, four, six = e.repeats(rho, visits, 0)
    w, p = decode(two, four)
    np.testing.assert_allclose(w, weights, atol=2e-14, rtol=0)
    p0 = ref @ c.SPECTRUM
    whole = cross(w, w, c.RANKS) - cross(ref, ref, c.RANKS)
    baseline = np.array([1 - p0, p0])
    pair = cross(p, p, [6, 3]) - cross(baseline, baseline, [6, 3])
    return dict(
        outside_0=[two, four, six],
        weights=w.tolist(),
        pair_change=pair,
        whole_change=whole,
        allowance=2 * pair - whole,
    )


def control(ref, branches, f, q, x, y):
    """Hold every branch reading fixed and vary the sign odds at resolved ages."""
    rho = sum(x * b for x, b in zip(ref, branches, strict=True))
    rho += (x - q) / (128 * c.d.NORM)
    assert np.linalg.eigvalsh(rho).min() > -1e-14
    out = []
    for _ in AGES:
        out.append([c.a.mean(rho, op) for op in (x, y)])
        rho = f @ rho @ f.conj().T
    p = np.array(out)
    p0 = ref @ c.SPECTRUM
    loss = AGES @ (p * np.log(p / p0) + (1 - p) * np.log((1 - p) / (1 - p0)))
    return dict(age_odds=p.tolist(), lost_if_pooled=loss.tolist(), whole_change=0.0)


def run():
    visits = c.a.layer_matrices()
    f, q, x, y = c.d.setup(visits)
    branches = list(c.d.branches(f))
    _, ref = c.prepare()
    uniform = c.RANKS / 26
    h = 4 / (13 * c.HIGH)
    rival = 0.1 * uniform + 0.9 * np.array([1 - h, 0, h])
    rows = {
        name: stationary(w, ref, branches, visits)
        for name, w in [
            ("reference", ref),
            ("uniform", uniform),
            ("same_adjacent", rival),
        ]
    }
    lo, hi = interval(*rows["reference"]["outside_0"][:2])
    for name in ("uniform", "same_adjacent"):
        row = rows[name]
        a, b = interval(*row["outside_0"][:2])
        row["allowance_interval"] = [a - hi, b - lo]
    return dict(
        source=c.a.check_chart(),
        supplied_rate_error=ERROR,
        stationary=rows,
        coherent_control=control(ref, branches, f, q, x, y),
        physical_area=None,
        proper_volume=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
