"""Can a v4 neutral clock carry the blank correlation required by the beam?

Reanalyse the fixed field-zero pilot responses and the matched-mode forecast.
No new trials. Conditional ensembles are sharp controls on unknown joint data.
"""

import json
from itertools import combinations
from math import log

import numpy as np

from .beam_patch import D
from .registration import HERE, digest
from .six_cuts import MANIFEST, PIN

G = D / "row_26"
INPUTS = (
    D / "row_28/pair_chart.json",
    G / "harmonic_stress.json",
    G / "null_beam.json",
    G / "matched_count.json",
    G / "area_counts.json",
    HERE / "crossed_beams.json",
)
BLANK = np.array([0.5, 0.0, 0.0, 0.0])
TARGET = np.array([1, 0, 0, 0])


def bank(data):
    panels = {**data["pairs"], "24": data["third"]["0"]}
    return {
        f"{key}@{n}": np.array(y[:4])
        for key, p in panels.items()
        for n, y in zip(p["writes"], p["columns"], strict=True)
    }


def estimator(rates):
    """Minimum number of settings and earliest positive mixture in this bank."""
    labels = sorted(rates, key=lambda tag: int(tag.split("@")[1]))
    rows = np.array([rates[key] for key in labels])
    assert len(labels) == 20
    triplets = np.array(list(combinations(range(20), 3)))
    least = np.linalg.svd(rows[triplets, 1:], compute_uv=False)[:, -1].min()
    assert least > 3.4e-7
    earlier = np.array([int(label.split("@")[1]) < 6 for label in labels])
    assert earlier.sum() == 4
    before = np.linalg.solve(rows[earlier].T, TARGET)
    assert min(before) < -0.001
    i = [labels.index(x) for x in ["02@2", "24@3", "45@4", "02@6"]]
    w = np.linalg.solve(rows[i].T, TARGET)
    assert min(w) > 0 and max(abs(w @ rows[i] - TARGET)) < 1e-14
    return {
        "minimum_triple_singular": float(least),
        "earlier_signed_weights": before.tolist(),
        "settings": [labels[k] for k in i],
        "probabilities": (w / w.sum()).tolist(),
        "multiplier": float(w.sum()),
        "third_write_worst_error": float(
            np.linalg.norm(rates["24@3"][1:]) / rates["24@3"][0]
        ),
    }


def condition(X, q, rates):
    empty = (BLANK - q * X) / (1 - q)
    for m, *v in (X, empty):
        assert np.linalg.norm(v) <= m + 1e-15 and m <= 1

    def readings(x):
        return {
            key: float(rates[key] @ x) for key in ("24@3", "24@5", "02@18", "45@14")
        }

    slope = float((X[0] - 0.5) / (1 - q))
    return {
        "click_word": X.tolist(),
        "empty_word": empty.tolist(),
        "click_conditioned": readings(X),
        "empty_conditioned": readings(empty),
        "active_click_minus_empty": slope,
    }


def held(grid, model, rates):
    # Two opposed observed positions at equal delay. Retain the complete
    # four-vector on each. Neither carries a sector-weight difference.
    points = np.array(grid["settings"])[[0, 2], [2, 0]]
    unit = np.sqrt(
        np.array(model["gain_coefficients"])[0] ** 2
        - np.linalg.norm(np.array(model["gain_coefficients"])[1:]) ** 2
    )
    assert abs(unit - 1) < 1e-13
    assert np.all(points[:, 0] == 0.5)
    labels = ("24@5", "02@18", "45@14")
    outcomes = points @ np.stack([rates[k] for k in labels]).T
    assert abs(outcomes[1, 0] - outcomes[0, 0]) < 1e-12
    assert abs(outcomes[1, 1] - outcomes[0, 1]) > 0.01
    return {k: v.tolist() for k, v in zip(labels, outcomes.T, strict=True)}


def make():
    pair, model, beam, mode, area, grid = [
        json.loads(path.read_bytes()) for path in INPUTS
    ]
    assert digest(MANIFEST) == PIN
    for data in (pair, model, beam, mode, area, grid):
        assert data["group"] == 4077605815 and data["manifest_sha256"] == PIN
    assert mode["beam_sha256"] == area["source_sha256"] == digest(INPUTS[2])
    assert pair["fields"] == [0, -1]
    rates = bank(pair)
    E = rates["24@5"]
    k = E[0]
    assert (
        np.max(abs(E / np.sqrt(k * k - E[1:] @ E[1:]) - model["gain_coefficients"]))
        < 1e-12
    )
    r = np.linalg.norm(E[1:])
    p = k / 2
    matched = area["matched_click"]
    q = matched["reference_click_probability"]
    need = matched["gap_empty_minus_click_nats"]
    assert 0 < q < 0.25
    for arm, target in zip(mode["views"], area["views"], strict=True):
        assert arm["speed"] == target["speed"]
        assert (
            abs(-target["required_eta_area_slope"] / arm["click_slope"] - need) < 1e-12
        )
    axis = E[1:] / r
    lo, hi = p / (k + r), p / (k - r)
    assert 0 < lo < 0.5 < hi < 1
    controls = {}
    for key, x in [
        ("independent", BLANK),
        ("unchanged_fifth_min", np.r_[lo, lo * axis]),
        ("unchanged_fifth_max", np.r_[hi, -hi * axis]),
        ("fifth_min", np.zeros(4)),
        ("fifth_max", np.r_[1, axis]),
    ]:
        controls[key] = condition(x, q, rates)
        if "unchanged" in key:
            assert abs(float(x @ E) - p) < 1e-14
    return {
        "scope": "Ideal v4 neutral clock. Conditional matched-mode forecast on three fixed diamonds, separate from the six cones. No joint area record.",
        "manifest_sha256": PIN,
        "group": pair["group"],
        "input_sha256": {x.name: digest(x) for x in INPUTS},
        "matched_click_probability": q,
        "gap_required_nats": need,
        "fifth_blank": p,
        "fifth_active_spectrum": [float(k - r), float(k + r)],
        "least_singular_24": float(
            np.linalg.svd(
                np.stack([rates[f"24@{i}"] for i in (3, 5, 7, 9)]), compute_uv=False
            )[-1]
        ),
        "minimum_reader_range_nats": {
            "fifth": float(need * (1 - q) / (k + r - p)),
            "centre": 2 * (1 - q) * need,
            "centre_if_fifth_independent": float(need * (1 - q) / (hi - 0.5)),
        },
        "log_rank_max_gap_nats": log(2) * 0.5 / (1 - q),
        "controls": controls,
        "held_same_delay": held(grid, model, rates),
        "one_extra_joint_frequency": estimator(rates),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
