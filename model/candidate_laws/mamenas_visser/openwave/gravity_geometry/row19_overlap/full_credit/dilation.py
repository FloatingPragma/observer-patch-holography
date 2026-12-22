"""Run the registered same-material clock readings and audit the volume protocols."""

import argparse
from hashlib import sha256
import json
import math

import numpy as np

from experiment import BANK, HERE, agreement, paths, registrations, save, turns

SEED = 19190404
N = 65536
GEOMETRY = HERE.parent.parent


def energy_labels(stocks, modes, rng):
    weights = abs(stocks @ modes.conj()) ** 2
    assert np.max(abs(weights.sum(axis=1) - 1)) < 2e-13
    draw = rng.random(len(weights))
    return (
        (draw >= weights[:, 0]).astype(int)
        + (draw >= weights[:, :2].sum(axis=1)).astype(int)
        - 1
    )


def bound_mean(values, calibration, support=1):
    n = len(values)
    mu = float(values.mean())
    width = support * math.sqrt(2 * math.log(2 * 16 / 0.01) / n)
    interval = [max(mu - width, -support), min(mu + width, support)]
    products = [x * y for x in interval for y in calibration["gap_interval"]]
    return {
        "mean": mu,
        "label_interval": interval,
        "ordinary_clock_units": mu * calibration["gap"],
        "ordinary_interval": [min(products), max(products)],
    }


def panel(stocks, frames, modes, tags_true, clocks, epoch, arm):
    rng = np.random.default_rng([SEED, arm, epoch, 2])
    scores = []
    for z in stocks:
        p = agreement(z, z, frames)
        scores.append(rng.binomial(BANK, p) > 192)
    joint = scores[0] & scores[1]
    measured = [energy_labels(z, modes, rng) for z in stocks]
    counts = np.zeros((2, 3, 3), dtype=int)
    np.add.at(counts, (joint.astype(int), measured[0] + 1, measured[1] + 1), 1)
    report = {
        "trials": N,
        "tagged_count": int(joint.sum()),
        "joint_counts": counts.tolist(),
        "scored_endpoint_errors": [
            int(np.sum(s != truth)) for s, truth in zip(scores, tags_true)
        ],
    }
    for name, mask in [("all", np.ones(N, dtype=bool)), ("tagged", joint)]:
        report[name] = [bound_mean(x[mask], c) for x, c in zip(measured, clocks)]
    return report


def collect(arm, frames, modes, gates, clocks, *, seed=SEED, reader=panel):
    weights = np.array([4, 2, 2, 1]) / 9 + (-1, 1)[arm] * np.array([1, -1, -1, 1]) / 24
    src = np.random.default_rng([seed, arm, 0])
    marks = np.random.default_rng([seed, arm, 1])
    words = src.choice(4, N, p=weights)
    line_a = np.array([0, 0, 1, 1])[words]
    line_b = np.array([1, 2, 1, 2])[words]
    stocks = [modes[:, line].T.copy() for line in (line_a, line_b)]
    truth = [line_a == 1, line_b == 1]
    before = reader(stocks, frames, modes, truth, clocks, 0, arm)
    for _ in range(32):
        for z, route in zip(stocks, paths()):
            for edge in route:
                book = marks.integers(0, 2, N, dtype=np.uint8).astype(bool)
                z[book] = z[book] @ gates[edge][0].T
    return [before, reader(stocks, frames, modes, truth, clocks, 32, arm)]


def input_json(path):
    data = path.read_bytes()
    return json.loads(data), sha256(data).hexdigest()


def volume_comparison():
    shell, hf = input_json(
        GEOMETRY / "row26_stationarity/refined_geometry/shell-receipts.json"
    )
    full, hs = input_json(
        GEOMETRY / "row26_stationarity/refined_geometry/first-variation.json"
    )
    a, v = full["area_volume_fixed"]
    for i in ("matched_-1/32", "matched_0", "matched_1/32"):
        assert np.allclose(full["panels"][i]["analytic_area_volume"], [a, v])
    vr = shell["insertion"]["volume_ratio"]
    assert 0.79 < vr < 0.80 and shell["orientation_transfer"]["exact_volume_slope"] == 0
    assert full["all_sixteen_raw_ab_word_probabilities_invariant"]
    return {
        "shell_sha256": hf,
        "six_outcome_sha256": hs,
        "insertion_volume_ratio": vr,
        "shell_volume_choice": shell["proper_volume_assumption"],
        "registered_orientation_transfer": shell["orientation_transfer"],
        "six_output_reference_counts": full["ordinary_modular_score"][
            "reference_counts"
        ],
        "matched_area_volume": [a, v],
        "six_outcome_modular_tangent": full["ordinary_modular_score"]["exact_tangent"],
        "entropy_secant_measured": full["observed_finite_entropy_secant"],
        "entropy_secant_99": full["simultaneous_99_secant"],
    }


def run():
    meter, h = input_json(GEOMETRY / "native_signal/cap-meter.json")
    assert meter["seam"] == [0, 5]
    clocks = meter["local_clocks"]
    frames, modes, _ = registrations()
    gates = turns()
    ref_rng = np.random.default_rng([SEED, 2, 77])
    reference = []
    for i in range(3):
        labels = energy_labels(np.tile(modes[:, i], (N, 1)), modes, ref_rng)
        reference.append(np.bincount(labels + 1, minlength=3).tolist())
        assert np.all(labels == i - 1)
    raw = [collect(arm, frames, modes, gates, clocks) for arm in (0, 1)]
    comparison = []
    for epoch in (0, 1):
        arms = [raw[k][epoch] for k in (0, 1)]
        contrasts = []
        for j in (0, 1):
            lo, hi = [p["all"][j] for p in arms]
            delta = hi["ordinary_clock_units"] - lo["ordinary_clock_units"]
            ci = [
                hi["ordinary_interval"][0] - lo["ordinary_interval"][1],
                hi["ordinary_interval"][1] - lo["ordinary_interval"][0],
            ]
            assert ci[0] < 0 < ci[1]
            contrasts.append({"estimate": delta, "interval": ci})
        for a in arms:
            for m in a["tagged"]:
                assert m["ordinary_interval"][0] <= 0 <= m["ordinary_interval"][1]
            assert sum(a["scored_endpoint_errors"]) <= 1
        comparison.append(
            {
                "clock_contrasts": contrasts,
                "tagged_counts": [p["tagged_count"] for p in arms],
            }
        )
    return {
        "design_sha256": sha256((HERE / "DILATION_DESIGN.md").read_bytes()).hexdigest(),
        "meter_sha256": h,
        "n": N,
        "seed": SEED,
        "epochs": [0, 32],
        "reference_line_counts": reference,
        "all_histograms_index": [
            "observer tag 0 or 1",
            "port 0 label -1, 0, +1",
            "port 5 label -1, 0, +1",
        ],
        "clocks": [{k: c[k] for k in ("gap", "gap_interval")} for c in clocks],
        "ordinary_interval_joint_coverage_at_least": 0.98,
        "arms": raw,
        "comparisons": comparison,
        "independent_volume_and_energy_receipts": volume_comparison(),
        "finite_examples_at_normalized_V_and_E0_1": {
            "dust": {"E1": 1, "p": 0, "rho_plus_3p_at_V0": 1},
            "finite_tension": {"E1": "5/3", "p": "-2/3", "rho_plus_3p_at_V0": -1},
        },
    }


if __name__ == "__main__":
    c = argparse.ArgumentParser(description=__doc__)
    c.add_argument("--write", action="store_true")
    result = run()
    save("dilation-readings.json", result, c.parse_args().write)
    for epoch, r in zip(result["epochs"], result["comparisons"]):
        print(
            "clock age",
            epoch,
            "tagged words",
            r["tagged_counts"],
            "clock contrasts",
            r["clock_contrasts"],
        )
    print(
        "shell insertion volume ratio",
        result["independent_volume_and_energy_receipts"]["insertion_volume_ratio"],
    )
