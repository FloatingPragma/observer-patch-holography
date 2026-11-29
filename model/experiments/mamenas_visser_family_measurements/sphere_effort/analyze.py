"""Predict two-reader polarization from public minority-port repair histories."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from model.candidate_laws.mamenas_visser import candidate as law
from .census import BOOKINGS

HERE = Path(__file__).resolve().parent
REPORT = HERE / "results.json"
POPCOUNT = np.array([h.bit_count() for h in range(32)])
# At most 2 sectors x 2 levels x (6 count strata + 1 overall + 1 addressed history)
# for joint clicks and 4 bounded mean-effort intervals.
BOUNDS = 36


def exact(incident):
    density = np.zeros((6, 6), dtype=complex)
    output = np.empty((2, 12, 32))
    active = [law.seam_kraus(edge, np.sqrt(2.0)) for edge in law.LABELLING]
    for sector in range(2):
        density.fill(0)
        density[3 * sector, 3 * sector] = 1
        for port, edges in enumerate(incident):
            for mask in range(32):
                state = density.copy()
                for bit, edge in enumerate(edges):
                    if mask & (1 << bit):
                        state = law.channel(active[edge], state)
                output[sector, port, mask] = np.clip(
                    1 - law.probability(state, density), 0, 1
                )
    return output


def band(hits, exposures):
    if exposures == 0:
        return None
    ci = binomtest(int(hits), int(exposures)).proportion_ci(
        confidence_level=1 - 0.01 / BOUNDS
    )
    return [round(float(ci.low), 9), round(float(ci.high), 9)]


def panel(row):
    n, a, b, both = map(int, row)
    return {
        "exposures": n,
        "reader_A": a,
        "reader_B": b,
        "both": both,
        "both_fraction": both / n if n else None,
        "joint_99pct": band(both, n),
    }


def grouped(labels, trials, hits):
    keys, inverse = np.unique(labels.ravel(), return_inverse=True)
    totals = np.bincount(inverse, trials.ravel(), minlength=len(keys))
    yes = np.bincount(inverse, hits.ravel(), minlength=len(keys))
    if np.any(totals == 0):
        raise ValueError("A calibration bin is absent at level 12")
    return (yes / totals)[inverse].reshape(labels.shape)


def forecasts(fit, held, probabilities):
    sectors, ports, masks = np.indices((2, 12, 32))
    inputs = {
        "count_only": POPCOUNT[masks],
        "sector_and_count": 6 * sectors + POPCOUNT[masks],
        "port_sector_and_mask": 384 * sectors + 32 * ports + masks,
    }
    pred = {
        name: grouped(labels, fit[..., 0], fit[..., 3])
        for name, labels in inputs.items()
    }
    pred["registered_gates_without_a_fit"] = probabilities**2
    n, y = held[..., 0], held[..., 3]
    return {
        name: float((y * (1 - q) ** 2 + (n - y) * q**2).sum() / n.sum())
        for name, q in pred.items()
    }


def run():
    raw = json.loads(BOOKINGS.read_bytes())
    hist = {k: np.array(v["minority_port_histories"]) for k, v in raw["levels"].items()}
    single = exact(raw["incident_seam_indices"])
    exact_rows, observed = {}, {}
    for sector, label in ((0, "vacancy"), (1, "excess")):
        joint = single[sector] ** 2
        exact_rows[label] = {
            "mean_active_turns": 2.5,
            "both": float(joint.mean()),
            "reader_click": float(single[sector].mean()),
            "both_by_active_count": [
                float(joint[:, POPCOUNT == k].mean()) for k in range(6)
            ],
            "port0_only_first_seam_both": float(joint[0, 1]),
            "pinch_control_both": 0.0,
        }
    for level in ("12", "13"):
        observed[level] = {}
        for sector, label in ((0, "vacancy"), (1, "excess")):
            rows = hist[level][sector]
            totals = rows.sum(axis=(0, 1))
            count_rows = [rows[:, POPCOUNT == k].sum(axis=(0, 1)) for k in range(6)]
            active = sum(k * int(r[0]) for k, r in enumerate(count_rows))
            mean = active / totals[0]
            radius = 5 * np.sqrt(np.log(2 * BOUNDS / 0.01) / (2 * totals[0]))
            observed[level][label] = {
                "pooled": panel(totals),
                "active_turns": active,
                "mean_active_turns": float(mean),
                "mean_turns_joint_99pct": [float(mean - radius), float(mean + radius)],
                "by_active_count": [panel(r) for r in count_rows],
                "port0_only_first_seam": panel(rows[0, 1]),
            }
    return {
        "schema": "oph.mv.maintenance.comparison.v1",
        "archive_manifest_sha256": raw["manifest_sha256"],
        "levels_in_raw_counts": list(raw["levels"]),
        "first_sweep_cells_read": sum(20 * 4 ** int(k) for k in raw["levels"]),
        "timing": "Five already-completed internal bookings per port after the initial matching and before any intercell visit",
        "active_booking": "A negative public AB sign selects squared contrast 2; a positive sign selects 0",
        "coverage": "Bonferroni family of 36 two-sided bounds over levels 12 and 13, conditional on enrollments under the independent-draw experiment",
        "computed_probabilities": exact_rows,
        "observer_counts": observed,
        "forecast": {
            "training_level": 12,
            "held_level": 13,
            "held_ports": int(hist["13"][..., 0].sum()),
            "brier_mean_squared_click_error": forecasts(hist["12"], hist["13"], single),
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.check:
        if text != REPORT.read_text():
            raise SystemExit("Forecast replay differs")
        print("Matched all saved effort forecasts and count intervals.")
    else:
        REPORT.write_text(text)
