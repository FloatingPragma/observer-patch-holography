"""Meter a controller work quantum on the uncompensated volume preparations."""

import argparse
import gzip
from hashlib import sha256
from importlib import import_module
import json
from math import log, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "row19_overlap" / "equilibrium_charge"
STORES = HERE.parents[2] / "observer_atlas" / "smart_batch" / "ow-26.json.gz"
RECEIPT = HERE / "control-work.json"
OUTCOMES = [("ordinary_veto", 0, 0)] + [
    (family, sign, kept)
    for family in ("matched", "crossing")
    for sign in (-1, 1)
    for kept in (0, 1)
]
WORK_FLAGS = [("matched", sign, 1) for sign in (1, -1)]
SEEDS = (302619, 302633)
STARTS = 2**38
CLOCK_STARTS = 2**27
EXPOSURE = 16
QUANTUM = 1 / 16
FAILURE = 0.005


def source_bench():
    sys.path.insert(0, str(SOURCE))
    try:
        return import_module("experiment")
    finally:
        sys.path.remove(str(SOURCE))


def outcome_law(bench, panel):
    source, a, b = (panel[k] for k in ("source", "a", "b"))
    past = bench.ORDINARY_GATE / len(bench.ORDINARY_GATE)
    law = [1 - past.sum()]
    retained = np.zeros_like(past)
    for strength, mean, offset in (
        (a, bench.MATCHED, bench.RHO),
        (b, bench.CROSSING, 0),
    ):
        positive = np.full(len(past), 0.5) if source == "fair_sign" else (7 + mean) / 12
        for sign, sign_law in ((-1, 1 - positive), (1, positive)):
            subset = past * sign_law / 2
            retention = 0.5 + strength * (6 * sign - 1 - offset)
            accepted = subset * retention
            retained += accepted
            law.extend((float((subset - accepted).sum()), float(accepted.sum())))
    law = np.asarray(law)
    np.testing.assert_allclose(law.sum(), 1, atol=2e-14, rtol=0)
    raw = np.asarray(panel["retained"]) / sum(panel["before"])
    # The archive independently binned every retained sector word.
    np.testing.assert_allclose(retained, raw, atol=5e-7, rtol=0)
    return law


def acquire(rng, law, allowance):
    counts = rng.multinomial(STARTS, law)
    accepted = sum(
        count for count, event in zip(counts, OUTCOMES, strict=True) if event[2]
    )
    p_accept = accepted / STARTS
    # The work standard has two two-level ladders with one quantum initially
    # in the supply. The flag controls an energy-preserving exchange.
    zero, one = np.eye(2, dtype=int)
    initial = np.kron(one, zero)
    exchange = np.eye(4, dtype=int)[[0, 2, 1, 3]]
    supply = np.array([0, 0, 1, 1])
    receiver = np.array([0, 1, 0, 1])
    assert np.array_equal((supply + receiver) @ exchange, supply + receiver)
    initial_levels = (supply @ initial, receiver @ initial)
    switched = exchange @ initial
    final_levels = (supply @ switched, receiver @ switched)
    outputs = []
    for flag in WORK_FLAGS:
        paid = int(counts[OUTCOMES.index(flag)])
        lost = paid * int(initial_levels[0] - final_levels[0])
        moved = paid * int(final_levels[1] - initial_levels[1])
        assert moved == lost
        # Supply loss and detector gain are read on the same two-point ladder.
        ratio = moved / accepted
        p_moved = moved / STARTS
        low = max(0.0, p_moved - allowance) / (p_accept + allowance)
        high = (p_moved + allowance) / (p_accept - allowance)
        outputs.append(
            {
                "supply_rungs_lost": lost,
                "receiver_rungs_gained": moved,
                "per_emitted_word": ratio,
                "ratio_bounds": [low, high],
            }
        )
    return {
        "joint_gate_counts": counts.tolist(),
        "accepted": int(accepted),
        "paid_arms": outputs,
    }


def calibrate(rng, allowance):
    amplitude = np.exp(1j * EXPOSURE * QUANTUM)
    plus = rng.binomial(
        CLOCK_STARTS, (1 + np.array([amplitude.real, amplitude.imag])) / 2
    )
    measured = 2 * plus / CLOCK_STARTS - 1
    angle = np.angle(complex(*measured)) / EXPOSURE
    radius = 4 * allowance / EXPOSURE
    return {
        "plus": plus.tolist(),
        "gap": angle,
        "gap_interval": [angle - radius, angle + radius],
    }


def difference(a, b):
    return [a[0] - b[1], a[1] - b[0]]


def run():
    bench = source_bench()
    raw = json.loads(gzip.decompress(bench.RAW.read_bytes()))
    volume_path = SOURCE / "results.json"
    geometry = json.loads(volume_path.read_text())
    stores = json.loads(gzip.decompress(STORES.read_bytes()))["result"]
    assert stores["source_sha256"] == sha256(bench.RAW.read_bytes()).hexdigest()
    panels = {p["a"]: p for p in raw["panels"] if p["source"] == "free_volume"}
    panels[0] = next(p for p in raw["panels"] if p["source"] == "ordinary")
    volume = {
        p["a"]: p["volume"]
        for p in geometry["contrasts"]
        if p["source"] == "free_volume"
    }
    allowance = sqrt(log(256 / FAILURE) / (2 * STARTS))
    clock_allowance = sqrt(log(256 / FAILURE) / (2 * CLOCK_STARTS))
    laboratories = []
    exact = {a: outcome_law(bench, sample) for a, sample in panels.items()}
    for seed, prior in zip(SEEDS, stores["stations"], strict=True):
        rng = np.random.default_rng(seed)
        clock = calibrate(rng, clock_allowance)
        acquisitions = {
            a: acquire(rng, expected, allowance)
            for a, expected in sorted(exact.items())
        }
        for a, sample in acquisitions.items():
            assert (
                np.max(abs(np.asarray(sample["joint_gate_counts"]) / STARTS - exact[a]))
                < allowance
            )
        slopes = []
        for a in (1 / 64, 1 / 32):
            dv = difference(volume[a]["interval"], volume[-a]["interval"])
            assert dv[0] > 0
            store = {
                p["strength"]: p["store_sum_change_interval"]
                for p in prior["arms"]
                if p["source"] == "free_volume"
            }
            store_span = difference(store[a], store[-a])
            controls = []
            for left, right in zip(
                acquisitions[a]["paid_arms"], acquisitions[-a]["paid_arms"], strict=True
            ):
                dw = difference(left["ratio_bounds"], right["ratio_bounds"])
                w = np.outer(dw, clock["gap_interval"])
                total = [w.min() + store_span[0], w.max() + store_span[1]]
                pressure = np.outer(-np.asarray(total), 1 / np.asarray(dv))
                controls.append(
                    {
                        "metered_control_work_difference": [
                            float(w.min()),
                            float(w.max()),
                        ],
                        "negative_work_slope_bounds": [
                            float(pressure.min()),
                            float(pressure.max()),
                        ],
                    }
                )
            assert (
                controls[0]["negative_work_slope_bounds"][1]
                < 0
                < controls[1]["negative_work_slope_bounds"][0]
            )
            slopes.append(
                {
                    "absolute_source_strength": a,
                    "clock_volume_difference": dv,
                    "store_work_difference": store_span,
                    "controls": controls,
                }
            )
        laboratories.append(
            {
                "seed": seed,
                "receiver_energy_calibration": clock,
                "sources": acquisitions,
                "slopes": slopes,
            }
        )
    return {
        "source_record_sha256": sha256(bench.RAW.read_bytes()).hexdigest(),
        "volume_record_sha256": sha256(volume_path.read_bytes()).hexdigest(),
        "store_record_sha256": sha256(STORES.read_bytes()).hexdigest(),
        "starts_per_bank": STARTS,
        "calibration_starts": CLOCK_STARTS,
        "event_order": OUTCOMES,
        "work_flags": WORK_FLAGS,
        "laboratories": laboratories,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(run(), sort_keys=True)
    rounded = json.loads(raw, parse_float=lambda x: float(f"{float(x):.10g}"))
    output = json.dumps(rounded, indent=2) + "\n"
    if args.write:
        RECEIPT.write_text(output)
    elif output != RECEIPT.read_text():
        raise ValueError("Control work records differ from the receipt")
    print("Verified opposite metered work slopes on the original volume arms.")
