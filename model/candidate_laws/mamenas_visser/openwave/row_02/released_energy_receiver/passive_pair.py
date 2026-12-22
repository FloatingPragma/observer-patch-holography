"""Meter a fixed contact on opposite-winding pairs from held releases."""

import argparse
import gzip
from hashlib import sha256
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ..cyclic_drive_work import measure as grating
from ..cyclic_optical_recoil import measure as optics
from ..extended_cyclic_recoil import extended
from ..gateway_optical import source
from . import measure as release


RECEIPT = Path(__file__).with_name("passive-pair.json")
SEEDS = (230219, 230233)
PERIODS = (64, 192, 512)
COUPLING = 1 / 128
DETUNING = 1 / 16
ARMS = ("fixed_resonant", "contact_cut", "detuned")
TOL = 2e-11


def line(gap, winding):
    frequencies, _ = extended.free_lines(gap, winding)
    np.testing.assert_allclose(frequencies[0, 1], frequencies[2, 1], atol=TOL, rtol=0)
    return float(frequencies[0, 1])


def measured_frequency(rng, frequency):
    record = optics.frequency(rng, lambda t: np.exp(1j * frequency * t), 1.0)
    short, long = (
        np.angle(
            complex(
                *(
                    (np.array(record["reads"][str(t)])[:, 1:] @ [1, -1])
                    / optics.CLOCK_SHOTS
                )
            )
        )
        for t in (1, 16)
    )
    periods = round((16 * short - long) / (2 * pi))
    return {"quadratures": record, "frequency": float((long + 2 * pi * periods) / 16)}


def contact(delta_energy, receiver_gap, coupling, periods):
    free = np.diag([delta_energy, receiver_gap])
    interaction = np.array([[0, coupling], [coupling, 0]])
    values, basis = np.linalg.eigh(free + interaction)
    final = (basis * np.exp(-1j * periods * values)) @ basis.T[:, 0]
    probability = float(abs(final[1]) ** 2)
    detune = receiver_gap - delta_energy
    split = sqrt(detune**2 / 4 + coupling**2)
    forecast = (coupling / split * np.sin(split * periods)) ** 2 if split else 0.0
    np.testing.assert_allclose(probability, forecast, atol=TOL, rtol=0)
    quench_work = -float(np.vdot(final, interaction @ final).real)
    np.testing.assert_allclose(quench_work, detune * probability, atol=TOL, rtol=0)
    return (
        probability,
        quench_work,
        float(np.linalg.norm(free @ interaction - interaction @ free)),
    )


def admission(donor, old, winding, phase):
    arms = {
        a["magnitude"] * a["orientation"]: a
        for a in old["launches"][phase]["arms"]
        if a["name"] in ("zero", "moving")
    }
    _, arrived, failed = release.prepare(
        donor["gap"], donor["launches"][phase], donor["misses"][phase], arms[winding]
    )
    weights = [float(arrived.sum()), *map(float, failed.sum(axis=0))]
    np.testing.assert_allclose(sum(weights), 1, atol=TOL, rtol=0)
    return weights


def run():
    inputs = source.open_sources()
    donors = inputs.pop("donors")
    prior = gzip.decompress((grating.HERE / "records.json.gz").read_bytes())
    archive = json.loads(prior)
    assert all(archive[key] == value for key, value in inputs.items())
    # Freeze one receiver ladder from the level-13 standard before collecting
    # the separate level-12 transfer data or reading any contact outcomes.
    standard = next(donor for donor in donors if str(donor["source"][0]) == "13")
    receiver = {
        m: 2 * (line(standard["gap"], m) - line(standard["gap"], 0)) for m in (0, 1, 2)
    }
    clock_radius = (
        4 * sqrt(log(2 * optics.FAMILY / 0.01) / (2 * optics.CLOCK_SHOTS)) / 16
    )
    panels = []
    for donor, archived in zip(donors, archive["donors"], strict=True):
        assert archived["source"] == list(donor["source"])
        assert archived["history"] == [list(row) for row in donor["history"]]
        laboratory = []
        for seed, old in zip(SEEDS, archived["stations"], strict=True):
            rng = np.random.default_rng([seed, int(donor["source"][0])])
            enroll = {
                winding: [admission(donor, old, winding, phase) for phase in (0, 1)]
                for winding in (0, 1, -1, 2, -2)
            }
            details = []
            for magnitude in (0, 1, 2):
                pair_gap = (
                    line(donor["gap"], magnitude)
                    + line(donor["gap"], -magnitude)
                    - 2 * line(donor["gap"], 0)
                )
                np.testing.assert_allclose(
                    pair_gap, receiver[magnitude], atol=TOL, rtol=0
                )
                clocks = {
                    key: measured_frequency(rng, value)
                    for key, value in {
                        "moving_positive": line(donor["gap"], magnitude),
                        "moving_negative": line(donor["gap"], -magnitude),
                        "standing": line(donor["gap"], 0),
                        "cold_receiver": receiver[magnitude] / 2,
                    }.items()
                }
                material_loss = (
                    clocks["moving_positive"]["frequency"]
                    + clocks["moving_negative"]["frequency"]
                    - 2 * clocks["standing"]["frequency"]
                )
                receiver_gain = 2 * clocks["cold_receiver"]["frequency"]
                assert abs(material_loss - receiver_gain) <= 6 * clock_radius
                comparisons = []
                for direction in (-1, 1):
                    left, right = (
                        enroll[direction * magnitude][0],
                        enroll[-direction * magnitude][1],
                    )
                    weights = np.outer(left, right)
                    available = float(weights[0, 0])
                    weights[0, 0] = 0
                    for arm in ARMS:
                        receive = receiver[magnitude] + (
                            DETUNING if arm == "detuned" else 0
                        )
                        couple = COUPLING if arm != "contact_cut" and magnitude else 0.0
                        for stop in PERIODS:
                            hot, switch, commutator = contact(
                                pair_gap, receive, couple, stop
                            )
                            probabilities = np.r_[
                                weights.ravel(), available * (1 - hot), available * hot
                            ]
                            counts = optics.draw(rng, probabilities)
                            assert counts.sum() == optics.SHOTS and counts[0] == 0
                            completed = int(counts[-2:].sum())
                            observed = counts[-1] / completed
                            count_radius = sqrt(
                                log(2 * optics.FAMILY / 0.01) / (2 * completed)
                            )
                            assert abs(observed - hot) <= count_radius
                            if arm == "fixed_resonant":
                                assert abs(switch) < TOL and commutator < TOL
                            if arm == "detuned" and magnitude and stop == 192:
                                assert hot < 0.06 and switch > 0
                            if not magnitude or arm == "contact_cut":
                                assert counts[-1] == 0
                            comparisons.append(
                                {
                                    "orientation": direction,
                                    "arm": arm,
                                    "periods": stop,
                                    "counts": counts.tolist(),
                                    "conditional_hot_forecast": hot,
                                    "conditional_hot_interval": [
                                        max(0.0, observed - count_radius),
                                        min(1.0, observed + count_radius),
                                    ],
                                    "same_event_hot_pair_energy_loss": pair_gap,
                                    "same_event_hot_receiver_gain": receive,
                                    "switching_work_mean_per_admitted_pair": switch,
                                    "free_energy_commutator_norm": commutator,
                                    "winding_in": [
                                        direction * magnitude,
                                        -direction * magnitude,
                                    ],
                                    "winding_out_hot": [0, 0],
                                    "resolved_charges_in_and_out": [2, 2],
                                }
                            )
                details.append(
                    {
                        "magnitude": magnitude,
                        "independent_clocks": clocks,
                        "clock_difference": material_loss - receiver_gain,
                        "comparisons": comparisons,
                    }
                )
            laboratory.append(
                {
                    "seed": seed,
                    "paired_preparation_probabilities": enroll,
                    "magnitudes": details,
                }
            )
        panels.append({"source": archived["source"], "stations": laboratory})
    return {
        **inputs,
        "prior_release_calibration_sha256": sha256(prior).hexdigest(),
        "receiver_standard": list(standard["source"]),
        "receiver_ladder": receiver,
        "starts_per_count_bank": optics.SHOTS,
        "conservative_clock_difference_allowance": 6 * clock_radius,
        "count_order": "16 ordered preparation categories (arrival, miss, timeout, other) squared; retained cold, retained hot",
        "coupling": COUPLING,
        "detuning": DETUNING,
        "donors": panels,
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    result = json.loads(
        json.dumps(run()),
        parse_float=lambda x: float(f"{float(x):.10g}")
        if abs(float(x)) > 1e-13
        else 0.0,
    )
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.write:
        RECEIPT.write_text(encoded)
    elif encoded != RECEIPT.read_text():
        raise ValueError("Fixed pair receiver counts differ from the receipt")
    print("Verified fixed receiver, detuning and cut arms on both archived donors.")
