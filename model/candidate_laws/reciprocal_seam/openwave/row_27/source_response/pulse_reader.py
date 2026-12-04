"""Distinguish a withheld launch from source polarity on the four-route receiver."""

import argparse
from copy import deepcopy
from fractions import Fraction as Q
from hashlib import sha256
import json

import numpy as np

from ...receipts import matches
from ...row_03.local_clock_fringe.observer_readout import BUDGET, decode_clock
from ...row_26.neutral_field_source.experiment import APPOINTMENTS, clock_panel
from ...row_29.finite_pulse import STEP
from ...row_29.layer2_receiver.native_line import choose_layout, require, MANIFEST
from ...row_29.spatial_carrier import prepare_wave, source
from .optics import HERE, PRIOR


FOUR = HERE.parents[1] / "row_26/four_routes/receipt.json"
OUT = HERE / "pulse-reader.json"


def decode(elapsed, bits, source_phases):
    """Only the stopping hand and two comparator outputs enter the classification."""
    split = (APPOINTMENTS[1] + APPOINTMENTS[2]) / 2
    require(elapsed[1] < split or elapsed[0] > split, "Clock does not separate the two bookings")
    late = int(elapsed[0] > split)
    require(any(bits), "No signed comparator fired at the balanced crossing")
    return late, (int(bits[0]) - int(bits[1])) * source_phases[late]


def powers(chart, base, stocks, routes, launch, heads, wait, sign):
    # Each triplet starts from the same sharp background. The background keeps
    # evolving during a withheld launch; the opposite tours run on separate copies.
    field = deepcopy(base)
    records = []
    for k in range(len(APPOINTMENTS)):
        if k == wait and sign:
            field = prepare_wave(chart, field, stocks, routes, {launch: sign})
        records.append([Q(field.read(a, b))**2 / 2 for a, b in heads])
        if k + 1 < len(APPOINTMENTS):
            field.step(STEP)
    return records


def experiment():
    chart, keys, middle, _, wiring = choose_layout(HERE.parents[2] / "runs")
    heads = middle[:2]
    raw = FOUR.read_bytes()
    published = json.loads(raw)
    registered = published["local_optical_interference"]
    prior_bytes = PRIOR.read_bytes()
    prior = json.loads(prior_bytes)
    require(published["mount_manifests"]["level202-r7904"] == MANIFEST
            and prior["wiring_sha256"] == wiring and list(map(list, heads)) == registered["heads"],
            "The earlier calibrations belong to different sources or heads")
    threshold = Q(registered["threshold_in_electric_energy"])
    moving = prior["freely_released_crossing_control"]["source_only_raw_changes"]
    phase = [Q(moving[k][2]) for k in (1, 2)]
    source_phases = [int(x / abs(x)) for x in phase]
    require(source_phases == [-1, 1], "Different phase calibration for the right source tour")
    for event, hand in registered["local_trigger_clock"].items():
        times, widths = decode_clock(np.array(hand["quadrature_hits"]))
        np.testing.assert_allclose([times[-1, 1], widths[1]], [hand["fast"], hand["half_width"]],
                                   rtol=0, atol=1e-12)
        bounds = (times[-1, 1] - widths[1], times[-1, 1] + widths[1])
        require(decode(bounds, (True, True), source_phases)[0] == int(event)-1,
                "The four-route hand does not distinguish the commissioned event classes")
    reference = [[Q(x) for x in row] for row in registered["phase_balanced_records_all_source_settings"]]
    parked, stocks, routes, _ = source(chart)
    cases = []
    for bg in (-1, 0, 1):
        opened = prepare_wave(chart, parked, stocks, routes, {keys[-1]: bg})
        sham = powers(chart, opened, stocks, routes, keys[0], heads, 0, 0)
        for wait in (0, 1):
            forward, reverse = [powers(chart, opened, stocks, routes, keys[0], heads, wait, sign)
                                for sign in (1, -1)]
            even = [[(p+m)/2-b for p, m, b in zip(pr, mr, br, strict=True)]
                    for pr, mr, br in zip(forward, reverse, sham, strict=True)]
            expected = [[Q(0), Q(0)], *reference[:-1]] if wait else reference
            require(even == expected, "Two-head records differ from the four-route calibration")
            hit = next(k for k, row in enumerate(even) if row[1] >= threshold)
            excess = [arm[hit][1] - sham[hit][1] for arm in (forward, reverse)]
            bits = [x >= threshold for x in excess]
            if not wait:
                for arm, sign in ((forward, 1), (reverse, -1)):
                    crossing = next(k for k, row in enumerate(arm) if row[1] - sham[k][1] >= threshold)
                    require(crossing == registered["first_crossing_by_background_and_probe"][f"{bg},{sign}"],
                            "Signed alarm differs from the native four-route receipt")
            elif bg:
                require(hit == registered["balanced_trigger_withheld_one_update"][str(bg)],
                        "Withheld launch differs from the native four-route control")
            panel = clock_panel(APPOINTMENTS[:hit+1], 27140 + len(cases))
            counts = panel["quadrature_hits"]
            times, widths = decode_clock(np.array(counts))
            interval = (times[-1, 1] - widths[1], times[-1, 1] + widths[1])
            inferred = decode(interval, bits, source_phases)
            require(inferred == (wait, bg), "Clock and threshold bits misidentified the preparation")
            cases.append({"source": bg, "withheld": wait, "excess_plus_minus": list(map(str, excess)),
                          "bits_plus_minus": bits, "local_hand_counts": counts,
                          "decoded_withheld_and_source": list(inferred)})
    return {"four_route_sha256": sha256(raw).hexdigest(), "phase_source_sha256": sha256(prior_bytes).hexdigest(),
            "manifest_sha256": MANIFEST,
            "right_seam": list(heads[1]), "threshold": str(threshold),
            "right_tour_phase_calibration": list(map(str, phase)),
            "six_hand_joint_coverage_at_least": 1 - len(cases)*BUDGET, "cases": cases}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = experiment()
    if args.verify:
        require(matches(OUT, result), "Four-route pulse decoder receipt changed")
        print("Verified the source orientation and withheld launch on six clocked preparations.")
    else:
        print(json.dumps(result, indent=2))
