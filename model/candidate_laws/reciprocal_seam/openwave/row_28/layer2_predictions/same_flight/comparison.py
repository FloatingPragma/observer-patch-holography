"""Compare the duration of a marked flight with its independently timed spectral lines."""

import argparse
import json
from pathlib import Path

from ....receipts import matches
from ..drift_control import FIT_B
from . import compatibility, line, primitive_line, timing
from .timing import decode_counts


OUT = Path(__file__).with_name("same-flight.json")
# Both cadences include these events. The two identifying pulses precede the
# uninterrupted spectral records. The imposed clock-rate control ends at 31.
LINE_WINDOW = (32, 124)
PANELS = (("same_rate", "forward", 1., 1.), ("different_rates", "forward", .5, 1.),
          ("reverse", "reverse", .5, 1.), ("held_receiver", "right_to_shared", .5, 1.),
          ("timing_change", "forward", .5, (.75,)*31 + (1.,)*(line.TICKS-31)))


def marker_records(name, spectrum):
    reverse = name != "forward"
    shared = name == "right_to_shared"
    training = line.packet({1: 1}, timing.STOP, reverse, shared)
    trials = timing.marker_panel(reverse, shared)
    for control, writes in (("paired", line.MARKS), ("parked", {}), ("missing_second", {5: 1}),
                            ("reversed_signs", {5: -1, 29: 1})):
        # Link both observables to the actual same two injections and terminal field records.
        last = line.TICKS if control == "paired" else timing.STOP
        flight = line.packet(writes, last, reverse, shared)
        if control == "paired":
            for kind in ("source", "receiver"):
                if flight[kind+"_meter"][LINE_WINDOW[0]-1:] != spectrum[kind]["meter_counts"]:
                    raise ValueError("Line and markers came from different flights")
        counts = flight["receiver_meter"][:timing.STOP]
        events = decode_counts(counts, training["receiver_meter"])
        if events != trials[control]["receiver"]:
            raise ValueError("The rounded receiving record changes a marker identification")
        trials[control]["receiving_counts"] = counts
    return {"pulse_training_counts": training["receiver_meter"], "trials": trials}


def compare(mode, duration_ratio, spectral_clock_ratio, hand_ratio, cadence):
    emitted, received = mode
    # One retained receiver step spans cadence emitted sampling steps.
    phase_ratio = timing.ratio([x*cadence for x in emitted], received)
    spectral = timing.outward((phase_ratio[0]*spectral_clock_ratio[0],
                               phase_ratio[1]*spectral_clock_ratio[1]))
    q = timing.ratio(duration_ratio, spectral)
    phase_only = timing.ratio(hand_ratio, phase_ratio)
    power = timing.outward(tuple(sorted(x**(FIT_B-1) for x in spectral)))
    return {"one_plus_s": spectral, "duration_over_spectrum": q, "phase_only_ratio": phase_only,
            "retrospective_power_prediction": power,
            "admits_unit_ratio": q[0] <= 1 <= q[1],
            "admits_power_prediction": max(q[0], power[0]) <= min(q[1], power[1])}


def result():
    spectra = line.run()
    markers = {name: marker_records(name, data) for name, data in spectra["directions"].items()}
    primitive = primitive_line.result()
    clocks = {}
    panels = {}
    owners = set()
    for name, direction, source_duty, rx_duty in PANELS:
        data = spectra["directions"][direction]
        events = markers[direction]["trials"]["paired"]
        refs = {}
        for role, duty in (("source", source_duty), ("receiver", rx_duty)):
            owner = data[role+"_rim"][0]
            owners.add(owner)
            for reading, ends in (("marker", [n for n, _ in events[role]]), ("line", LINE_WINDOW)):
                first, last = ends
                if isinstance(duty, tuple):
                    duties = duty[first:last]
                    if len(set(duties)) != 1:
                        raise ValueError("A rate switch crossed a calibrated read window")
                    setting = duties[0]
                else:
                    setting = duty
                key = f"{owner}/{first}-{last}/{setting:g}"
                if key not in clocks:
                    clocks[key] = timing.clock_panel(owner, first, last, duty, bank="paired-flight")
                    record = clocks[key]
                    record["elapsed_hand_radians"] = timing.outward(timing.phase_span(owner, record["XY_counts"]))
                refs[role+"_"+reading] = key
        ratios = {reading: timing.ratio(clocks[refs["receiver_"+reading]]["elapsed_pulses"],
                                        clocks[refs["source_"+reading]]["elapsed_pulses"])
                  for reading in ("marker", "line")}
        # Within each local chip its gain cancels between the two intervals.
        # This second calculation needs no cross-station calibration of a pulse.
        fractions = {role: timing.ratio(clocks[refs[role+"_marker"]]["elapsed_hand_radians"],
                                        clocks[refs[role+"_line"]]["elapsed_hand_radians"])
                     for role in ("source", "receiver")}
        hand_ratio = timing.ratio(fractions["receiver"], fractions["source"])
        comparisons = {}
        for remote in ("receiver", "receiver_every_other"):
            field = "phase_nanoradians_per_retained_interval"
            resolved = zip(data["source"][field], data[remote][field], strict=True)
            comparisons[remote] = [compare(pair, ratios["marker"], ratios["line"], hand_ratio,
                                           data[remote]["read_every"]) for pair in resolved]
        panels[name] = {"flight": direction, "clocks": refs, "marker_duration_ratio": ratios["marker"],
                        "spectral_window_duration_ratio": ratios["line"], "lines_low_to_high": comparisons}
        if name == "different_rates":
            if any(primitive["marks"][role] != events[role] for role in ("source", "receiver")):
                raise ValueError("Primitive-field markers need a different material clock panel")
            primitive["clocks"] = refs
            primitive["lines_low_to_high"] = {}
            for step, field in ((1, "receiver_phase_nanoradians"), (2, "receiver_even_unwrapped_nanoradians")):
                pairs = zip(primitive["source_phase_nanoradians"], primitive[field], strict=True)
                primitive["lines_low_to_high"][str(step)] = [
                    compare(pair, ratios["marker"], ratios["line"], hand_ratio, step) for pair in pairs]
    calibrated = {str(owner): timing.calibration(owner) for owner in sorted(owners)}
    banks = sum(2*len(record["XY_counts"]) for record in [*calibrated.values(), *clocks.values()])
    if banks > timing.BANK_LIMIT:
        raise ValueError("The recorded clock panels exceed their joint confidence budget")
    return {"manifest_sha256": spectra["manifest_sha256"], "charged_herald_probability": "1/2",
            "failed_herald_operation": "park the source; no pulse pair or inferred ratio",
            "spectrum": spectra, "field_markers": markers, "primitive_routing": compatibility.result(),
            "primitive_field_control": primitive,
            "material_calibrations": calibrated,
            "clock_records": clocks, "quadrature_banks": banks, "shots_per_bank": timing.SHOTS,
            "simultaneous_coverage": .99, "comparisons": panels}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    record = result()
    if args.verify:
        if not matches(OUT, record):
            raise SystemExit("Different same-flight record")
        print("Verified the marked flights, material clock counts and local spectral lines.")
    else:
        print(json.dumps(record, separators=(",", ":"), allow_nan=False))
