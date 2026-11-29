"""Reproduce the homogeneous channel calibration and independent spatial release."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser import __main__ as donor
from .channel import BELL_SHOTS, EDGES, LAB_SEEDS, SCAN_SHOTS, SOURCE_SHOTS, STOPS, calibration
from .flight import RADIUS, THRESHOLD, assess, flight, launch_sector

RECEIPT = Path(__file__).with_name("records.json")


def run():
    labs = []
    for seed in LAB_SEEDS:
        streams = np.random.SeedSequence(seed).spawn(len(EDGES)+2)
        measured = calibration(np.random.default_rng(streams[0]))
        order = np.random.default_rng(streams[1]).permutation(len(EDGES))
        flights = [flight(EDGES[slot], lot, np.random.default_rng(streams[lot+2]))
                   for lot, slot in enumerate(order)]
        for lot, row in enumerate(flights):
            core_rng = np.random.default_rng(np.random.SeedSequence([seed, lot, 404]))
            row["source_sector"] = launch_sector(row["unsealed_source_edge"], core_rng)
        panels = assess(flights, measured["one_contact_distance_upper"])
        labs.append({"seed": seed, "calibration": measured, "flights": flights, "summary": panels})
    return {"schema": "mv.openwave.04.entangled_channel_calibration.v1",
            "native_source_sha256": hashlib.sha256(Path(law.__file__).read_bytes()).hexdigest(),
            "donor_record_sha256": hashlib.sha256(Path(donor.__file__).with_name("results.json").read_bytes()).hexdigest(),
            "bell_shots_per_setting": BELL_SHOTS, "source_shots_per_lot": SOURCE_SHOTS,
            "swaps_per_port_and_clicks_per_meter": SCAN_SHOTS,
            "orientations": EDGES, "appointments": STOPS, "decision_threshold": THRESHOLD,
            "simultaneous_terminal_probability_radius": RADIUS, "labs": labs}


def main():
    args = argparse.ArgumentParser(description=__doc__)
    group = args.add_mutually_exclusive_group()
    group.add_argument("--write", action="store_true")
    group.add_argument("--check", action="store_true")
    mode = args.parse_args()
    r = run()
    encoded = json.dumps(r, separators=(",", ":"), allow_nan=False) + "\n"
    if mode.write:
        RECEIPT.write_text(encoded)
    elif mode.check:
        if RECEIPT.read_text() != encoded:
            raise SystemExit("OW-04 independent release differs from its recorded data")
        print("OW-04 entangled-channel calibration and blind release reproduced")
    else:
        print(json.dumps([{key: lab[key] for key in ("seed", "summary")} for lab in r["labs"]], indent=2))


if __name__ == "__main__":
    main()
