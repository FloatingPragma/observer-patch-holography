"""Calibrate an additive three-rung optical pointer on the original finite radar chart."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from ...observer_metrology.mass import optics
from ..weighed_return.instrument import optical_frequency, optical_winding

HERE = Path(__file__).resolve().parent
COPIES = 21504
CELLS = 2*COPIES
CALIBRATION_SHOTS = 2**20
REPEATS = 16


def rate_band(count, shots):
    centre = count / shots
    radius = math.sqrt(optics.LOG/(2*shots))
    return [max(0.0, centre-radius), min(1.0, centre+radius)]


def pointer_readouts(rng):
    dark = int(rng.binomial(CALIBRATION_SHOTS, 1/2048))
    bright = int(rng.binomial(CALIBRATION_SHOTS, 3/4))
    background, charged = rate_band(dark, CALIBRATION_SHOTS), rate_band(bright, CALIBRATION_SHOTS)
    # Independent binary cells may have two different means. Hoeffding applies to their sum.
    count_radius = math.sqrt(CELLS*optics.LOG/2)
    ranges = [[occupied*charged[0]+(CELLS-occupied)*background[0]-count_radius,
               occupied*charged[1]+(CELLS-occupied)*background[1]+count_radius]
              for occupied in (0, COPIES, CELLS)]
    arrays = {}
    for rung in range(3):
        n = rung*COPIES
        reads = rng.binomial(n, 3/4, REPEATS) + rng.binomial(CELLS-n, 1/2048, REPEATS)
        for count in reads:
            if [i for i, (lo, hi) in enumerate(ranges) if lo <= count <= hi] != [rung]:
                raise ValueError("ambiguous independent rung count")
        arrays[str(rung)] = reads.tolist()
    return {"calibration_cells_per_arm": CALIBRATION_SHOTS, "blank_clicks": dark,
            "filled_clicks": bright, "total_cells_per_read": CELLS, "rung_clicks": arrays,
            "calibrated_count_ranges": ranges}


def acquire():
    labs = []
    for seed in (343003, 343019):
        rng = np.random.default_rng(seed)
        modes = {}
        for n in (2**18, -2**18, 0):
            spatial = optics.wavelength(n, 1.0, rng)
            timing = optics.frequency(lambda t: np.conj(optics.optical_step(n, t)), 1.0, rng)
            observed = optical_winding(spatial)
            bounds = optical_frequency(timing)
            exact = abs(n)*optics.FREQUENCY_UNIT
            if observed != n or not bounds[0] < exact < bounds[1]:
                raise ValueError("the separate optical calibration missed its registered mode")
            modes[str(n)] = {"position": spatial, "time": timing, "observed_winding": observed,
                             "photon_energy_interval": bounds, "rung_interval": [COPIES*x for x in bounds]}
        labs.append({"seed": seed, "modes": modes, "pointer": pointer_readouts(rng)})
    return {"schema": "mv.ow03.optical-work-pointer.v1", "quanta_per_rung": COPIES, "labs": labs,
            "prereg_sha256": hashlib.sha256((HERE/"OPTICAL_PREREG.json").read_bytes()).hexdigest()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--write", action="store_true")
    modes.add_argument("--check", action="store_true")
    args = parser.parse_args()
    for name, digest in json.loads((HERE/"OPTICAL_PREREG.json").read_bytes())["sha256"].items():
        if hashlib.sha256((HERE/name).read_bytes()).hexdigest() != digest:
            raise ValueError("optical pointer freeze changed: "+name)
    payload = json.dumps(acquire(), sort_keys=True, separators=(",", ":"))+"\n"
    record = HERE/"optical-pointer.json"
    if args.write:
        record.write_text(payload)
    elif record.read_text() != payload:
        raise SystemExit("the optical pointer record differs")
    print("Both independently timed optical modes and all 96 storage-array readouts verified.")


if __name__ == "__main__":
    main()
