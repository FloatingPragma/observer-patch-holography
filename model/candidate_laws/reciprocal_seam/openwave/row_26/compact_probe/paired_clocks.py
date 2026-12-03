"""Compare two local clock hands at matched appointments under a source switch."""
import argparse
import json

import numpy as np

from ...receipts import matches
from .clock_experiment import MODES, POINTER_SCALE, SHOTS, UNIFORM_SCALE
from .clock_sources import HERE, clock_phases, outward, require
from .clocks import count_deposit


def excursion(banks, shots, epsilon):
    """Bound the largest change of relative hand angle on the circle, in radians."""
    require(banks.ndim == 4 and banks.shape[:2] == (2, 2), "Expected two observers and two source settings")
    hands, errors = [], []
    for low, high in banks:
        low_angle, low_error = clock_phases(low, shots, epsilon)
        high_angle, high_error = clock_phases(high, shots, epsilon)
        hands.append(high_angle - low_angle)
        errors.append(high_error + low_error)
    relative = hands[0] - hands[1]
    # Subtract the opening appointment to cancel constant detector phase offsets.
    # Folding on the circle retains only the fraction of a turn that the hands report.
    angle = abs(np.angle(np.exp(1j*(relative[1:] - relative[0]))))
    error = errors[0] + errors[1]
    radius = error[1:] + error[0]
    return max(0., float(np.max(angle-radius))), min(float(np.pi), float(np.max(angle+radius)))


def compare(clock, appointments):
    stations = len(appointments)
    require(stations > 0 and clock.ndim == 6 and clock.shape[:4] == (stations, 2, 2, len(MODES))
            and clock.shape[4] >= 2 and clock.shape[5] == 5, "Incomplete paired clock panel")
    # Simultaneous coverage for this comparison across every recorded clock proportion.
    grid_budget = clock.size*(SHOTS+1)/UNIFORM_SCALE
    require(grid_budget < .01, "Pointer discretization exhausts the paired clock confidence budget")
    epsilon = np.sqrt(np.log(2*clock.size/(.01-grid_budget))/(2*SHOTS)) + .5/POINTER_SCALE
    readings = []
    for bank, (source, first, second) in zip(clock, appointments, strict=True):
        bounds = {mode: outward(excursion(bank[:, :, k], SHOTS, epsilon)) for k, mode in enumerate(MODES)}
        readings.append({"source": int(source), "clock_stations": [int(first), int(second)],
                         "max_relative_change_rad": bounds})
    return {"appointments_per_preparation": clock.shape[4], "simultaneous_coverage": .99,
            "source_stations_resolving_a_change": {
                mode: sum(row["max_relative_change_rad"][mode][0] > 0 for row in readings) for mode in MODES},
            "readings": readings}


def result():
    data = count_deposit()
    # The appointment table also contains hop counts. Select only the three station names.
    return compare(data["clock"], data["schedule"][:, [0, 2, 4]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    records = result()
    if args.verify:
        require(matches(HERE/"paired-clocks.json", records), "Different paired clock-hand readings")
        print(records["source_stations_resolving_a_change"])
    else:
        print(json.dumps(records, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
