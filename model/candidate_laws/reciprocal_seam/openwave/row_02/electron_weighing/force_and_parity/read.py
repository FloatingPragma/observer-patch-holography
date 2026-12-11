"""Read a signed inertial response from two observers' counts."""

import json
from math import asin, atan2, hypot, log, pi, sqrt, tan
from pathlib import Path


def hand_angle(hand, shots, radius):
    """Unwrap by doubling. Only a single primitive control angle in (-π,π) is assumed."""
    previous = None
    quadrature_error = 2*sqrt(2)*radius
    if quadrature_error >= 1:
        raise ValueError("Too few clock shots to resolve a phase.")
    err = asin(quadrature_error)
    for i, reading in enumerate(hand):
        if reading["bookings"] != 2**i:
            raise ValueError("Missing clock calibration booking.")
        values = [reading[k] for k in ("cosine", "sine")]
        if any(type(n) is not int or not 0 <= n <= shots for n in values):
            raise ValueError("Invalid clock count.")
        x, y = [2*n/shots-1 for n in values]
        if abs(hypot(x, y)-1) > quadrature_error:
            raise ValueError("The quadratures do not resolve a unit-visibility clock hand.")
        center = atan2(y, x)
        if previous is None:
            if abs(center) + err >= pi:
                raise ValueError("First hand interval reaches the primitive phase cut.")
            previous = (center-err, center+err)
        else:
            prediction = previous[0]+previous[1]
            if previous[1]-previous[0]+err >= pi:
                raise ValueError("Clock resolution cannot distinguish adjacent phase turns.")
            center += 2*pi*round((prediction-center)/(2*pi))
            # Keep only phases reachable from *all* earlier clock readings.
            previous = (max(2*previous[0], center-err), min(2*previous[1], center+err))
            if previous[0] > previous[1]:
                raise ValueError("No common clock rate fits every doubled exposure.")
    if previous is None or previous[0] <= 0:
        raise ValueError("Unresolved positive calibration.")
    return [v/(2*hand[-1]["bookings"]) for v in previous]


def read(record):
    shots = record["shots_per_detector"]
    panels = record["panels"]
    settings = {"ordinary", "larger_force", "half_exchange", "upper", "scrambled"}
    expected = {(name, b) for name in settings for b in (384, 640)}
    if (type(shots) is not int or shots <= 0 or len(panels) != len(expected)
            or {(p["name"], p["bookings"]) for p in panels} != expected
            or set(record["hands"]) != {"neutral", "field", "strong_field"}
            or any(len(hand) != 9 for hand in record["hands"].values())):
        raise ValueError("Incomplete panel or clock bank.")
    banks = 4 * len(panels) + 2 * sum(map(len, record["hands"].values()))
    radius = sqrt(log(2 * banks / .01) / (2 * shots)) + 2**-32
    axes = {name: hand_angle(hand, shots, radius) for name, hand in record["hands"].items()}
    result = {}
    for panel in panels:
        name, bookings = panel["name"], panel["bookings"]
        positive, negative = panel["readings"]
        expected_flux = [[3,6], [-6,-3]] if name == "larger_force" else [[0,3], [-3,0]]
        if [positive["flux"], negative["flux"]] != expected_flux:
            raise ValueError("Flux meters do not identify the booked work pair.")
        work = [(r["flux"][1]**2 - r["flux"][0]**2)/18 for r in (positive, negative)]
        if work[0] <= 0 or work[0] != -work[1]:
            raise ValueError("The facing flux meters must resolve opposite work increments.")
        if any(type(r[k]) is not int or not 0 <= r[k] <= shots
               for r in (positive, negative) for k in ("arrivals", "odd")):
            raise ValueError("Invalid detector count.")
        displacement = (negative["arrivals"] - positive["arrivals"]) / shots
        if name == "scrambled":
            if abs(displacement) > 2*radius or any(
                abs(r[k]/shots - .5) > radius for r in (positive, negative) for k in ("arrivals", "odd")
            ):
                raise ValueError("The randomized blank resolved a force or parity signal.")
            result.setdefault(name, {})[bookings] = {"displacement": displacement}
            continue
        # An upper-mode preparation flips parity into the even port.
        upper = name == "upper"
        flips = sum((shots-r["odd"] if upper else r["odd"]) for r in (positive, negative)) / shots
        if flips <= 2*radius or (1 if not upper else -1)*displacement <= 2*radius:
            raise ValueError("Unexpected sign or unresolved force or parity response.")
        # The unsigned rotation-axis ratio is |D|/(p_flip(+) + p_flip(-)).
        ratio = [(abs(displacement)-2*radius)/(flips+2*radius),
                 (abs(displacement)+2*radius)/(flips-2*radius)]
        # Symmetric split: ratio = sin(J h/2) cot(|delta| h/2).
        # The calibrated exchange substep lies in the first half turn.
        alpha = axes["strong_field" if work[0] == 1.5 else "field"]
        if work[0] not in (.5, 1.5):
            raise ValueError("No matching electric hand.")
        gain = [asin(r*tan(a)) for r, a in zip(ratio, alpha)]
        sign = 1 if displacement > 0 else -1
        mass = sorted(sign*2*n/g for n, g in zip(axes["neutral"], reversed(gain)))
        # Bound both factors even though they use the same calibration.
        field_mass = sorted(sign*2*a/g for a, g in zip(alpha, reversed(gain)))
        result.setdefault(name, {})[bookings] = {"mass": mass, "mass_in_field_units": field_mass}
    return result


if __name__ == "__main__":
    print(json.dumps(read(json.loads(Path(__file__).with_name("counts.json").read_bytes())), indent=2))
