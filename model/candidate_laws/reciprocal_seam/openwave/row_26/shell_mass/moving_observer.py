"""Read the named moving observer's curvature from the held spherical-dust archive."""

from fractions import Fraction
import json
from math import pi

from model.candidate_laws.interval_echo_published_records.spherical_dust import experiment


def read_frame(scale):
    observer = next(o for o in scale["observers"] if o["frame"] == "+x")
    gamma, px, py, pz = experiment.measured_frame(
        observer["frame_phase_stamps"], scale["inverse_radius"]
    )
    if abs(px / gamma - Fraction(4, 5)) > 1e-9 or py or pz:
        raise ValueError("Phase stamps do not identify the selected moving frame")
    masses = [
        Fraction(64 * (outer - inner), 7 * count)
        for count, inner, outer in scale["mass_tallies"]
    ]
    # Initial homogeneous interior, unit radius, G=1/4 in the dust action.
    # The source forecast uses the counted mass and the measured boost.
    source = 6 * Fraction(1, 4) * sum(masses) * gamma**2
    # Fixed-volume area compared with the blank, from five received clock stamps.
    geometry = -15 * observer["area_over_r4"] / (4 * pi)
    return float(source), geometry


def main():
    records = json.loads((experiment.HERE / "results.json").read_text())["ball_surveys"]
    exact = Fraction(475, 198)
    errors = []
    for trial in records["held"]:
        source, geometry = read_frame(trial)
        errors.append(abs(geometry - exact))
        if abs(source - exact) > 1e-9:
            raise ValueError("Held mass count and measured frame differ from the forecast")
        print(f"radius 1/{trial['inverse_radius']}: source {source:.11f}, survey {geometry:.11f}")
    if not (errors[0] > errors[1] > errors[2] and errors[2] < 7.25e-8):
        raise ValueError("The surveyed areas fail the held curvature comparison")
    source, geometry = read_frame(records["half_collar_force"][-1])
    if abs(source - exact) > 1e-9 or abs(geometry - source) < 0.5:
        raise ValueError("The half-response control failed to distinguish the sources")
    print(f"half-response control: source {source:.11f}, survey {geometry:.11f}")


if __name__ == "__main__":
    main()
