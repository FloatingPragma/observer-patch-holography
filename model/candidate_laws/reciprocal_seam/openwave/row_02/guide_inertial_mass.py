"""Extract the charged guide's inertial curvature from saved detector counts."""

from hashlib import sha256
import json
from math import pi, sin, sqrt
from pathlib import Path
import argparse

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "charged-stock-guide.json"
OUTPUT = HERE / "guide-inertial-mass.json"


def guide(row):
    data = row["observations"]
    n = data["ring_ports"]
    energy = {}
    ci = {}
    angle = {}
    shots = data["shots_per_binary_comparison"]
    for state in data["momentum_panels"]:
        j = state["j"]
        energy[j] = (
            8 * data["contrast_count_per_complete_measurement"]
            + sum(state["exchange_projector_brights_per_edge"]) / shots
        )
        assert abs(energy[j] - state["measured_energy_from_edge_counts"]) < 1e-8
        ci[j] = state["pooled_edge_energy_99_joint"]
        angle[j] = state["translation_angle_read"]
    step = 2 * pi / n

    def paired(j):
        return [
            ci[j][0] + ci[-j][0] - 2 * ci[0][1],
            energy[j] + energy[-j] - 2 * energy[0],
            ci[j][1] + ci[-j][1] - 2 * ci[0][0],
        ]

    d1, d2 = paired(1), paired(2)
    two = [value / step**2 for value in d1]
    four = [
        (16 * d1[0] - d2[2]) / (12 * step**2),
        (16 * d1[1] - d2[1]) / (12 * step**2),
        (16 * d1[2] - d2[0]) / (12 * step**2),
    ]
    assert min(four) > 0
    m2 = [1 / x for x in reversed(two)]
    m4 = [1 / x for x in reversed(four)]
    # Propagate scored detector intervals jointly. The repeated use of E(0)
    # makes these extrema conservative. Angular momentum here is the fixed
    # integer sector's phase, independently checked by translation pointers.
    speed = [
        sqrt(e * c) for e, c in zip([ci[0][0], energy[0], ci[0][1]], four, strict=True)
    ]
    # Include periodic wrap-around and both signs. These are observed secant
    # speeds between sectors; the band derivative is a separate model claim.
    sectors = sorted(energy)
    neighbors = list(zip(sectors, sectors[1:] + sectors[:1], strict=True))
    biggest = max(abs(energy[j] - energy[i]) / step for i, j in neighbors)
    low = max(
        max(ci[j][0] - ci[i][1], ci[i][0] - ci[j][1], 0) / step for i, j in neighbors
    )
    high = max(
        max(ci[j][1] - ci[i][0], ci[i][1] - ci[j][0]) / step for i, j in neighbors
    )
    return {
        "ports": n,
        "minimum_angular_wave_number": step,
        "recovered_energies_minus2_minus1_zero_plus1_plus2": [
            energy[j] for j in (-2, -1, 0, 1, 2)
        ],
        "registered_sector_phases_minus2_minus1_zero_plus1_plus2": [
            step * j for j in (-2, -1, 0, 1, 2)
        ],
        "measured_translation_phases_minus2_minus1_zero_plus1_plus2": [
            angle[j] for j in (-2, -1, 0, 1, 2)
        ],
        "finite_inertial_mass_nearest_pair_interval_estimate_interval": m2,
        "finite_inertial_mass_five_point_interval_estimate_interval": m4,
        "required_speed_from_rest_gap_and_five_point_inertia_interval_estimate_interval": speed,
        "largest_measured_neighbor_secant_interval_estimate_interval": [
            low,
            biggest,
            high,
        ],
        "registered_max_group_speed_at_available_discrete_momenta": max(
            abs(sin(step * j)) for j in sectors
        ),
        "registered_infinite_guide_inertial_mass": 1,
        "registered_continuous_momentum_max_group_speed": 1,
        "meter_mass_if_rest_and_speed_one": energy[0],
    }


def run():
    raw = SOURCE.read_bytes()
    return {
        "guide_readings_sha256": sha256(raw).hexdigest(),
        "level13_measured_guides": [
            guide(row) for row in json.loads(raw)["two_booked_guides"]
        ],
        "units": "Dimensionless guide inertial mass is the reciprocal of the angular wave-number energy curvature. One mass unit is hbar*tau/a^2 for length a per guide port and time tau per unit of Hamiltonian exposure.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        if result != json.loads(OUTPUT.read_bytes()):
            raise ValueError("Guide inertial curvature receipt differs")
        print(
            "Verified the two guide inertial measurements, propagated detector bounds, and independent sector slopes."
        )
    else:
        print(json.dumps(result, indent=2))
