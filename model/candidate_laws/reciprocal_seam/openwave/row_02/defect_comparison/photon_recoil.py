"""Infer rest energy from a turned null quantum and audit the named v3 detector menu."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from ..herald import require


HERE = Path(__file__).resolve().parent
PHOTON = HERE.parents[2] / "observer_tests/photon"
OUTPUT = HERE / "photon-recoil.json"


def scatter(m, final_m, incident, angular_factor):
    # The two null momenta have energies x,y and c²|p_in-p_out|²=x²+y²-2xy cosθ.
    # Incoming scatterer starts at rest. Energy conservation fixes its final total energy.
    outgoing = (m*incident - (final_m**2-m**2)/2) / (m + incident*angular_factor)
    y = outgoing
    require(0 < y <= incident and (m+incident-y)**2 ==
            final_m**2 + incident**2 + y**2 - 2*incident*y*(1-angular_factor),
            "Control fails energy-momentum conservation")
    return outgoing


def infer(x, y, angular_factor):
    require(0 < y < x and 0 < angular_factor <= 2, "Forward or unresolved loss")
    return angular_factor*x*y/(x-y)


def interval(x, y, error, angle_miss):
    # If |π−θ|≤d, 1−cosθ = 1+cos(π−θ) ≥ 2−d²/2. The inverse decreases
    # with x and increases with y and the angular factor. The worst corners
    # give simultaneous bounds without assuming independent measurement errors.
    require(x-error > y+error and y-error > 0 and 0 <= angle_miss < 1, "Loss unresolved")
    return [infer(x+error, y-error, 2-angle_miss**2/2), infer(x-error, y+error, 2)]


def run():
    files = [PHOTON / "slice-flight-census.json", PHOTON / "two-path-emission.json",
             HERE.parent / "recoil.json"]
    flight, emissions, recoil = [json.loads(p.read_text()) for p in files]
    copies = flight["all_classes_core_received_material_copies_by_enrolled_range"]
    require(copies == {"one_hop": 2438101, "other": 0} and flight["photon_speed_over_c"] is None
            and emissions["booked_copy_writes_to_central_receiver_under_trial_interventions"] == 0
            and emissions["candidate_speed_over_c"] is None, "The native radiation audit changed")
    bounds, design = {}, []
    error, miss = F(1, 200), F(1, 10)
    for m in (F(1), F(2)):
        for incident in (F(1), F(2)):
            outgoing = scatter(m, m, incident, F(2))
            estimate = infer(incident, outgoing, F(2))
            limits = interval(incident, outgoing, error, miss)
            require(estimate == m and limits[0] <= m <= limits[1] and
                    scatter(m,m,incident,F(0)) == incident, "Elastic or forward control failed")
            bounds[m,incident] = limits
            design.append({"target_rest_gaps": str(m), "incoming_quantum_gaps": str(incident),
                           "outgoing_quantum_gaps": str(outgoing), "frequency_ratio_out_to_in": str(outgoing/incident),
                           "elastic_inverse_in_gaps": str(estimate),
                           "joint_inverse_interval_in_gaps": list(map(str, limits))})
    require(all(bounds[1,x][1] < bounds[2,x][0] for x in (1,2)), "Controls overlap")
    inelastic = []
    for x in (F(1), F(2)):
        y = scatter(F(1), F(3,2), x, F(2))
        inelastic.append({"incident_gaps": str(x), "outgoing_gaps": str(y),
                          "incorrect_elastic_inverse": str(infer(x,y,F(2)))})
    require(inelastic[0]["incorrect_elastic_inverse"] != inelastic[1]["incorrect_elastic_inverse"],
            "Held-out drive failed to discriminate the excited target control")
    return {"construction": "Kinematic calibration of a free, initially resting elastic scatterer with one incoming "
                            "and one outgoing future-null quantum and independently surveyed scattering angle.",
            "receipt_sha256": {p.name: sha256(p.read_bytes()).hexdigest() for p in files},
            "named_level_202_candidate_and_herald_offsets": [[c["candidate_offset"],c["herald_offset"]]
                                                            for c in recoil["matched_source_histories"]],
            "named_station_observations": {"central_trial_receiver": emissions["receiver_offset"],
                                           "core_received_material_copies_by_enrolled_range": copies,
                                           "central_writes_under_emission_trial": 0,
                                           "native_photon_speed_reading": None,
                                           "matched_incident_and_scattered_frequency_pair_at_tagged_stock": None},
            "control_energy_error_each_key_in_gaps": str(error),
            "control_angular_miss_from_backscatter_radians": str(miss),
            "elastic_controls": design, "forward_elastic_result": "outgoing frequency equals incident for either mass",
            "inelastic_control_initial_one_final_three_halves_gaps": inelastic,
            "scope": "These spectra are predictions on imposed free mass shells. The archived material copies and "
                     "added pulse readers do not identify an incident and an outgoing null quantum in elastic "
                     "coincidence at the tagged stock. A verified energy-frequency map hν/g, a resting free "
                     "carrier, the same internal energy before and after, and bounded unobserved recoil and "
                     "radiation are experimental inputs. Forward scattering alone is degenerate."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    result = json.dumps(run(), indent=2) + "\n"
    if parser.parse_args().verify:
        require(result == OUTPUT.read_text(), "Photon recoil receipt differs")
        print("Verified both elastic mass predictions, held-out drives, forward and inelastic controls.")
    else:
        OUTPUT.write_text(result)
