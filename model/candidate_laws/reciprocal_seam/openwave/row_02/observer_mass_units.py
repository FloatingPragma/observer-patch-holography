"""Convert named observer balances to clock ratios and conditional mass-equivalent units."""

import argparse
import json
from math import isclose, log, pi, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "observer-mass-units.json"
H = 6.62607015e-34
C = 299792458
EV = 1.602176634e-19
HBAR = H / (2 * pi)
PLANCK_TIME = 5.391247e-44
ELECTRON_MEV = 0.51099895069


def scale(seconds_per_exchange):
    mass = HBAR / (seconds_per_exchange * C**2)
    return {
        "seconds_per_exchange": seconds_per_exchange,
        "mass_unit_kg": mass,
        "energy_unit_MeV": mass * C**2 / EV / 1e6,
    }


def matching_hand(rng):
    # A replica of the local recorded two-mode joined-cell clock on the same booked exposure scale.
    gap = (5 - sqrt(5)) / 2
    t = 1 / 16
    shots = 1 << 24
    a = 1 / 6
    b = 1 / (4 * sqrt(3))
    sin_count = int(rng.binomial(shots, a + b * np.sin(gap * t)))
    cos_count = int(rng.binomial(shots, a + b * np.cos(gap * t)))
    measured = float(np.arctan2(sin_count / shots - a, cos_count / shots - a) / t)
    return {
        "exposure": t,
        "shots_per_quadrature": shots,
        "sin_count": sin_count,
        "cos_count": cos_count,
        "angular_frequency_per_exchange": measured,
    }


def measure():
    sources = json.loads((HERE / "charged-stock-guide.json").read_bytes())[
        "two_booked_guides"
    ]
    data = json.loads((HERE / "compact-thermal-weight.json").read_bytes())[
        "matched_sources_and_supports"
    ]
    calibrations = {
        "if_43_units_equal_the_electron_gap": scale(
            43 * HBAR / (ELECTRON_MEV * 1e6 * EV)
        ),
        "if_each_pi_over_6_pulse_lasts_one_Planck_time": scale(6 * PLANCK_TIME / pi),
    }
    rng = np.random.default_rng(202612031)
    named = []
    for i, birth in enumerate(sources):
        hand = matching_hand(rng)
        for kind, key in (
            ("compact", ("compact_1", "compact_2")[i]),
            ("guide", ("guide_18", "guide_30")[i]),
        ):
            s = data[key]
            panel = next(p for p in s["panels"] if p["prescribed_beta"] == 1 / 16)
            odds = panel["independent_pointer_odds"][
                "gap_from_vacuum_and_tag_odds_99_joint"
            ]
            phase = s["independently_saved_clock_frequency"]
            if kind == "compact":
                region = panel["regional_readouts_at_half_vacuum_transfer"][
                    "receiving_cell"
                ]["corroborated_vacancy_and_tag_readout"]
                empty, _, tag, _ = region[
                    "category_counts_vacuum_exterior_only_local_tag_other"
                ]
                weight = log(empty / tag) / panel["prescribed_beta"]
                assert isclose(weight, region["corrected_gap_over_prescribed_beta"])
            else:
                weight = odds[1]
            named.append(
                {
                    "birth": birth["birth"],
                    "support": key,
                    "measured_shared_hand": hand,
                    "tagged_clock_frequency": phase,
                    "phase_in_hand_frequency_units": phase
                    / hand["angular_frequency_per_exchange"],
                    "thermometer_gap_99_low_est_high": odds,
                    "regional_or_guide_gap": weight,
                    "mass_equivalents": {
                        k: {
                            "MeV_per_c_squared": weight * v["energy_unit_MeV"],
                            "kg": weight * v["mass_unit_kg"],
                            "independent_thermometer_99_MeV_per_c_squared": [
                                z * v["energy_unit_MeV"] for z in odds
                            ],
                        }
                        for k, v in calibrations.items()
                    },
                }
            )
    guides = json.loads((HERE / "guide-inertial-mass.json").read_bytes())[
        "level13_measured_guides"
    ]
    tau = calibrations["if_each_pi_over_6_pulse_lasts_one_Planck_time"][
        "seconds_per_exchange"
    ]
    pitch = C * PLANCK_TIME
    unit = HBAR * tau / pitch**2
    inertia = [
        {
            "ports": g["ports"],
            "native_99_low_est_high": g[
                "finite_inertial_mass_five_point_interval_estimate_interval"
            ],
            "kg_99_low_est_high": [
                v * unit
                for v in g["finite_inertial_mass_five_point_interval_estimate_interval"]
            ],
        }
        for g in guides
    ]
    return {
        "illustrative_inertia_calibration": {
            "seconds_per_exchange": tau,
            "metres_per_guide_port_assumed": pitch,
            "kg_per_native_inertia_unit": unit,
            "readings": inertia,
        },
        "observations": named,
        "calibrations": calibrations,
        "SI_constants": {
            "h_J_s": H,
            "c_m_per_s": C,
            "joules_per_eV": EV,
            "nominal_Planck_time_s": PLANCK_TIME,
            "electron_reference_MeV": ELECTRON_MEV,
        },
        "scope": "Entropy and phase records come from the named Level 13 birth replicas. The clock hand is a fresh replica on the same declared exposure controller. Both SI conventions are supplied. A guide readout uses a coherent apparatus spanning the guide. The Planck-time convention refers to a pi/6 pulse.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    results = measure()
    if args.verify:
        if results != json.loads(OUT.read_bytes()):
            raise ValueError("Observer balances changed")
        print(
            "Verified two observer balances, two guide readouts and both conditional conversions."
        )
    else:
        print(json.dumps(results, indent=2))
